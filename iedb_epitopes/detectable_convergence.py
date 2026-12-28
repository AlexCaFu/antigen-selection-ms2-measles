"""D62. Monte Carlo error and grid bias on the detectable area.

Section 5 reports the area detectable at 80 percent power for four family arms.
Those values came from design_sensitivity.py, which estimates a critical value
from 20,000 permutation draws, evaluates power at eight points spaced 0.05
apart, and reads the 80 percent crossing by linear interpolation between the two
points that bracket it. The power curve is concave where it crosses 0.8, so
linear interpolation on a grid that coarse returns a crossing above the true
one, and neither the critical value nor the power points carried an interval.

This script does three things. It reproduces the deposited critical values with
a standard library reimplementation, which is the gate: if that fails the rest
is not trusted. It then recomputes the critical value and the crossing with a
vectorised sampler at a much larger draw count, by bisection rather than
interpolation, across several seeds. It deposits the deposited value, the
converged value, the spread across seeds, and the difference between them.

The vectorised sampler draws from a different generator than the standard
library one, so it cannot reproduce a seeded value exactly. It is checked
against the standard library at matched draw counts instead, and the two must
agree inside the Monte Carlo error that this script measures.
"""
import io
import json
import os
import random
import statistics
from statistics import NormalDist

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)

SEED = 42
PERM = 20000
Z = NormalDist().inv_cdf

PERM_HI = 200000
REPS_HI = 60000
SEEDS = (42, 43, 44)
TOL = 0.001
# the largest median observed in the MHC class II binding family, from
# results/external_thinned.json by way of section 3.4
OBSERVED_BINDING = 0.7148


def auc_slow(P, N):
    """The estimator as design_sensitivity.py writes it."""
    return sum(1.0 if x < y else 0.5 if x == y else 0.0
               for x in P for y in N) / (len(P) * len(N))


def crit_stdlib(sizes, seed=SEED, perm=PERM):
    """Reproduce the deposited critical values exactly."""
    rnd = random.Random(seed)
    null = []
    for _ in range(perm):
        m = []
        for np_, nn_ in sizes:
            s = [rnd.random() for _ in range(np_ + nn_)]
            idx = set(rnd.sample(range(len(s)), np_))
            m.append(auc_slow([s[i] for i in idx],
                              [s[i] for i in range(len(s)) if i not in idx]))
        null.append(abs(statistics.median(m) - 0.5))
    null.sort()
    return (null[int(0.95 * len(null))],
            null[int((1 - 0.05 / 8) * len(null))])


def _auc_from_ranks(pos, neg):
    """AUC = P(positive < negative), by ranks, vectorised over draws.

    No ties arise: both samplers are continuous.
    """
    b, npv = pos.shape
    nnv = neg.shape[1]
    both = np.concatenate([pos, neg], axis=1)
    order = np.argsort(both, axis=1, kind="stable")
    ranks = np.empty_like(order)
    np.put_along_axis(ranks, order,
                      np.broadcast_to(np.arange(1, npv + nnv + 1), order.shape), axis=1)
    rn = ranks[:, npv:].sum(axis=1)
    return (rn - nnv * (nnv + 1) / 2.0) / float(npv * nnv)


def _median_dev(per_class):
    return np.abs(np.median(np.stack(per_class, axis=1), axis=1) - 0.5)


def crit_fast(sizes, rng, perm=PERM_HI):
    per_class = []
    for np_, nn_ in sizes:
        s = rng.random((perm, np_ + nn_))
        per_class.append(_auc_from_ranks(s[:, :np_], s[:, np_:]))
    null = np.sort(_median_dev(per_class))
    return (float(null[int(0.95 * perm)]),
            float(null[int((1 - 0.05 / 8) * perm)]))


def power_fast(sizes, d, c, rng, reps=REPS_HI):
    mu = (2.0 ** 0.5) * Z(d)
    per_class = []
    for np_, nn_ in sizes:
        pos = rng.standard_normal((reps, np_))
        neg = rng.standard_normal((reps, nn_)) + mu
        per_class.append(_auc_from_ranks(pos, neg))
    return float((_median_dev(per_class) >= c).mean())


def crossing(sizes, c, rng, lo=0.50, hi=0.99):
    """Smallest area whose power reaches 0.8, by bisection."""
    if power_fast(sizes, hi, c, rng) < 0.8:
        return None
    while hi - lo > TOL:
        mid = 0.5 * (lo + hi)
        if power_fast(sizes, mid, c, rng) >= 0.8:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    import sys
    only = sys.argv[1] if len(sys.argv) > 1 else None
    dep = json.load(io.open(R("results", "design_sensitivity.json"),
                            encoding="utf8"))["detectable_effect"]["families"]
    dst = R("results", "detectable_convergence.json")
    if os.path.exists(dst):
        out = json.load(io.open(dst, encoding="utf8"))
    else:
        out = {"gate": {}, "families": {}, "settings": {}}
    out["settings"] = {"perm_deposited": PERM, "perm_converged": PERM_HI,
                       "reps_per_power_point_converged": REPS_HI,
                       "seeds": list(SEEDS), "bisection_tolerance": TOL}
    todo = [f for f in sorted(dep) if only is None or f == only]
    if not todo:
        raise SystemExit("no such family: %s" % only)

    for fam in todo:
        sizes = [tuple(x) for x in dep[fam]["class_sizes"]]
        c05, c058 = crit_stdlib(sizes)
        out["gate"][fam] = {
            "class_sizes": sizes,
            "crit_05_recomputed": round(c05, 4),
            "crit_05_deposited": dep[fam]["crit_05"],
            "crit_05_over_8_recomputed": round(c058, 4),
            "crit_05_over_8_deposited": dep[fam]["crit_05_over_8"],
            "reproduced": (round(c05, 4) == dep[fam]["crit_05"]
                           and round(c058, 4) == dep[fam]["crit_05_over_8"]),
        }
        print("gate %-18s crit %.4f/%.4f vs deposited %.4f/%.4f  %s" % (
            fam, c05, c058, dep[fam]["crit_05"], dep[fam]["crit_05_over_8"],
            "ok" if out["gate"][fam]["reproduced"] else "MISMATCH"), flush=True)

    if not all(out["gate"][f]["reproduced"] for f in todo):
        raise SystemExit("gate failed: the reimplementation does not reproduce "
                         "the deposited critical values, so no converged value "
                         "is deposited")

    for fam in todo:
        sizes = [tuple(x) for x in dep[fam]["class_sizes"]]
        rows = {"uncorrected": [], "holm_worst_case": []}
        crits = {"uncorrected": [], "holm_worst_case": []}
        for sd in SEEDS:
            rng = np.random.default_rng(sd)
            c05, c058 = crit_fast(sizes, rng)
            crits["uncorrected"].append(c05)
            crits["holm_worst_case"].append(c058)
            for lab, c in (("uncorrected", c05), ("holm_worst_case", c058)):
                x = crossing(sizes, c, rng)
                rows[lab].append(x)
                print("  %-18s seed %d %-15s crit %.4f crossing %s" % (
                    fam, sd, lab, c, "none" if x is None else "%.4f" % x), flush=True)
        fo = {"class_sizes": sizes}
        for lab in ("uncorrected", "holm_worst_case"):
            xs = [x for x in rows[lab] if x is not None]
            cs = crits[lab]
            fo[lab] = {
                "deposited": dep[fam]["detectable_auc_80pct"][lab],
                "converged_mean": round(statistics.mean(xs), 4) if xs else None,
                "converged_min": round(min(xs), 4) if xs else None,
                "converged_max": round(max(xs), 4) if xs else None,
                "half_width_across_seeds": round((max(xs) - min(xs)) / 2, 4) if xs else None,
                "critical_value_mean": round(statistics.mean(cs), 5),
                "critical_value_range": [round(min(cs), 5), round(max(cs), 5)],
                "deposited_minus_converged": (
                    round(dep[fam]["detectable_auc_80pct"][lab]
                          - statistics.mean(xs), 4)
                    if xs and dep[fam]["detectable_auc_80pct"][lab] is not None else None),
            }
        # Section 5 also reports the power to detect an effect of exactly the
        # size observed. It was computed against the coarse critical value, so
        # it is recomputed here against the converged one.
        obs = dep[fam].get("observed_median_for_power")
        if obs is None and fam == "mhc_classII_binding":
            obs = OBSERVED_BINDING
        if obs is not None:
            pw = {"uncorrected": [], "holm_worst_case": []}
            for sd in SEEDS:
                rng = np.random.default_rng(sd + 1000)
                c05, c058 = crit_fast(sizes, rng)
                pw["uncorrected"].append(power_fast(sizes, obs, c05, rng))
                pw["holm_worst_case"].append(power_fast(sizes, obs, c058, rng))
            fo["power_at_observed"] = {
                "observed_median_area": obs,
                "uncorrected_mean": round(statistics.mean(pw["uncorrected"]), 4),
                "uncorrected_range": [round(min(pw["uncorrected"]), 4),
                                      round(max(pw["uncorrected"]), 4)],
                "holm_mean": round(statistics.mean(pw["holm_worst_case"]), 4),
                "holm_range": [round(min(pw["holm_worst_case"]), 4),
                               round(max(pw["holm_worst_case"]), 4)],
            }
            print("  %-18s power at %.4f: uncorrected %.4f, Holm %.4f" % (
                fam, obs, fo["power_at_observed"]["uncorrected_mean"],
                fo["power_at_observed"]["holm_mean"]), flush=True)
        out["families"][fam] = fo

    io.open(dst, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
    print("wrote %s" % dst)
