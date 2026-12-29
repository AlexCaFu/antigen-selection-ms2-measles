"""Leave-one-reference-out and class resampling for the MHC class II binding family (M8, M9).

M8. The residue-class unit removes dependence between overlapping windows. It does
nothing about dependence through shared provenance, and one reference supplies most of
the rows. This drops each reference in turn, rebuilds the labels under the same filters
and reports whether the evaluability rule can still be met. Where it cannot, that is
the finding: the analysis cannot be repeated without the reference it rests on.

M9. The statistic is a median over the evaluable residue classes, and the classes are
the clusters. This resamples classes with replacement, which is the cluster bootstrap
appropriate to that structure, and reports the interval together with the smallest tail
the resampling can reach, which bounds what any such procedure could return here.

Reuses the deposited machinery: the configurations and the stratified test come from
central_claim_controls.py, and the window mapping from build_labels_stratified.py.
"""
import collections
import contextlib
import importlib.util
import io
import json
import os
import random
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "dependence_and_resampling.json")
W = 15
SEED = 42
BOOT = 2000


def load(name, path, **env):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    saved = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                spec.loader.exec_module(m)
            except SystemExit:
                pass
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return m


ccc = load("ccc", os.path.join(HERE, "central_claim_controls.py"), PERM=1, CCC_IMPORT_ONLY=1)
bls = load("bls", os.path.join(HERE, "build_labels_stratified.py"))
CFG, holm, strat_test_many = ccc.CFG, ccc.holm, ccc.strat_test_many


def human_host(r):
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")


def binding_rows():
    with io.open(os.path.join(HERE, "assays_mhc.json"), encoding="utf8") as fh:
        tab = json.load(fh)
    return [r for r in tab
            if human_host(r) and r.get("mhc_class") == "II"
            and "presentation" not in str(r.get("assay_names", ""))]


def labels_from(rows, protein="F"):
    o, _used = bls.strat(rows, lambda r: True)
    d = o.get(protein, {})
    P = sorted(int(s) for s, v in d.items() if v["unambiguous"] == "pos")
    N = sorted(int(s) for s, v in d.items() if v["unambiguous"] == "neg")
    return P, N


def evaluable(P, N):
    allst = sorted(set(P) | set(N))
    ev = []
    for c in sorted({s % W for s in allst}):
        k = [s for s in allst if s % W == c]
        if sum(1 for s in k if s in P) >= 3 and sum(1 for s in k if s in N) >= 3:
            ev.append(c)
    return ev


def main():
    rows = binding_rows()
    byref = collections.Counter(str(r.get("pubmed_id")) for r in rows)
    P0, N0 = labels_from(rows)
    ev0 = evaluable(P0, N0)
    res0, _ = strat_test_many(CFG, P0, N0, perm=20000, seed=SEED)
    base = {n: res0[n]["t"] for n in res0}
    out = {
        "note": "leave-one-reference-out and cluster (residue class) resampling for the "
                "MHC class II binding family on fusion protein",
        "unit": "residue class, labelled starts modulo %d" % W,
        "full_set": {"rows": len(rows), "pos_windows": len(P0), "neg_windows": len(N0),
                     "evaluable_classes": ev0,
                     "class_median_by_configuration": {n: round(v, 4) for n, v in base.items()}},
        "M8_leave_one_reference_out": {},
        "M9_class_resampling": {},
    }

    # ---- M8 -------------------------------------------------------------------
    for ref, n in byref.most_common():
        kept = [r for r in rows if str(r.get("pubmed_id")) != ref]
        P, N = labels_from(kept)
        ev = evaluable(P, N)
        entry = {"reference_dropped": ref, "rows_contributed": n,
                 "rows_remaining": len(kept),
                 "pos_windows": len(P), "neg_windows": len(N),
                 "evaluable_classes": ev, "defined": bool(ev)}
        if ev:
            r2, _ = strat_test_many(CFG, P, N, perm=20000, seed=SEED)
            entry["class_median_by_configuration"] = {k: round(v["t"], 4) for k, v in r2.items()}
            entry["largest_shift_against_full_set"] = round(
                max(abs(r2[k]["t"] - base[k]) for k in r2 if k in base), 4)
        out["M8_leave_one_reference_out"][ref] = entry

    # ---- M9 -------------------------------------------------------------------
    allst = sorted(set(P0) | set(N0))
    strata = {c: [s for s in allst if s % W == c] for c in ev0}
    rng = random.Random(SEED)
    for name in sorted(CFG):
        sc = CFG[name]
        per_class = {}
        for c in ev0:
            Pc = [s for s in strata[c] if s in P0 and s in sc]
            Nc = [s for s in strata[c] if s in N0 and s in sc]
            if not Pc or not Nc:
                continue
            num = den = 0.0
            for a in Pc:
                for b in Nc:
                    den += 1
                    num += 1.0 if sc[a] < sc[b] else (0.5 if sc[a] == sc[b] else 0.0)
            per_class[c] = num / den
        if len(per_class) < 2:
            continue
        vals = list(per_class.values())
        draws = []
        for _ in range(BOOT):
            pick = [rng.choice(vals) for _ in vals]
            draws.append(statistics.median(pick))
        draws.sort()
        lo = draws[int(0.025 * BOOT)]
        hi = draws[min(BOOT - 1, int(0.975 * BOOT))]
        at_or_below_half = sum(1 for d in draws if d <= 0.5)
        out["M9_class_resampling"][name] = {
            "per_class_area": {str(c): round(v, 4) for c, v in per_class.items()},
            "classes_resampled": len(vals),
            "observed_median": round(statistics.median(vals), 4),
            "ci95": [round(lo, 4), round(hi, 4)],
            "share_of_draws_at_or_below_one_half": round(at_or_below_half / BOOT, 4),
            "distinct_medians_reachable": len(set(draws)),
            "smallest_reachable_two_sided_tail": round(1.0 / len(set(draws)), 4)
            if len(set(draws)) else None,
        }

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    f = out["full_set"]
    print("full set: %d rows, %d pos / %d neg, evaluable classes %s"
          % (f["rows"], f["pos_windows"], f["neg_windows"], f["evaluable_classes"]))
    print("\nM8, dropping each reference:")
    for ref, e in out["M8_leave_one_reference_out"].items():
        print("   %-10s drops %3d rows -> %3d left, %2d pos / %2d neg, classes %s%s"
              % (ref, e["rows_contributed"], e["rows_remaining"], e["pos_windows"],
                 e["neg_windows"], e["evaluable_classes"],
                 "" if e["defined"] else "   NOT DEFINED"))
    print("\nM9, cluster resampling (%d draws, seed %d):" % (BOOT, SEED))
    for n, e in sorted(out["M9_class_resampling"].items(),
                       key=lambda kv: -kv[1]["observed_median"])[:4]:
        print("   %-34s median %.4f  CI %s  distinct medians %d  smallest tail %s"
              % (n, e["observed_median"], e["ci95"], e["distinct_medians_reachable"],
                 e["smallest_reachable_two_sided_tail"]))


if __name__ == "__main__":
    main()
