# What this design can and cannot detect. Two analyses that a reimplementation of the
# analysis code cannot substitute for, because they test the inference rather than the
# arithmetic.
#
# Analysis A, the tie floor. Scores here differ in resolution by more than an order of
# magnitude, from 0.0336 to 1.0000. A heavily tied score gives a lumpy permutation
# distribution, and a two-sided test on such a distribution can be so conservative that
# no arrangement of the labels would reject. Where that happens the reported non
# detection carries no information. This computes, for each configuration, the most
# extreme median the permutation distribution reaches and how many draws reach it, which
# is what sets the floor on the attainable p value.
#
# Analysis B, the detectable effect. Section 5 states that a design of this size can
# detect a large discrimination effect and cannot detect a weak one, without saying
# where the boundary lies. With untied scores the permutation null of the median area
# depends only on the class sizes, so the critical value is computed once per family and
# the power curve follows cheaply. Scores are drawn from two unit normals separated by
# sqrt(2) times the normal quantile of the target area, which gives that area in
# expectation.
import json, io, os, csv, random, statistics
from statistics import NormalDist

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
SEED = 42; PERM = 20000; REPS = 4000
Z = NormalDist().inv_cdf

def auc(P, N):
    return sum(1.0 if x < y else 0.5 if x == y else 0.0 for x in P for y in N) / (len(P) * len(N))

out = {"generated": "2026-12-27", "permutations": PERM, "reps_per_power_point": REPS, "seed": SEED}

# ---- Analysis A, on the real scores and their real tie structure ----
# D60. This input was read from an audit folder outside the repository root, and
# the branch below was guarded by a bare existence test while the write at the
# end of the file is unconditional. On a fresh clone the input was absent, the
# branch was skipped without a message, and a weaker result overwrote the
# deposited one. The input is now carried inside the deposit and its absence is
# an error rather than a silent skip.
csv_path = os.path.join(HERE, "inputs", "classII_binding_labels_and_scores.csv")
if not os.path.exists(csv_path):
    raise SystemExit("missing required input: %s" % csv_path)
A = {}
if True:
    rows = list(csv.DictReader(io.open(csv_path, encoding="utf8")))
    cfg = [c for c in rows[0] if c not in ("start", "residue_class", "label")]
    cls = sorted({int(r["residue_class"]) for r in rows})
    ev = [c for c in cls
          if sum(1 for r in rows if int(r["residue_class"]) == c and r["label"] == "pos") >= 3
          and sum(1 for r in rows if int(r["residue_class"]) == c and r["label"] == "neg") >= 3]
    strata = {c: [r for r in rows if int(r["residue_class"]) == c] for c in ev}
    npos = {c: sum(1 for r in strata[c] if r["label"] == "pos") for c in ev}
    def a_of(sel, c, col):
        s = [float(r[col]) for r in strata[c]]
        return auc([s[i] for i in sel], [s[i] for i in range(len(s)) if i not in sel])
    for col in cfg:
        rnd = random.Random(SEED)
        obs = statistics.median([a_of({i for i, r in enumerate(strata[c]) if r["label"] == "pos"}, c, col) for c in ev])
        best = 0.0; nbest = 0
        for _ in range(PERM):
            sel = {c: set(rnd.sample(range(len(strata[c])), npos[c])) for c in ev}
            d = abs(statistics.median([a_of(sel[c], c, col) for c in ev]) - 0.5)
            if d > best + 1e-12: best, nbest = d, 1
            elif abs(d - best) <= 1e-12: nbest += 1
        minp = (nbest + 1) / float(PERM + 1)
        A[col] = {"observed_median": round(obs, 4), "max_abs_dev": round(best, 4),
                  "draws_at_max": nbest, "min_attainable_p": round(minp, 5),
                  "min_attainable_holm": round(min(1.0, minp * len(cfg)), 4)}
    out["tie_floor"] = {"note": "smallest p the permutation distribution can return, given each "
                                "score's own tie structure; a value above 0.05 after correction "
                                "would make that configuration's non detection uninformative",
                        "configurations": A}

# ---- Analysis B, power at the observed class sizes ----
# Read from the deposit rather than written in. These were constants until the host
# constraint of D47 changed the T cell class II class sizes and made a hemagglutinin
# family evaluable, at which point a hand-written copy was silently wrong.
def _sizes():
    out = {}
    for fn, suffix in (("external_thinned.json", ""), ("external_thinned_H.json", " (H)")):
        fp = R("results", fn)
        if not os.path.exists(fp): continue
        d = json.load(io.open(fp, encoding="utf8"))
        for fam, blk in d["families"].items():
            ev = [(c["n_pos"], c["n_neg"]) for c in blk["classes"] if c["evaluable"]]
            if ev: out[fam + suffix] = ev
    return out

FAMS = _sizes()
assert FAMS, "no evaluable class sizes found in the deposit"
fam_out = {}
for fam, sizes in FAMS.items():
    rnd = random.Random(SEED); null = []
    for _ in range(PERM):
        m = []
        for np_, nn_ in sizes:
            s = [rnd.random() for _ in range(np_ + nn_)]
            idx = set(rnd.sample(range(len(s)), np_))
            m.append(auc([s[i] for i in idx], [s[i] for i in range(len(s)) if i not in idx]))
        null.append(abs(statistics.median(m) - 0.5))
    null.sort()
    c05 = null[int(0.95 * len(null))]; c058 = null[int((1 - 0.05 / 8) * len(null))]
    power = {}
    for d in (0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95):
        mu = (2 ** 0.5) * Z(d); r2 = random.Random(SEED + 7); h1 = h2 = 0
        for _ in range(REPS):
            m = []
            for np_, nn_ in sizes:
                m.append(auc([r2.gauss(0, 1) for _ in range(np_)], [r2.gauss(mu, 1) for _ in range(nn_)]))
            dd = abs(statistics.median(m) - 0.5)
            if dd >= c05: h1 += 1
            if dd >= c058: h2 += 1
        power[str(d)] = {"alpha_05": h1 / REPS, "alpha_05_over_8": h2 / REPS}
    det = {}
    for lab, k in (("uncorrected", "alpha_05"), ("holm_worst_case", "alpha_05_over_8")):
        xs = sorted(float(x) for x in power); prev = None; ans = None
        for x in xs:
            p = power[str(x)][k]
            if prev is not None and prev[1] < 0.8 <= p:
                ans = prev[0] + (0.8 - prev[1]) * (x - prev[0]) / (p - prev[1]); break
            prev = (x, p)
        det[lab] = round(ans, 3) if ans else None
    fam_out[fam] = {"class_sizes": sizes, "crit_05": round(c05, 4), "crit_05_over_8": round(c058, 4),
                    "power": power, "detectable_auc_80pct": det}
out["detectable_effect"] = {"note": "untied scores, so this is the best case sensitivity of the "
                                    "design at the observed class sizes", "families": fam_out}

# Power at the median actually observed, rather than only at the grid points above. The
# grid gives the boundary; this gives the chance that this design would have found an
# effect of the size the matched configuration returned.
OBS = 0.7148
sizes = FAMS["mhc_classII_binding"]
c05 = fam_out["mhc_classII_binding"]["crit_05"]; c058 = fam_out["mhc_classII_binding"]["crit_05_over_8"]
mu = (2 ** 0.5) * Z(OBS); r2 = random.Random(SEED + 7); h1 = h2 = 0
REPS_OBS = 20000
for _ in range(REPS_OBS):
    m = [auc([r2.gauss(0, 1) for _ in range(np_)], [r2.gauss(mu, 1) for _ in range(nn_)]) for np_, nn_ in sizes]
    d = abs(statistics.median(m) - 0.5)
    if d >= c05: h1 += 1
    if d >= c058: h2 += 1
out["detectable_effect"]["power_at_observed_median"] = {
    "family": "mhc_classII_binding", "observed_median_area": OBS, "reps": REPS_OBS,
    "alpha_05": h1 / REPS_OBS, "alpha_05_over_8": h2 / REPS_OBS,
    "note": "power to detect an effect of exactly the size observed for the matched configuration"}

path = R("results", "design_sensitivity.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
if A:
    print("tie floor, smallest attainable Holm value per configuration:")
    for k, v in sorted(A.items(), key=lambda x: x[1]["min_attainable_holm"]):
        print("   %-24s %.4f%s" % (k, v["min_attainable_holm"],
              "   CANNOT REACH 0.05" if v["min_attainable_holm"] > 0.05 else ""))
print()
print("detectable area at 80 percent power:")
for f, v in fam_out.items():
    print("   %-22s uncorrected %s, Holm worst case %s"
          % (f, v["detectable_auc_80pct"]["uncorrected"], v["detectable_auc_80pct"]["holm_worst_case"]))
print()
print("written: results/design_sensitivity.json")
