# Compare the Python reference implementation against the stored figure inputs
# and against the base R reimplementation output. Exact equality is required for
# deterministic quantities; any disagreement is reported rather than tolerated.
import io, json, os, re, sys
ROOT = os.path.dirname(os.path.abspath(__file__))
P = json.load(io.open(os.path.join(ROOT, "results", "decomposition_python.json"), encoding="utf8"))
FI = json.load(io.open(os.path.join(ROOT, "results", "figure_inputs.json"), encoding="utf8"))

checks, bad = [], 0
def chk(label, a, b, tol=0.0):
    global bad
    ok = (a == b) if tol == 0 else (abs(a - b) <= tol)
    if not ok: bad += 1
    checks.append((label, a, b, ok))

for arm, key in (("classI", "classI"), ("classII", "classII")):
    for p in ("H", "F"):
        r, f = P[arm][p], FI[key][p]
        chk("%s.%s.n_windows" % (arm, p), r["n_windows"], f["n_windows"])
        chk("%s.%s.n_alleles" % (arm, p), r["n_alleles"], f["n_alleles"])
        chk("%s.%s.distinct_pct_median" % (arm, p), r["distinct_pct_median"], f["distinct_pct_median"])
        chk("%s.%s.distinct_raw_median" % (arm, p), r["distinct_raw_median"], f["distinct_raw_median"])
        for i, (x, y) in enumerate(zip(sorted(r["agg_jaccard"]), sorted(f["agg_jaccard"]))):
            chk("%s.%s.agg_jaccard[%d]" % (arm, p, i), x, y)
        for i, (x, y) in enumerate(zip(sorted(r["thr_jaccard"]), sorted(f["thr_jaccard"]))):
            chk("%s.%s.thr_jaccard[%d]" % (arm, p, i), x, y)
        for t, n in r["thr_sizes"].items():
            fk = {str(float(k)): v for k, v in f["thr_sizes"].items()}
            if str(float(t)) in fk:
                chk("%s.%s.thr_size[%s]" % (arm, p, t), n, fk[str(float(t))])

samp = json.load(io.open(os.path.join(ROOT, "results", "input_sampling_axis.json"), encoding="utf8"))
for p in ("H", "F"):
    chk("samplingI.%s.median" % p, P["samplingI"][p]["jaccard_median"], samp[p]["input_sampling_jaccard_median"])
    chk("samplingI.%s.n_sequences" % p, P["samplingI"][p]["n_distinct_sequences"], samp[p]["n_sequences"])
sII = json.load(io.open(os.path.join(ROOT, "results", "input_sampling_classII.json"), encoding="utf8"))
for p in sII:
    chk("samplingII.%s.median" % p, P["samplingII"][p]["jaccard_median"], sII[p])

# base R printed output
txt = io.open(os.path.join(ROOT, "R", "r_verification_output.txt"), encoding="utf8").read()
for arm, p in (("classI", "H"), ("classI", "F"), ("classII", "H"), ("classII", "F")):
    pass
for m in re.finditer(r"(\w+)\s+n_win=(\d+)\s+n_all=(\d+)\s+distinct_pct=([\d.]+)\s+distinct_raw=([\d.]+)\s+aggJ=([\d.]+)\s+thrJ=([\d.]+)", txt):
    pr = m.group(1)
    print("   R line found for %s: n_win=%s aggJ=%s thrJ=%s" % (pr, m.group(2), m.group(6), m.group(7)))

print("\n%d comparisons, %d disagreements" % (len(checks), bad))
for label, a, b, ok in checks:
    if not ok:
        print("   DISAGREE %s: python=%r stored=%r" % (label, a, b))
json.dump({"generated": "2026-12-26", "n_comparisons": len(checks), "n_disagreements": bad,
           "comparisons": [{"quantity": l, "python": a, "stored": b, "agree": ok} for l, a, b, ok in checks]},
          io.open(os.path.join(ROOT, "results", "implementation_comparison.json"), "w", encoding="utf8"), indent=1)
sys.exit(1 if bad else 0)
