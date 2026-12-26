# Compare the base R reimplementation's printed output against the Python
# reference implementation, quantity by quantity.
#
# Deterministic quantities must agree exactly at the four decimal places R
# prints. Bootstrap interval bounds cannot agree exactly, because the two
# implementations use different random number generators, so each bound is
# compared against the seed to seed envelope measured by seed_stability.py and
# the deviation is reported.
import io, json, os, re, sys
ROOT = os.path.dirname(os.path.abspath(__file__))
R = io.open(os.path.join(ROOT, "R", "r_verification_output.txt"), encoding="utf8").read()
P = json.load(io.open(os.path.join(ROOT, "results", "decomposition_python.json"), encoding="utf8"))
E = json.load(io.open(os.path.join(ROOT, "results", "external_validity_classII.json"), encoding="utf8"))
S = json.load(io.open(os.path.join(ROOT, "results", "seed_stability_classII.json"), encoding="utf8"))

checks, bad = [], 0
def chk(label, py, r):
    global bad
    ok = round(float(py), 4) == round(float(r), 4)
    if not ok: bad += 1
    checks.append((label, round(float(py), 4), round(float(r), 4), ok))

# arms, in the order R prints them
arms = re.findall(r"^   ([HF]) n_win=(\d+) n_all=(\d+)  distinct_pct=([\d.]+)  distinct_raw=([\d.]+)  aggJ=([\d.]+)  thrJ=([\d.]+)",
                  R, re.M)
assert len(arms) == 4, "expected 4 arm lines, found %d" % len(arms)
for (prot, nw, na, dp, dr, aj, tj), key in zip(arms, ["classI", "classI", "classII", "classII"]):
    p = P[key][prot]
    chk("%s.%s.n_windows" % (key, prot), p["n_windows"], nw)
    chk("%s.%s.n_alleles" % (key, prot), p["n_alleles"], na)
    chk("%s.%s.distinct_pct" % (key, prot), p["distinct_pct_median"], dp)
    chk("%s.%s.distinct_raw" % (key, prot), p["distinct_raw_median"], dr)
    chk("%s.%s.agg_jaccard_median" % (key, prot), p["agg_jaccard_median"], aj)
    chk("%s.%s.thr_jaccard_median" % (key, prot), p["thr_jaccard_median"], tj)

# sampling axes
samp = re.findall(r"input sampling axis \(class (I|II),.*?\n(.*?)(?=\n==|\n\n|\Z)", R, re.S)
for cls, blk in samp:
    key = "samplingI" if cls == "I" else "samplingII"
    for prot, nseq, med, mn, mx in re.findall(r"   ([HF]) distinct sequences=(\d+)  median pairwise J=([\d.]+)  min=([\d.]+)  max=([\d.]+)", blk):
        p = P[key][prot]
        chk("%s.%s.n_distinct" % (key, prot), p["n_distinct_sequences"], nseq)
        chk("%s.%s.median" % (key, prot), p["jaccard_median"], med)
        chk("%s.%s.min" % (key, prot), p["jaccard_min"], mn)
        chk("%s.%s.max" % (key, prot), p["jaccard_max"], mx)

# ESM model size axis
for prot, dfr, med, mn, mx in re.findall(r"   ([HF]) distinct window-score fraction=([\d.]+) \(all four\)  model-size median J=([\d.]+)  min=([\d.]+)  max=([\d.]+)", R):
    p = P["esm"][prot]
    chk("esm.%s.distinct_fraction" % prot, p["distinct_window_score_fraction_median"], dfr)
    chk("esm.%s.model_size_median" % prot, p["model_size_jaccard_median"], med)
    chk("esm.%s.model_size_min" % prot, min(p["model_size_jaccard"]), mn)
    chk("esm.%s.model_size_max" % prot, max(p["model_size_jaccard"]), mx)

# external validity: point estimates exact, interval bounds against the envelope
NAME = {"count below rank 10": "count of alleles below rank 10"}
pyrows = {(r["protein"], r["method"]): r for r in E["rows"]}
spread = {(r["protein"], r["method"]): r for r in S["rows"]}
sec = R.split("external validity, class II, tie-aware AUC")[-1]
prot = None
worst = []
for line in sec.split("\n"):
    m = re.match(r"   ([HF]): (\d+) positive, (\d+) negative", line)
    if m:
        prot = m.group(1)
        continue
    m = re.match(r"   (.+?)\s{2,}resolution ([\d.]+)  AUC ([\d.]+)  95% CI ([\d.]+) to ([\d.]+)", line)
    if not m or prot is None:
        continue
    name = m.group(1).strip(); name = NAME.get(name, name)
    res, auc, lo, hi = map(float, m.group(2, 3, 4, 5))
    k = (prot, name)
    if k not in pyrows:
        print("   NO PYTHON ROW for", k); bad += 1; continue
    chk("ev.%s.%s.resolution" % k, pyrows[k]["resolution"], res)
    chk("ev.%s.%s.auc" % k, pyrows[k]["auc"], auc)
    sp = spread[k]
    for lbl, rval, pyval, bounds in (("ci_low", lo, pyrows[k]["ci_low"], sp["lower_bounds"]),
                                     ("ci_high", hi, pyrows[k]["ci_high"], sp["upper_bounds"])):
        env = max(bounds) - min(bounds)
        dev = abs(rval - pyval)
        worst.append((dev, env, "ev.%s.%s.%s" % (prot, name, lbl)))
        if dev > max(env, 1e-9) * 3:
            print("   BOUND OUTSIDE ENVELOPE %s: R=%.4f python=%.4f deviation=%.4f seed envelope=%.4f"
                  % ("ev.%s.%s.%s" % (prot, name, lbl), rval, pyval, dev, env)); bad += 1

print("%d deterministic quantities compared, %d disagreements" % (len(checks), bad))
for l, a, b, ok in checks:
    if not ok:
        print("   DISAGREE %s: python=%s R=%s" % (l, a, b))
worst.sort(reverse=True)
print("\nbootstrap bound deviations, largest first:")
for dev, env, lbl in worst[:5]:
    print("   %-46s deviation %.4f   seed envelope %.4f" % (lbl, dev, env))
print("   %d bounds compared, max deviation %.4f, max seed envelope %.4f"
      % (len(worst), max(w[0] for w in worst), max(w[1] for w in worst)))
json.dump({"generated": "2026-12-26",
           "deterministic_compared": len(checks), "deterministic_disagreements": bad,
           "bounds_compared": len(worst),
           "max_bound_deviation": max(w[0] for w in worst),
           "max_seed_envelope": max(w[1] for w in worst),
           "checks": [{"quantity": l, "python": a, "r": b, "agree": ok} for l, a, b, ok in checks]},
          io.open(os.path.join(ROOT, "results", "r_python_comparison.json"), "w", encoding="utf8"), indent=1)
print("\nwritten results/r_python_comparison.json")
sys.exit(1 if bad else 0)
