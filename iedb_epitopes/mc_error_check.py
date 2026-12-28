"""Monte Carlo error of the stratified permutation p at a low draw count.

Section 2.9 justifies 1,000,000 draws by saying the value is unstable at 10,000.
That justification was a development observation and was not deposited, so the
number could not be checked. This script reproduces it: it reruns the deposited
external_thinned.py at 10,000 draws across several seeds, writing each run to a
scratch file through OUT_NAME so the deposited result is never touched, and
records the range of the matched configuration's stratified p value.

Run: python3 iedb_epitopes/mc_error_check.py
"""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SEEDS = [int(x) for x in os.environ.get("MC_SEEDS", "42,43,44,45,46").split(",")]
PERM = int(os.environ.get("MC_PERM", "10000"))
CONFIG = "DRB1*01:01 percentile rank, matched"
FAM = "mhc_classII_binding"
SCRATCH = "mc_error_scratch.json"

vals = {}
for sd in SEEDS:
    env = dict(os.environ, PERM=str(PERM), SEED=str(sd), OUT_NAME=SCRATCH)
    r = subprocess.run([sys.executable, os.path.join(HERE, "external_thinned.py")],
                       cwd=ROOT, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-2000:] + r.stderr[-2000:]); raise SystemExit(r.returncode)
    d = json.load(open(os.path.join(ROOT, "results", SCRATCH)))
    row = [x for x in d["families"][FAM]["rows"] if x["configuration"] == CONFIG][0]
    vals[str(sd)] = row["p_stratified"]
    print("  seed %-4s p_stratified %.4f" % (sd, row["p_stratified"]))

sp = os.path.join(ROOT, "results", SCRATCH)
if os.path.exists(sp):
    try: os.remove(sp)
    except OSError: pass   # deletion may be disabled; the file is scratch either way

# merge with any earlier run so seeds can be accumulated across invocations
path_prev = os.path.join(ROOT, "results", "mc_error_check.json")
if os.path.exists(path_prev):
    try:
        prev = json.load(open(path_prev))
        if prev.get("permutations") == PERM and prev.get("configuration") == CONFIG:
            merged = dict(prev.get("p_by_seed", {})); merged.update(vals); vals = merged
    except (ValueError, KeyError):
        pass
SEEDS = sorted(int(k) for k in vals)
lo, hi = min(vals.values()), max(vals.values())
out = {"note": "stratified p of the matched configuration at a low draw count, across "
               "seeds, to show why the reported analysis uses 1,000,000 draws",
       "configuration": CONFIG, "family": FAM, "permutations": PERM,
       "seeds": SEEDS, "p_by_seed": vals, "p_min": lo, "p_max": hi,
       "spread": round(hi - lo, 6)}
path = os.path.join(ROOT, "results", "mc_error_check.json")
open(path, "w").write(json.dumps(out, indent=1, sort_keys=True))
print("\n%d draws: p ranges %.4f to %.4f across %d seeds, spread %.4f"
      % (PERM, lo, hi, len(SEEDS), hi - lo))
print("written: results/mc_error_check.json")
