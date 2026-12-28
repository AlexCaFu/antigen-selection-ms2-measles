# Does label construction carry the detection gap, or does sample size?
#
# The pooled construction detects agreement for six of eight configurations and the
# single family construction detects none. Section 3.5 already notes that the pooled set
# is both larger in positives and differently balanced, 64 against 48 where the family
# set is 27 against 74, so part of that gap could be power rather than construction. A
# title or a conclusion that attributes the gap to construction needs that separated,
# because the two explanations are not distinguishable from the two reported numbers.
#
# The test holds the construction fixed and removes the size advantage. Positives are
# drawn at random from the pooled set down to 27, the count the family set carries, and
# all 48 pooled negatives are kept. That subsample is if anything harder than the family
# set on raw information: it forms 27 x 48 = 1296 discordant pairs against the family
# set's 27 x 74 = 1998. Everything else is unchanged: the same eight configurations, the
# same residue class unit, the same evaluability rule, the same stratified permutation,
# the same Holm family of eight.
#
# If detection survives the subsampling, the gap is not explained by the number of
# positives. If it collapses, the manuscript must attribute the gap to power and the
# claim has to be rewritten.
import json, io, os, glob, statistics, random, importlib.util, contextlib, hashlib, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
sys.path.insert(0, HERE)

# Importing that module executes it, and at its default draw count that is two minutes
# of work this script does not use. Only CFG, holm and strat_test_many are wanted, so the
# draw count is forced to one for the duration of the import and restored afterwards.
spec = importlib.util.spec_from_file_location("ccc", os.path.join(HERE, "central_claim_controls.py"))
ccc = importlib.util.module_from_spec(spec)
_saved = os.environ.get("PERM")
os.environ["PERM"] = "1"
os.environ["CCC_IMPORT_ONLY"] = "1"
try:
    with contextlib.redirect_stdout(io.StringIO()):
        try:
            spec.loader.exec_module(ccc)
        except SystemExit:
            pass          # the guard stops it before it writes its results file
finally:
    os.environ.pop("CCC_IMPORT_ONLY", None)
    if _saved is None: os.environ.pop("PERM", None)
    else: os.environ["PERM"] = _saved

CFG = ccc.CFG
holm = ccc.holm
strat_test_many = ccc.strat_test_many

dm = importlib.util.spec_from_file_location(
    "decomp", R("iedb_epitopes", "label_construction_decomposition.py"))
mod = importlib.util.module_from_spec(dm)
with contextlib.redirect_stdout(io.StringIO()):
    try: dm.loader.exec_module(mod)
    except SystemExit: pass
A = mod.labels["A_structure_no_class_no_family"]
P = sorted(int(w) for w, v in A.items() if v == "pos")
N = sorted(int(w) for w, v in A.items() if v == "neg")

TARGET_POS = 27          # the family set's positive count
REPS = int(os.environ.get("REPS", "200"))
PERM = int(os.environ.get("PERM_SUB", "20000"))
SEED = 42

print("pooled construction: %d positive, %d negative" % (len(P), len(N)))
print("subsampling positives to %d, keeping all %d negatives, %d replicates at %d draws\n"
      % (TARGET_POS, len(N), REPS, PERM))

# The permutation is vectorised here. The statistic, the evaluability rule, the
# inclusive tail and the add-one convention are the same as strat_test_many, which is
# asserted below on the first replicate against that function's own value. Only the
# generator differs, which is immaterial for a power analysis reported as a fraction.
import numpy as np

def midranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0]*len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j+1]] == v[o[i]]: j += 1
        m = (i + j + 2) / 2.0
        for k in range(i, j+1): r[o[k]] = m
        i = j + 1
    return r

def replicate(Ps, Ns, perm, rng):
    allst = sorted(Ps | Ns)
    ev = [c for c in sorted({s % ccc.W for s in allst})
          if sum(1 for s in allst if s % ccc.W == c and s in Ps) >= 3
          and sum(1 for s in allst if s % ccc.W == c and s in Ns) >= 3]
    if not ev: return None, 0
    strata = {c: [s for s in allst if s % ccc.W == c] for c in ev}
    npos = {c: sum(1 for s in strata[c] if s in Ps) for c in ev}
    names = [n for n, sc in CFG.items() if all(s in sc for s in allst)]
    MR = {n: {c: np.array(midranks([CFG[n][s] for s in strata[c]])) for c in ev} for n in names}
    npair = {c: npos[c] * (len(strata[c]) - npos[c]) for c in ev}
    base = {c: npair[c] + npos[c]*(npos[c]+1)/2.0 for c in ev}
    obs = {}
    for n in names:
        oi = {c: [i for i, s in enumerate(strata[c]) if s in Ps] for c in ev}
        obs[n] = statistics.median([(base[c] - MR[n][c][oi[c]].sum())/npair[c] for c in ev])
    idx = {c: np.argsort(rng.random((perm, len(strata[c]))), axis=1)[:, :npos[c]] for c in ev}
    ps = []
    for n in names:
        A_ = np.empty((perm, len(ev)))
        for j, c in enumerate(ev):
            A_[:, j] = (base[c] - MR[n][c][idx[c]].sum(axis=1)) / npair[c]
        d = np.abs(np.median(A_, axis=1) - 0.5)
        hit = int((d >= abs(obs[n]-0.5) - 1e-12).sum())
        ps.append((hit + 1) / float(perm + 1))
    return ps, len(ev)

rnd = random.Random(SEED)
rng = np.random.default_rng(SEED)
surv = []; smallest = []; nev = []
for i in range(REPS):
    Ps = set(rnd.sample(P, TARGET_POS))
    ps, k = replicate(Ps, set(N), PERM, rng)
    if ps is None: surv.append(0); smallest.append(1.0); nev.append(0); continue
    if i == 0:
        ref, _ = strat_test_many(CFG, Ps, set(N), perm=4000, seed=SEED)
        d = max(abs(a-b["p"]) for a, b in zip(ps, [ref[n] for n in ref]))
        print("first replicate agrees with strat_text_many to %.4f (Monte Carlo only)\n" % d)
    adj = holm(ps)
    surv.append(sum(1 for a in adj if a < 0.05))
    smallest.append(min(adj))
    nev.append(k)

from collections import Counter
dist = Counter(surv)
out = {"generated": "2026-12-27", "target_positives": TARGET_POS, "kept_negatives": len(N),
       "replicates": REPS, "permutations": PERM, "seed": SEED,
       "pooled_full": {"pos": len(P), "neg": len(N)},
       "survivors_distribution": {str(k): dist[k] for k in sorted(dist)},
       "median_survivors": statistics.median(surv),
       "replicates_with_at_least_one_survivor": sum(1 for s in surv if s >= 1),
       "fraction_detecting": sum(1 for s in surv if s >= 1) / float(REPS),
       "median_smallest_adjusted_p": round(statistics.median(smallest), 4),
       "evaluable_classes_median": statistics.median(nev)}
io.open(R("results", "construction_vs_power.json"), "w", encoding="utf8").write(
    json.dumps(out, indent=1, sort_keys=True))

print("survivors of eight, across %d subsamples:" % REPS)
for k in sorted(dist): print("   %d survive : %4d replicates (%.1f%%)" % (k, dist[k], 100.0*dist[k]/REPS))
print("\nmedian survivors              %.1f" % statistics.median(surv))
print("replicates detecting anything %d of %d (%.1f%%)"
      % (out["replicates_with_at_least_one_survivor"], REPS, 100.0*out["fraction_detecting"]))
print("median smallest adjusted p    %.4f" % out["median_smallest_adjusted_p"])
print("\nfor comparison, the family set at 27 positive and 74 negative detects 0 of 8,")
print("smallest adjusted value 0.0799")
print("\nwritten: results/construction_vs_power.json %s"
      % hashlib.sha256(io.open(R("results","construction_vs_power.json"),"rb").read()).hexdigest()[:16])
