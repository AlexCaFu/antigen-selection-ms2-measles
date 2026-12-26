# What the external validity design could have detected.
#
# A negative result is reported as a failure to detect, with the effect the
# design could have found. The permutation null of the tie-aware statistic is
# computed directly, so the detection threshold is read from the same test that
# produced the p-values rather than from an asymptotic formula.
#
# The threshold reported is the smallest departure from 0.5 that the two-sided
# permutation test would reject, at 0.05 uncorrected and under Holm within the
# family of seven.
import glob, io, json, os, random, statistics
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
L = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
B = 20000; SEED = 42

def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]
    h = lines[0].split("\t"); iS, iL, iP = h.index("start"), h.index("length"), h.index("rank")
    return {int(p[iS]): float(p[iP]) for p in (l.split("\t") for l in lines[1:]) if p[iL] == "15"}

def auc_rank(vals, n1):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0.0]*len(vals); i = 0
    while i < len(order):
        j = i
        while j+1 < len(order) and vals[order[j+1]] == vals[order[i]]: j += 1
        mid = (i+j)/2.0 + 1.0
        for k in range(i, j+1): ranks[order[k]] = mid
        i = j+1
    n2 = len(vals)-n1
    return 1.0 - (sum(ranks[:n1]) - n1*(n1+1)/2.0)/(n1*n2)

SHA = {}
for k, v in esm.items():
    m, p = k.split("|"); SHA[p] = v["sequence_sha256"]
tabs = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8"))
    b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        tabs.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)

out = {"generated": "2026-12-26", "permutations": B, "seed": SEED, "proteins": {}}
for prot in ("H", "F"):
    lab = L[prot]
    pos = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
    neg = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
    T = tabs[SHA[prot]]; al = sorted(T)
    starts = sorted(set.intersection(*[set(T[a]) for a in al]))
    # the null distribution depends on the tie structure of the score, so it is
    # computed on the least degenerate and the most degenerate configuration
    sc_fine = {s: min(T[a][s] for a in al) for s in starts}
    x = esm[[k for k in esm if k.endswith("|"+prot) and "t33" in k][0]]["per_residue_full33"]
    sc_cont = {s: -sum(x[s-1:s+14])/15.0 for s in starts}
    res = {}
    for name, sc in (("min percentile rank", sc_fine), ("ESM-2 t33 w15 mean", sc_cont)):
        vals = [sc[i] for i in pos] + [sc[i] for i in neg]
        n1 = len(pos)
        rng = random.Random(SEED); work = list(vals); dev = []
        for _ in range(B):
            rng.shuffle(work)
            dev.append(abs(auc_rank(work, n1) - 0.5))
        dev.sort()
        thr05 = dev[int(0.95 * B)]
        thr_holm = dev[int((1 - 0.05/7) * B)]
        res[name] = {"threshold_uncorrected": thr05, "threshold_holm": thr_holm,
                     "detectable_auc_uncorrected": 0.5 + thr05,
                     "detectable_auc_holm": 0.5 + thr_holm}
        print("%s, %s: n=%d positive and %d negative; smallest detectable area is %.4f uncorrected and %.4f under Holm"
              % (prot, name, len(pos), len(neg), 0.5 + thr05, 0.5 + thr_holm))
    out["proteins"][prot] = {"n_pos": len(pos), "n_neg": len(neg), "configurations": res}
json.dump(out, io.open(os.path.join(ROOT, "results", "detectable_effect.json"), "w", encoding="utf8"), indent=1)
print("\nwritten results/detectable_effect.json")
