# Seed stability of the external validity intervals.
#
# The project convention is that a result which moves with the random seed is not
# a result. The point estimate here is deterministic, so only the bootstrap
# interval can move. This script recomputes every interval at five seeds and
# reports the spread of each bound.
#
# For speed it uses the rank form of the tie-aware statistic, which is
# algebraically identical to the pairwise form used by external_validity.py.
# It is not trusted on that ground: it must reproduce the pairwise value exactly
# for every method before any sweep is reported.
import glob, io, json, os, random, statistics
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
L = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))

def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]
    h = lines[0].split("\t"); iS, iL, iP = h.index("start"), h.index("length"), h.index("rank")
    out = {}
    for l in lines[1:]:
        p = l.split("\t")
        if p[iL] == "15":
            out[int(p[iS])] = float(p[iP])
    return out

def auc_pairwise(sc, pos, neg):
    n = 0.0
    for a in pos:
        sa = sc[a]
        for b in neg:
            sb = sc[b]
            if sa < sb: n += 1.0
            elif sa == sb: n += 0.5
    return n / (len(pos) * len(neg))

def auc_rank(sc, pos, neg):
    """Mid-rank form. Lower score counts as positive, so the ascending-rank
    statistic is subtracted from one."""
    vals = [sc[i] for i in pos] + [sc[i] for i in neg]
    n1 = len(pos)
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        mid = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = mid
        i = j + 1
    r1 = sum(ranks[:n1])
    return 1.0 - (r1 - n1 * (n1 + 1) / 2.0) / (n1 * len(neg))

def ci(sc, pos, neg, seed, B=2000):
    rng = random.Random(seed); v = []
    for _ in range(B):
        v.append(auc_rank(sc, [rng.choice(pos) for _ in pos], [rng.choice(neg) for _ in neg]))
    v.sort()
    return v[int(0.025 * B)], v[int(0.975 * B)]

SHA = {}
for k, val in esm.items():
    m, p = k.split("|"); SHA[p] = val["sequence_sha256"]
tabs = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8"))
    b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        tabs.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)

SEEDS = [42, 43, 44, 2026, 1]
out = {"generated": "2026-12-26", "seeds": SEEDS, "B": 2000, "rows": []}
for prot in ("H", "F"):
    lab = L[prot]
    pos = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
    neg = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
    T = tabs[SHA[prot]]; alleles = sorted(T)
    starts = sorted(set.intersection(*[set(T[a]) for a in alleles]))
    M = {s: [T[a][s] for a in alleles] for s in starts}
    cand = {"min percentile rank": {s: min(v) for s, v in M.items()},
            "median percentile rank": {s: statistics.median(v) for s, v in M.items()},
            "count of alleles below rank 10": {s: -sum(1 for x in v if x < 10.0) for s, v in M.items()}}
    for key, vv in esm.items():
        m, p = key.split("|")
        if p != prot: continue
        x = vv["per_residue_full33"]
        cand["ESM-2 " + m.split("_")[1] + " w15 mean"] = {s: -sum(x[s-1:s+14]) / 15.0 for s in starts}
    print("\n== %s" % prot)
    for name, sc in cand.items():
        P = [s for s in pos if s in sc]; N = [s for s in neg if s in sc]
        a_pair, a_rank = auc_pairwise(sc, P, N), auc_rank(sc, P, N)
        assert abs(a_pair - a_rank) < 1e-12, "%s: rank form %.12f against pairwise %.12f" % (name, a_rank, a_pair)
        los, his = [], []
        for sd in SEEDS:
            lo, hi = ci(sc, P, N, sd); los.append(lo); his.append(hi)
        print("   %-34s AUC %.4f  lower %.4f to %.4f (spread %.4f)  upper %.4f to %.4f (spread %.4f)"
              % (name, a_pair, min(los), max(los), max(los) - min(los),
                 min(his), max(his), max(his) - min(his)))
        out["rows"].append({"protein": prot, "method": name, "auc": a_pair,
                            "lower_bounds": los, "upper_bounds": his,
                            "lower_spread": max(los) - min(los), "upper_spread": max(his) - min(his)})
json.dump(out, io.open(os.path.join(ROOT, "results", "seed_stability_classII.json"), "w", encoding="utf8"), indent=1)
print("\nrank form reproduced the pairwise statistic exactly for every method")
print("written results/seed_stability_classII.json")
