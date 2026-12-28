# Multiplicity across the external validity family.
#
# Table 1 reports seven scoring configurations on each of two proteins. Each
# interval was computed independently, so the family-wise error rate was
# uncontrolled and any statement that a configuration "excludes chance" rested on
# an uncorrected bound.
#
# The null is that a configuration does not discriminate, that is an area of 0.5.
# The test is a label permutation: the positive and negative assignments are
# permuted among the labelled windows and the statistic recomputed, which is
# tie-aware by construction because it uses the same statistic throughout.
# Multiplicity is Holm within each protein's family of seven.
import glob, io, json, os, random, statistics
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
L = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
import os as _os
# Raised from 10,000 for the reason in D41. At that count the p values here sat on the
# draw floor, one and two draws in ten thousand, and were quoted to four decimals in a
# manuscript that states three sentences earlier that the fourth decimal at that count is
# noise. See D50.
B = int(_os.environ.get("PERM_HOLM", "200000"))
SEED = 42

def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]
    h = lines[0].split("\t"); iS, iL, iP = h.index("start"), h.index("length"), h.index("rank")
    return {int(p[iS]): float(p[iP]) for p in (l.split("\t") for l in lines[1:]) if p[iL] == "15"}

def auc_rank(vals, n1):
    """Mid-rank form. The first n1 entries are the positives. Lower score counts
    as positive, so the ascending-rank statistic is subtracted from one."""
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
    n2 = len(vals) - n1
    return 1.0 - (sum(ranks[:n1]) - n1 * (n1 + 1) / 2.0) / (n1 * n2)

def perm_p(sc, pos, neg, seed=SEED, B=B):
    vals = [sc[i] for i in pos] + [sc[i] for i in neg]
    n1 = len(pos)
    obs = auc_rank(vals, n1)
    rng = random.Random(seed)
    work = list(vals)
    extreme = 0
    for _ in range(B):
        rng.shuffle(work)
        if abs(auc_rank(work, n1) - 0.5) >= abs(obs - 0.5) - 1e-12:
            extreme += 1
    return obs, (extreme + 1) / (B + 1)

def holm(pairs):
    """pairs: list of (name, p). Returns name -> (p, adjusted p, rejected at 0.05)."""
    order = sorted(pairs, key=lambda t: t[1])
    m = len(order)
    out = {}
    running = 0.0
    for i, (name, p) in enumerate(order):
        adj = min(1.0, max(running, (m - i) * p))
        running = adj
        out[name] = (p, adj, adj < 0.05)
    return out

SHA = {}
for k, v in esm.items():
    m, p = k.split("|"); SHA[p] = v["sequence_sha256"]
tabs = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8"))
    b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        tabs.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)

report = {"generated": "2026-12-26", "permutations": B, "seed": SEED,
          "family": "seven scoring configurations within each protein", "method": "Holm",
          "proteins": {}}
for prot in ("H", "F"):
    lab = L[prot]
    pos = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
    neg = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
    T = tabs[SHA[prot]]; al = sorted(T)
    starts = sorted(set.intersection(*[set(T[a]) for a in al]))
    M = {s: [T[a][s] for a in al] for s in starts}
    cand = {"min percentile rank": {s: min(v) for s, v in M.items()},
            "median percentile rank": {s: statistics.median(v) for s, v in M.items()},
            "count of alleles below rank 10": {s: -sum(1 for x in v if x < 10.0) for s, v in M.items()}}
    for key, vv in esm.items():
        m, p = key.split("|")
        if p != prot: continue
        x = vv["per_residue_full33"]
        cand["ESM-2 " + m.split("_")[1] + " w15 mean"] = {s: -sum(x[s-1:s+14]) / 15.0 for s in starts}
    raw = []
    aucs = {}
    for name, sc in cand.items():
        P = [s for s in pos if s in sc]; N = [s for s in neg if s in sc]
        a, p = perm_p(sc, P, N)
        aucs[name] = a; raw.append((name, p))
    h = holm(raw)
    print("\n== %s, family of %d, Holm" % (prot, len(raw)))
    print("   %-34s %-8s %-10s %-10s %s" % ("configuration", "area", "p", "p Holm", "rejected at 0.05"))
    report["proteins"][prot] = []
    for name, _ in sorted(raw, key=lambda t: t[1]):
        p, adj, rej = h[name]
        print("   %-34s %.4f   %-10.4f %-10.4f %s" % (name, aucs[name], p, adj, "yes" if rej else "no"))
        report["proteins"][prot].append({"configuration": name, "auc": aucs[name],
                                         "p_permutation": p, "p_holm": adj, "rejected_0.05": rej})
json.dump(report, io.open(os.path.join(ROOT, "results", "holm_external_validity.json"), "w", encoding="utf8"), indent=1)
print("\nwritten results/holm_external_validity.json")
