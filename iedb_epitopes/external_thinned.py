# The external arm at a residue-disjoint unit, replacing the geometric tile.
#
# The tile unit grouped fifteen consecutive window starts and was described as
# leaving no two observations sharing a residue. That was false: fifteen
# consecutive starts of fifteen-mers span twenty-nine residues, so adjacent
# tiles share fourteen (D32).
#
# The labelled sets are not a stride-one scan. Consecutive labelled windows of
# the class II families lie five apart in ninety of a hundred consecutive pairs,
# with no gap of one anywhere, because the labels come from one laboratory's
# offset-five peptide walk. Their starts therefore fall into residue classes
# modulo fifteen, and each class is a set of labelled windows at least fifteen
# apart, hence residue-disjoint by construction. The classes partition the
# labelled set, so no window is counted twice and none is discarded.
#
# This removes the majority-label rule and the dropping of tied tiles, and
# reduces the phase choice from fifteen arbitrary offsets to the classes the
# panel geometry itself defines. A class with fewer than three labelled windows
# of either sign is not evaluable and is reported as such rather than pooled.
#
# The permutation is two-sided. The score orientation is a stated convention, so
# a one-sided upper-tail test cannot distinguish a score that is uninformative
# from one that is informative with the opposite sign (D33).
import json, io, os, glob, statistics, collections, random, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
W = 15; PERM = 10000; SEED = 42
L = json.load(io.open(R("results", "external_labels_stratified.json"), encoding="utf8"))["sets"]
DEP = json.load(io.open(R("results", "external_validity_stratified.json"), encoding="utf8"))["sets"]
esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
cons = json.load(io.open(R("measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}

def parse(b):
    Ls = [l for l in b.split("\n") if l.strip()]; h = Ls[0].split("\t")
    iS, iL, iP = h.index("start"), h.index("length"), h.index("rank"); o = {}
    for l in Ls[1:]:
        p = l.split("\t")
        if p[iL] == str(W): o[int(p[iS])] = float(p[iP])
    return o

per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if not b.split("\n")[0].startswith("allele\t"): continue
    t = parse(b)
    if t: per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = t

# Select the consensus table by its sequence digest, as the deposit's other
# scripts do. Two weaker rules both fail here and were both tried. Taking the
# table with the largest maximum start returns haemagglutinin, 603 windows
# against fusion protein's 536, and scores one protein against the other's
# labels. Taking every table whose starts end at 536 returns seventeen tables,
# because the ten drawn fusion haplotypes are also 550 residues long.
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
assert SHA["F"] in per, "no cached class II table for the fusion protein consensus"
tabs = per[SHA["F"]]
assert max(max(v) for v in tabs.values()) == len(seq["F"]) - W + 1, \
    "the selected table does not have the fusion protein's window count"
al = sorted(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
Mx = {s: [tabs[a][s] for a in al] for s in starts}
CFG = collections.OrderedDict()
CFG["DRB1*01:01 percentile rank, matched"] = tabs["HLA-DRB1*01:01"]
CFG["min percentile rank"] = {s: min(v) for s, v in Mx.items()}
CFG["median percentile rank"] = {s: statistics.median(v) for s, v in Mx.items()}
CFG["count of alleles below rank 10"] = {s: -sum(1 for x in v if x < 10.0) for s, v in Mx.items()}
for mname, vv in esm.items():
    m, p = mname.split("|")
    if p != "F": continue
    x = vv["per_residue_full33"]
    CFG["ESM-2 " + m.split("_")[1] + " w%d mean" % W] = {
        s: -sum(x[s-1:s-1+W]) / float(W) for s in starts if s - 1 + W <= len(x)}

def auc(sc, P, N):
    a = [sc[w] for w in P if w in sc]; b = [sc[w] for w in N if w in sc]
    if not a or not b: return None
    return sum((1.0 if x < y else 0.5 if x == y else 0.0) for x in a for y in b) / (len(a) * len(b))

# Self-check: the window-unit areas must reproduce the deposited file exactly.
bad = []
for fam in sorted(L):
    d = L[fam]["labels"]["F"]
    P = {int(s) for s, v in d.items() if v["unambiguous"] == "pos"}
    N = {int(s) for s, v in d.items() if v["unambiguous"] == "neg"}
    if len(P) < 3 or len(N) < 3: continue
    idx = {r["configuration"]: r for r in DEP[fam + "|F"]["rows"]}
    for k, sc in CFG.items():
        if k not in idx: continue
        mine = auc(sc, P, N)
        if mine is None or abs(mine - idx[k]["auc_window"]) > 5e-5:
            bad.append((fam, k, mine, idx[k]["auc_window"]))
assert not bad, "window-unit self-check failed:\n" + "\n".join(map(str, bad))
print("self-check: window-unit areas reproduce results/external_validity_stratified.json exactly")

def perm_two_sided(sc, P, N, seed):
    obs = auc(sc, P, N)
    if obs is None: return None, None
    pool = [w for w in list(P) + list(N) if w in sc]; k = len([w for w in P if w in sc])
    rnd = random.Random(seed); c = 0; d0 = abs(obs - 0.5)
    for _ in range(PERM):
        rnd.shuffle(pool)
        v = auc(sc, set(pool[:k]), set(pool[k:]))
        if v is not None and abs(v - 0.5) >= d0 - 1e-12: c += 1
    return obs, (c + 1) / float(PERM + 1)

def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i]); m = len(ps)
    adj = [0.0] * m; run = 0.0
    for i, k in enumerate(order):
        run = max(run, (m - i) * ps[k]); adj[k] = min(1.0, run)
    return adj

out = {"generated": "2026-12-27", "protein": "F", "window_width": W,
       "unit": "residue class of the labelled start modulo the window width",
       "note": "classes partition the labelled set; each is residue-disjoint by "
               "construction; two-sided permutation; Holm within each family",
       "permutations": PERM, "seed": SEED, "families": {}}
for fam in sorted(L):
    d = L[fam]["labels"]["F"]
    P0 = {int(s) for s, v in d.items() if v["unambiguous"] == "pos"}
    N0 = {int(s) for s, v in d.items() if v["unambiguous"] == "neg"}
    if len(P0) < 3 or len(N0) < 3: continue
    allst = sorted(P0 | N0)
    classes = sorted({s % W for s in allst})
    evaluable = []
    for ph in classes:
        keep = [s for s in allst if s % W == ph]
        p = sum(1 for s in keep if s in P0); n = sum(1 for s in keep if s in N0)
        evaluable.append({"class": ph, "n": len(keep), "n_pos": p, "n_neg": n,
                          "evaluable": p >= 3 and n >= 3})
    rows = []; pv = []
    for name, sc in CFG.items():
        pp = []
        for e in evaluable:
            if not e["evaluable"]: continue
            keep = [s for s in allst if s % W == e["class"]]
            a, p = perm_two_sided(sc, {s for s in keep if s in P0},
                                  {s for s in keep if s in N0}, SEED + e["class"])
            if a is not None: pp.append({"class": e["class"], "area": round(a, 4), "p": round(p, 4)})
        if not pp: continue
        ar = [r["area"] for r in pp]; ps = [r["p"] for r in pp]
        rows.append({"configuration": name, "area_median": round(statistics.median(ar), 4),
                     "area_min": min(ar), "area_max": max(ar),
                     "p_median": round(statistics.median(ps), 4), "per_class": pp})
        pv.append(statistics.median(ps))
    for r, a in zip(rows, holm(pv)): r["p_holm"] = round(a, 4)
    out["families"][fam] = {"labelled_windows": len(allst), "pos": len(P0), "neg": len(N0),
                            "classes": evaluable, "rows": rows}

path = R("results", "external_thinned.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
for fam, dd in out["families"].items():
    ev = [c for c in dd["classes"] if c["evaluable"]]
    print("\n%s  %d labelled, %d pos, %d neg; %d of %d classes evaluable %s"
          % (fam, dd["labelled_windows"], dd["pos"], dd["neg"], len(ev), len(dd["classes"]),
             [(c["class"], c["n_pos"], c["n_neg"]) for c in ev]))
    for r in sorted(dd["rows"], key=lambda r: -r["area_median"]):
        print("   %-40s %.4f  (%.4f to %.4f)  p %.4f  Holm %.4f"
              % (r["configuration"], r["area_median"], r["area_min"], r["area_max"],
                 r["p_median"], r["p_holm"]))
print("\nwritten:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
