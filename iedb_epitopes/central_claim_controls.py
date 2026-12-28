# Two controls for the central claim of manuscript two, neither of which the earlier
# versions carried.
#
# Control 1, the pooled label set at the residue class unit. The reported detection was a
# window unit result and the reported non detection a class unit result, so the contrast
# that carries the paper's claim crossed two units. This runs the pooled construction at
# the class unit under the same stratified permutation test, so the two are comparable.
#
# Control 2, the single allele control. The matched comparison sets one molecule against
# statistics taken over a panel of 27. Without scoring the other 26 alone, the design
# cannot separate "this molecule matches the assay" from "any one molecule beats an
# extreme value statistic over 27". Every panel molecule is scored alone here, from the
# same cached responses, so the control costs no new requests.
import json, io, os, glob, statistics, random, importlib.util, contextlib, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
import os as _os
W = 15
# Raised from 10,000 for the reason in D41: at that count the fourth decimal of every
# reported p value was Monte Carlo noise. The 95 percent half width is returned with
# each value so the reported precision can be checked rather than assumed.
PERM = int(_os.environ.get("PERM", "1000000")); SEED = 42

esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}

def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]; hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index("rank"); out = {}
    for l in lines[1:]:
        q = l.split("\t")
        if q[iL] == "15": out[int(q[iS])] = float(q[iP])
    return out

per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
tabs = per[SHA["F"]]
assert len(tabs) == 27, "expected the 27 molecule class II panel, got %d" % len(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))

def auc(sc, P, N):
    a = [sc[w] for w in P if w in sc]; b = [sc[w] for w in N if w in sc]
    if not a or not b: return None
    return sum(1.0 if x < y else 0.5 if x == y else 0.0 for x in a for y in b) / (len(a) * len(b))

def strat_test(sc, P, N, perm=PERM, seed=SEED):
    """Stratified permutation on the median area across evaluable residue classes."""
    allst = sorted(set(P) | set(N))
    ev = []
    for c in sorted({s % W for s in allst}):
        k = [s for s in allst if s % W == c]
        if sum(1 for s in k if s in P) >= 3 and sum(1 for s in k if s in N) >= 3: ev.append(c)
    if not ev: return None, None, [], []
    strata = {c: [s for s in allst if s % W == c] for c in ev}
    npos = {c: sum(1 for s in strata[c] if s in P) for c in ev}
    areas = [auc(sc, [s for s in strata[c] if s in P], [s for s in strata[c] if s in N]) for c in ev]
    if any(a is None for a in areas): return None, None, ev, []
    t_obs = statistics.median(areas)
    # The midranks of a class depend only on its scores, which the permutation does not
    # touch, so they are computed once and each draw becomes a sum rather than a pass
    # over every pair. Verified against the pairwise form below before use.
    def midranks(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
            m = (i + j + 2) / 2.0
            for k in range(i, j + 1): r[o[k]] = m
            i = j + 1
        return r
    rk = {c: midranks([sc[s] for s in strata[c]]) for c in ev}
    npair = {c: npos[c] * (len(strata[c]) - npos[c]) for c in ev}
    base = {c: npair[c] + npos[c] * (npos[c] + 1) / 2.0 for c in ev}
    obs_idx = {c: [i for i, s in enumerate(strata[c]) if s in P] for c in ev}
    chk = statistics.median([(base[c] - sum(rk[c][i] for i in obs_idx[c])) / npair[c] for c in ev])
    if abs(chk - t_obs) > 1e-12:
        raise AssertionError("midrank fast path disagrees with the pairwise area")
    rnd = random.Random(seed); d0 = abs(t_obs - 0.5); hit = 0
    for _ in range(perm):
        m = statistics.median([(base[c] - sum(rk[c][i] for i in
                                rnd.sample(range(len(strata[c])), npos[c]))) / npair[c] for c in ev])
        if abs(m - 0.5) >= d0 - 1e-12: hit += 1
    pv = (hit + 1) / float(perm + 1)
    return t_obs, pv, ev, areas

def strat_test_many(named_scores, P, N, perm=PERM, seed=SEED):
    """strat_test over several score functions that share one label set.

    Every configuration is judged against the same rearrangements, which is what
    sharing the draws means, and the draws are generated once rather than once per
    configuration. With 27 panel molecules that is the difference between a run of
    minutes and one of hours, and the values are identical to the per configuration
    form, which is checked by the midrank assertion inside this function.
    """
    allst = sorted(set(P) | set(N))
    ev = []
    for c in sorted({s % W for s in allst}):
        k = [s for s in allst if s % W == c]
        if sum(1 for s in k if s in P) >= 3 and sum(1 for s in k if s in N) >= 3: ev.append(c)
    if not ev: return {}, []
    strata = {c: [s for s in allst if s % W == c] for c in ev}
    npos = {c: sum(1 for s in strata[c] if s in P) for c in ev}

    def midranks(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
            m = (i + j + 2) / 2.0
            for k in range(i, j + 1): r[o[k]] = m
            i = j + 1
        return r

    spec = {}
    for name, sc in named_scores.items():
        if not all(s in sc for s in allst): continue
        areas = [auc(sc, [s for s in strata[c] if s in P], [s for s in strata[c] if s in N])
                 for c in ev]
        if any(a is None for a in areas): continue
        t_obs = statistics.median(areas)
        rk = {c: midranks([sc[s] for s in strata[c]]) for c in ev}
        npair = {c: npos[c] * (len(strata[c]) - npos[c]) for c in ev}
        base = {c: npair[c] + npos[c] * (npos[c] + 1) / 2.0 for c in ev}
        obs_idx = {c: [i for i, s in enumerate(strata[c]) if s in P] for c in ev}
        chk = statistics.median([(base[c] - sum(rk[c][i] for i in obs_idx[c])) / npair[c] for c in ev])
        if abs(chk - t_obs) > 1e-12:
            raise AssertionError("midrank fast path disagrees with the pairwise area for " + name)
        spec[name] = {"t": t_obs, "d0": abs(t_obs - 0.5), "rk": rk, "npair": npair,
                      "base": base, "areas": areas, "hit": 0}
    rnd = random.Random(seed)
    for _ in range(perm):
        dr = {c: rnd.sample(range(len(strata[c])), npos[c]) for c in ev}
        for v in spec.values():
            m = statistics.median([(v["base"][c] - sum(v["rk"][c][i] for i in dr[c])) / v["npair"][c]
                                   for c in ev])
            if abs(m - 0.5) >= v["d0"] - 1e-12: v["hit"] += 1
    out = {}
    for name, v in spec.items():
        pv = (v["hit"] + 1) / float(perm + 1)
        out[name] = {"t": v["t"], "p": pv, "areas": v["areas"],
                     "mc_half": 1.96 * ((pv * (1 - pv) / perm) ** 0.5)}
    return out, ev

def holm(ps):
    o = sorted(range(len(ps)), key=lambda i: ps[i]); m = len(ps); adj = [0.0] * m; run = 0.0
    for i, k in enumerate(o):
        run = max(run, (m - i) * ps[k]); adj[k] = min(1.0, run)
    return adj

# configurations, exactly as external_thinned.py defines them
CFG = {"min percentile rank": {s: min(tabs[a][s] for a in tabs) for s in starts},
       "median percentile rank": {s: statistics.median([tabs[a][s] for a in tabs]) for s in starts},
       "count of alleles below rank 10": {s: -sum(1 for a in tabs if tabs[a][s] < 10.0) for s in starts},
       "DRB1*01:01 percentile rank, matched": {s: tabs["HLA-DRB1*01:01"][s] for s in starts}}
for mn, vv in esm.items():
    m, p = mn.split("|")
    if p != "F": continue
    x = vv["per_residue_full33"]
    CFG["ESM-2 " + m.split("_")[1] + " w%d mean" % W] = {
        s: -sum(x[s-1:s-1+W]) / float(W) for s in starts if s - 1 + W <= len(x)}

out = {"generated": "2026-12-27", "protein": "F", "window_width": W,
       "permutations": PERM, "seed": SEED,
       "test": "stratified label permutation within residue classes on the median area across classes"}

# ---- Control 1: pooled labels at the residue class unit ----
spec = importlib.util.spec_from_file_location("decomp", R("iedb_epitopes", "label_construction_decomposition.py"))
mod = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    try: spec.loader.exec_module(mod)
    except SystemExit: pass
A = mod.labels["A_structure_no_class_no_family"]
P = {int(w) for w, v in A.items() if v == "pos"}; N = {int(w) for w, v in A.items() if v == "neg"}
rows = []; pv = []
res1, ev1 = strat_test_many(CFG, P, N)
for name in CFG:
    if name not in res1: continue
    r = res1[name]; areas = r["areas"]
    rows.append({"configuration": name, "area_window": round(auc(CFG[name], P, N), 4),
                 "class_median": round(r["t"], 4), "class_min": round(min(areas), 4),
                 "class_max": round(max(areas), 4), "p_stratified": round(r["p"], 4),
                 "p_stratified_mc_half_width_95": round(r["mc_half"], 5),
                 "evaluable_classes": ev1})
    pv.append(r["p"])
for r, a in zip(rows, holm(pv)): r["p_holm"] = round(a, 4)
rows.sort(key=lambda r: -r["class_median"])
out["pooled_at_class_unit"] = {
    "note": "the pooled construction of label_construction_decomposition.py, construction A, "
            "analysed at the residue class unit so that it is comparable with the per family sets",
    "pos": len(P), "neg": len(N),
    "evaluable_classes": rows[0]["evaluable_classes"] if rows else [], "rows": rows}

# ---- Control 2: every panel molecule scored alone ----
ls = json.load(io.open(R("results", "external_labels_stratified.json"), encoding="utf8"))
LF = ls["sets"]["mhc_classII_binding"]["labels"]["F"]
Pb = {int(s) for s, v in LF.items() if v["unambiguous"] == "pos"}
Nb = {int(s) for s, v in LF.items() if v["unambiguous"] == "neg"}
single = []
panel = {a: {s: tabs[a][s] for s in starts} for a in sorted(tabs)}
res2, _ev2 = strat_test_many(panel, Pb, Nb)
for a in sorted(tabs):
    r = res2.get(a)
    single.append({"allele": a, "area_window": round(auc(panel[a], Pb, Nb), 4),
                   "class_median": None if r is None else round(r["t"], 4),
                   "p_stratified": None if r is None else round(r["p"], 4),
                   "p_stratified_mc_half_width_95": None if r is None else round(r["mc_half"], 5)})
single.sort(key=lambda r: -r["area_window"])
wr = [r["allele"] for r in single].index("HLA-DRB1*01:01") + 1
by_c = sorted(single, key=lambda r: -(r["class_median"] or 0))
cr = [r["allele"] for r in by_c].index("HLA-DRB1*01:01") + 1
out["single_allele_control"] = {
    "note": "every molecule of the 27 member panel scored alone against the MHC class II "
            "binding labels, which were measured on HLA-DRB1*01:01",
    "n_pos": len(Pb), "n_neg": len(Nb),
    "rank_of_assayed_molecule_window": wr, "rank_of_assayed_molecule_class": cr,
    "panel_size": len(single), "rows": single}

# Importing this module for strat_test_many executes it. Without this guard the import
# also rewrites the results file, and construction_vs_power.py imports it with the draw
# count forced to one, which silently replaced every p value with 0.5. See D49.
if _os.environ.get("CCC_IMPORT_ONLY") == "1":
    raise SystemExit(0)
path = R("results", "central_claim_controls.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
print("=== Control 1: pooled labels at the residue class unit ===")
print("  %d pos / %d neg, evaluable classes %s" % (len(P), len(N), out["pooled_at_class_unit"]["evaluable_classes"]))
for r in rows: print("   %-36s window %.4f  class %.4f  p %.4f  Holm %.4f" % (
    r["configuration"], r["area_window"], r["class_median"], r["p_stratified"], r["p_holm"]))
print()
print("=== Control 2: single allele control ===")
print("  HLA-DRB1*01:01 ranks %d of %d at the window unit, %d of %d at the class unit" % (wr, len(single), cr, len(single)))
for r in single[:5]: print("   %-26s window %.4f  class %s  p %s" % (r["allele"], r["area_window"], r["class_median"], r["p_stratified"]))
print("   ...")
print()
print("written: results/central_claim_controls.json %s" % hashlib.sha256(io.open(path,"rb").read()).hexdigest()[:16])
