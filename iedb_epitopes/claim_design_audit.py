# Quantities required by the claim and design audit of 26 December 2026.
#
# Three gates failed on manuscript version 4 and each failure needs a deposited
# number rather than a reading of the code.
#
# Gate 1. The manuscript asserted that the pooled label set pooled outcomes for
# the same peptides. This script measures how far that is true: the overlap
# between the pooled window set and each family window set, whether any shared
# window changes label between the two constructions, and the area obtained on
# the shared windows under each construction. If no label flips, pooling does not
# change the label of a window it retains, and the estimate moves because the
# benchmark covers different windows.
#
# Gate 3. Tiles remove dependence between overlapping windows and do nothing
# about dependence through shared provenance. This script counts the distinct
# source references behind each family's fusion protein labels, applying the same
# filters as build_labels_stratified.py so the counts are those labels' own.
#
# Gate 10. With seven positive tiles against twenty six negative, one tile is a
# seventh of the positive class. This script deletes each tile in turn and
# records the range, so no tile area is quoted without it.
import json, io, os, glob, collections, re, statistics, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
W = 15
cons = json.load(io.open(os.path.join(ROOT, "measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}
STRAT = json.load(io.open(os.path.join(ROOT, "results", "external_labels_stratified.json"), encoding="utf8"))["sets"]
POOL = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
TAB = {n: json.load(io.open(os.path.join(HERE, "assays_%s.json" % n), encoding="utf8"))
       for n in ("mhc", "tcell", "bcell")}
def human_host(r):
    """Same host constraint the label build applies (D47); provenance must match it."""
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")

FAM = {"mhc_classII_binding": ("mhc", lambda r: human_host(r) and r.get("mhc_class") == "II"
                               and "presentation" not in str(r.get("assay_names", ""))),
       "tcell_classII":       ("tcell", lambda r: human_host(r) and r.get("mhc_class") == "II"),
       "bcell_linear":        ("bcell", lambda r: human_host(r))}

def parse(body, want_len="15", rank_col="rank"):
    lines = [l for l in body.split("\n") if l.strip()]; hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index(rank_col); out = {}
    for l in lines[1:]:
        p = l.split("\t")
        if p[iL] != want_len: continue
        out[int(p[iS])] = float(p[iP])
    return out

per = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if not b.split("\n")[0].startswith("allele\t"): continue
    per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}

def configs(prot):
    tabs = per[SHA[prot]]; alleles = sorted(tabs)
    starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
    M = {st: [tabs[a][st] for a in alleles] for st in starts}
    c = {"min percentile rank": {st: min(v) for st, v in M.items()},
         "median percentile rank": {st: statistics.median(v) for st, v in M.items()},
         "count of alleles below rank 10": {st: -sum(1 for x in v if x < 10.0) for st, v in M.items()}}
    for mname, vv in esm.items():
        m, p = mname.split("|")
        if p != prot: continue
        x = vv["per_residue_full33"]
        c["ESM-2 " + m.split("_")[1] + " w%d mean" % W] = {
            st: -sum(x[st-1:st-1+W]) / float(W) for st in starts if st - 1 + W <= len(x)}
    return c

def auc(sc, P, N):
    # Ties at half credit. The orientation matches external_validity_stratified.py
    # and R/verify_all.R: a lower score is the stronger prediction, so a positive
    # scoring below a negative counts as a win. Computing it the other way round
    # returns the complement and was the first form of this script (D25).
    P = [sc[w] for w in P if w in sc]; N = [sc[w] for w in N if w in sc]
    if not P or not N: return None
    g = sum((1.0 if a < b else 0.5 if a == b else 0.0) for a in P for b in N)
    return g / (len(P) * len(N))

def unamb(d):
    return ({int(s) for s, v in d.items() if v["unambiguous"] == "pos"},
            {int(s) for s, v in d.items() if v["unambiguous"] == "neg"})

out = {"generated": "2026-12-26",
       "note": "claim and design audit quantities, manuscript two version 4",
       "protein": "F",
       "window_width": W}

# ---- gate 1: construction overlap and cross construction label agreement ----
pp, pn = unamb(POOL["F"]); pooled = pp | pn
fam = {k: unamb(v["labels"]["F"]) for k, v in STRAT.items()}
g1 = {"pooled_counts": {"pos": len(pp), "neg": len(pn), "windows": len(pooled)},
      "families": {}}
for k, (fp, fn) in fam.items():
    fw = fp | fn; shared = fw & pooled
    flips = sum(1 for w in shared if ((w in pp) != (w in fp)))
    g1["families"][k] = {"windows": len(fw), "pos": len(fp), "neg": len(fn),
                         "shared_with_pooled": len(shared),
                         "label_flips_on_shared": flips}
allfam = set().union(*[p | n for p, n in fam.values()])
g1["union_of_families"] = {"windows": len(allfam),
                           "shared_with_pooled": len(allfam & pooled),
                           "pooled_windows_in_no_family": len(pooled - allfam)}
CFG = configs("F")
mp, mn = fam["mhc_classII_binding"]
shared = (mp | mn) & pooled
outside = pooled - (mp | mn)
g1["areas_on_shared_windows"] = {}
g1["areas_on_pooled_windows_outside_mhc_family"] = {}
for name, sc in sorted(CFG.items()):
    g1["areas_on_shared_windows"][name] = {
        "pooled_labels": auc(sc, pp & shared, pn & shared),
        "family_labels": auc(sc, mp & shared, mn & shared)}
    g1["areas_on_pooled_windows_outside_mhc_family"][name] = auc(sc, pp & outside, pn & outside)
g1["shared_window_counts"] = {"windows": len(shared),
                              "pooled_pos": len(pp & shared), "pooled_neg": len(pn & shared),
                              "family_pos": len(mp & shared), "family_neg": len(mn & shared)}
g1["outside_window_counts"] = {"windows": len(outside),
                               "pos": len(pp & outside), "neg": len(pn & outside)}
out["gate_1_construction_overlap"] = g1

# ---- gate 3: source reference provenance of each family's fusion labels ----
HRE = re.compile(r"h[ae]+magglutinin", re.I); FRE = re.compile(r"fusion", re.I)
def row_prot(r):
    bag = " ".join(str(r.get(k)) for k in ("parent_source_antigen_name",
                   "parent_source_antigen_names") if r.get(k))
    o = set()
    if HRE.search(bag): o.add("H")
    if FRE.search(bag): o.add("F")
    return o

g3 = {}
for name, (tabname, want) in FAM.items():
    refs = collections.Counter(); rows = 0
    for r in TAB[tabname]:
        if not want(r): continue
        s = r.get("linear_sequence")
        if not s or r.get("linear_sequence_length") != 15: continue
        qm = str(r.get("qualitative_measure") or "")
        if not (qm.startswith("Positive") or qm == "Negative"): continue
        if "F" not in row_prot(r): continue
        if not any(seq["F"][i:i+15] == s for i in range(len(seq["F"]) - 14)): continue
        rows += 1
        refs[str(r.get("pubmed_id") or ("reference_id:%s" % r.get("reference_id")))] += 1
    top = refs.most_common(1)[0] if refs else (None, 0)
    g3[name] = {"assay_rows_contributing_F_labels": rows,
                "distinct_source_references": len(refs),
                "largest_reference": {"id": top[0], "rows": top[1],
                                      "share": (round(top[1] / rows, 4) if rows else None)},
                "rows_per_reference": dict(refs.most_common())}
out["gate_3_reference_provenance"] = g3

# ---- gate 10: leave one tile out range for every tile area ----
def tiles(P, N, phase):
    allst = sorted(P | N); t0 = min(allst) - phase; tt = {}
    for s in allst: tt.setdefault((s - t0) // W, []).append(s)
    tl = {}
    for t, ss in tt.items():
        p = sum(1 for s in ss if s in P); n = sum(1 for s in ss if s in N)
        if p > n: tl[t] = 1
        elif n > p: tl[t] = 0
    return tt, tl

g10 = {}
for fname, (P, N) in fam.items():
    if len(P) < 3 or len(N) < 3: continue
    g10[fname] = {}
    for name, sc in sorted(CFG.items()):
        base = []; lo = []; hi = []; nP = []; nN = []
        for ph in range(W):
            tt, tl = tiles(P, N, ph)
            tv = {t: statistics.fmean([sc[s] for s in tt[t] if s in sc])
                  for t in tl if any(s in sc for s in tt[t])}
            Pt = [t for t in tv if tl[t] == 1]; Nt = [t for t in tv if tl[t] == 0]
            if len(Pt) < 4 or len(Nt) < 4: continue
            a = auc(tv, Pt, Nt)
            if a is None: continue
            loo = [auc(tv, [q for q in Pt if q != x], Nt) for x in Pt] + \
                  [auc(tv, Pt, [q for q in Nt if q != x]) for x in Nt]
            loo = [x for x in loo if x is not None]
            base.append(a); lo.append(min(loo)); hi.append(max(loo))
            nP.append(len(Pt)); nN.append(len(Nt))
        if not base: continue
        g10[fname][name] = {"tile_median_area": round(statistics.median(base), 4),
                            "leave_one_tile_out_min": round(min(lo), 4),
                            "leave_one_tile_out_max": round(max(hi), 4),
                            "positive_tiles": sorted(set(nP)), "negative_tiles": sorted(set(nN))}
out["gate_10_leave_one_tile_out"] = g10

path = os.path.join(ROOT, "results", "claim_design_audit.json")
with io.open(path, "w", encoding="utf8") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
print("written:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
for k, v in g1["families"].items():
    print("  %-22s windows %3d  shared %3d  flips %d" % (k, v["windows"], v["shared_with_pooled"], v["label_flips_on_shared"]))
print("  pooled in no family:", g1["union_of_families"]["pooled_windows_in_no_family"])
for k, v in g3.items():
    print("  %-22s %4d rows  %2d refs  largest %.0f%%" % (k, v["assay_rows_contributing_F_labels"],
          v["distinct_source_references"], 100 * (v["largest_reference"]["share"] or 0)))
