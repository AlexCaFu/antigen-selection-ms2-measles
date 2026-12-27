# The external benchmark, matched to the HLA molecule the labels were measured on.
#
# The prediction panel holds 27 class II molecules and the manuscript scores each
# window by aggregating across all of them. The fusion protein class II binding
# labels were not measured across that panel. Of the 106 contributing assay rows,
# 99 are HLA-DRB1*01:01, 6 are the HLA-DR1 serotype, which is the serological
# equivalent of DRB1*01, and 1 is HLA-DRB1*11:01. The benchmark is therefore a
# single-molecule panel, and aggregating predictions over 26 molecules that were
# never assayed injects noise of unmeasured size into the comparison.
#
# Both label molecules are in the prediction panel, so the matched comparison is
# available from the cached responses with no new service call: the DRB1*01:01
# percentile rank against the labels measured on DRB1*01:01.
import json, io, os, re, glob, collections, statistics, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
W = 15
seq = {k: (v["consensus"] if isinstance(v, dict) else v)
       for k, v in json.load(io.open(R("measles_consensus.json"), encoding="utf8")).items()}
M = json.load(io.open(R("iedb_epitopes", "assays_mhc.json"), encoding="utf8"))
esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
HRE = re.compile(r"h[ae]+magglutinin", re.I); FRE = re.compile(r"fusion", re.I)

def row_prot(r):
    bag = " ".join(str(r.get(k)) for k in ("parent_source_antigen_name",
                   "parent_source_antigen_names") if r.get(k))
    o = set()
    if HRE.search(bag): o.add("H")
    if FRE.search(bag): o.add("F")
    return o

def contributing(prot):
    out = []
    for r in M:
        if r.get("mhc_class") != "II" or "presentation" in str(r.get("assay_names", "")): continue
        s = r.get("linear_sequence")
        if not s or r.get("linear_sequence_length") != 15: continue
        qm = str(r.get("qualitative_measure") or "")
        if not (qm.startswith("Positive") or qm == "Negative"): continue
        if prot not in row_prot(r): continue
        if not any(seq[prot][i:i+W] == s for i in range(len(seq[prot]) - W + 1)): continue
        out.append(r)
    return out

def labels(rows, allele_ok):
    lab = collections.defaultdict(lambda: {"pos": 0, "neg": 0})
    for r in rows:
        if not allele_ok(str(r.get("mhc_allele_name") or "")): continue
        s = r["linear_sequence"]
        d = "pos" if str(r.get("qualitative_measure")).startswith("Positive") else "neg"
        for i in range(len(seq["F"]) - W + 1):
            if seq["F"][i:i+W] == s: lab[i+1][d] += 1
    P = {w for w, e in lab.items() if e["pos"] > 0 and e["neg"] == 0}
    N = {w for w, e in lab.items() if e["neg"] > 0 and e["pos"] == 0}
    return P, N, sum(1 for e in lab.values() if e["pos"] > 0 and e["neg"] > 0)

def parse(b):
    L = [l for l in b.split("\n") if l.strip()]; h = L[0].split("\t")
    iS, iL, iP = h.index("start"), h.index("length"), h.index("rank"); o = {}
    for l in L[1:]:
        p = l.split("\t")
        if p[iL] == str(W): o[int(p[iS])] = float(p[iP])
    return o

per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if d.get("sequence_sha256") == SHA["F"] and b.split("\n")[0].startswith("allele\t"):
        per[d["allele_requested"]] = parse(b)
al = sorted(per); starts = sorted(set.intersection(*[set(t) for t in per.values()]))
Mx = {s: [per[a][s] for a in al] for s in starts}
SCORES = {"DRB1*01:01 percentile rank, matched": per["HLA-DRB1*01:01"],
          "min percentile rank": {s: min(v) for s, v in Mx.items()},
          "median percentile rank": {s: statistics.median(v) for s, v in Mx.items()},
          "count of alleles below rank 10": {s: -sum(1 for x in v if x < 10.0) for s, v in Mx.items()}}

def auc(sc, P, N):
    # orientation as in external_validity_stratified.py: a lower score is stronger
    a = [sc[w] for w in P if w in sc]; b = [sc[w] for w in N if w in sc]
    if len(a) < 3 or len(b) < 3: return None
    return sum((1.0 if x < y else 0.5 if x == y else 0.0) for x in a for y in b) / (len(a) * len(b))

rows = contributing("F")
prov = collections.Counter(str(r.get("mhc_allele_name") or "") for r in rows)
out = {"generated": "2026-12-27", "protein": "F", "panel_size": len(al),
       "note": "the class II binding labels are a single-molecule panel; the matched "
               "comparison uses the percentile rank of the molecule actually assayed",
       "assay_rows_contributing_F_labels": len(rows),
       "rows_by_assayed_molecule": dict(prov.most_common()),
       "label_molecules_in_prediction_panel": {k: (k in al or "HLA-DRB1*01:01" in al)
                                               for k in prov},
       "label_sets": {}}
for name, ok in (("DRB1_01_01_strict", lambda a: a == "HLA-DRB1*01:01"),
                 ("DRB1_01_01_with_DR1_serotype", lambda a: a in ("HLA-DRB1*01:01", "HLA-DR1")),
                 ("all_class_II_binding_rows", lambda a: True)):
    P, N, mix = labels(rows, ok)
    out["label_sets"][name] = {"pos": len(P), "neg": len(N), "mixed": mix,
                               "window_areas": {k: auc(sc, P, N) for k, sc in SCORES.items()}}

path = R("results", "allele_matched_external.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
print("assayed molecules behind the %d contributing rows:" % len(rows))
for k, v in prov.most_common(): print("   %-20s %d" % (k, v))
for nm, d in out["label_sets"].items():
    print("\n%s: %d pos, %d neg" % (nm, d["pos"], d["neg"]))
    for k, v in d["window_areas"].items():
        print("   %-40s %s" % (k, "%.4f" % v if v is not None else "n/a"))
print("\nwritten:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
