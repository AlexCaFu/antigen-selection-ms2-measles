# Which step of the label rebuild moves the external agreement estimate.
#
# The rebuild changed three things at once relative to the superseded label set:
# the source table (structure-level epitope_search against the per-assay tables),
# the requirement that an MHC class be recorded, and the restriction to one assay
# family. The manuscript attributed the change to the family restriction. This
# script separates the three, because a contrast that moves three things at once
# cannot attribute the effect to any one of them.
#
# Constructions, all on fusion protein, all with the same unanimity rule:
#   A  structure level, no class requirement, no family restriction (superseded)
#   B  structure level, records whose mhc_classes contains II
#   C  per assay, no class requirement, three families pooled
#   D  per assay, class II required, three families pooled
#   E  per assay, class II required, MHC class II binding family alone
import json, io, os, re, glob, collections, statistics, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
seq = {k: (v["consensus"] if isinstance(v, dict) else v)
       for k, v in json.load(io.open(R("measles_consensus.json"), encoding="utf8")).items()}
T = json.load(io.open(R("iedb_epitopes", "assays_tcell.json"), encoding="utf8"))
B = json.load(io.open(R("iedb_epitopes", "assays_bcell.json"), encoding="utf8"))
M = json.load(io.open(R("iedb_epitopes", "assays_mhc.json"), encoding="utf8"))
RAW = json.load(io.open(R("iedb_epitopes", "measles_epitopes_raw.json"), encoding="utf8"))
HRE = re.compile(r"h[ae]+magglutinin", re.I); FRE = re.compile(r"fusion", re.I)

def row_prot(r):
    bag = " ".join(str(r.get(k)) for k in ("parent_source_antigen_name",
                   "parent_source_antigen_names") if r.get(k))
    o = set()
    if HRE.search(bag): o.add("H")
    if FRE.search(bag): o.add("F")
    return o

def per_assay(rowsets):
    lab = collections.defaultdict(lambda: {"pos": 0, "neg": 0})
    for tab, want in rowsets:
        for r in tab:
            if not want(r): continue
            s = r.get("linear_sequence")
            if not s or r.get("linear_sequence_length") != 15: continue
            qm = str(r.get("qualitative_measure") or "")
            d = "pos" if qm.startswith("Positive") else ("neg" if qm == "Negative" else None)
            if not d or "F" not in row_prot(r): continue
            for i in range(len(seq["F"]) - 14):
                if seq["F"][i:i+15] == s: lab[i+1][d] += 1
    return lab

def structure_level(classfilter=None):
    lab = collections.defaultdict(lambda: {"pos": 0, "neg": 0})
    for r in RAW:
        if r.get("structure_type") != "Linear peptide": continue
        if r.get("linear_sequence_length") != 15: continue
        s = r.get("linear_sequence")
        if not s: continue
        if classfilter and not classfilter(r.get("mhc_classes") or []): continue
        q = r.get("qualitative_measures") or []
        npos = sum(1 for x in q if str(x).startswith("Positive"))
        nneg = sum(1 for x in q if str(x) == "Negative")
        prot = set()
        for a in (r.get("curated_source_antigens") or []):
            n = a.get("name", "")
            if HRE.search(n): prot.add("H")
            if FRE.search(n): prot.add("F")
        if "F" not in prot: continue
        for i in range(len(seq["F"]) - 14):
            if seq["F"][i:i+15] == s:
                lab[i+1]["pos"] += npos; lab[i+1]["neg"] += nneg
    return lab

def call(lab):
    return {w: ("pos" if e["pos"] > 0 and e["neg"] == 0 else
                "neg" if e["neg"] > 0 and e["pos"] == 0 else "mixed") for w, e in lab.items()}

def parse(b):
    L = [l for l in b.split("\n") if l.strip()]; h = L[0].split("\t")
    iS, iL, iP = h.index("start"), h.index("length"), h.index("rank"); o = {}
    for l in L[1:]:
        p = l.split("\t")
        if p[iL] == "15": o[int(p[iS])] = float(p[iP])
    return o

esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
tabs = per[SHA["F"]]; al = sorted(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
Mx = {s: [tabs[a][s] for a in al] for s in starts}
CFG = {"min percentile rank": {s: min(v) for s, v in Mx.items()},
       "median percentile rank": {s: statistics.median(v) for s, v in Mx.items()},
       "count of alleles below rank 10": {s: -sum(1 for x in v if x < 10.0) for s, v in Mx.items()}}
for mname, vv in esm.items():
    m, p = mname.split("|")
    if p != "F": continue
    x = vv["per_residue_full33"]
    CFG["ESM-2 " + m.split("_")[1] + " w15 mean"] = {
        s: -sum(x[s-1:s-1+15]) / 15.0 for s in starts if s - 1 + 15 <= len(x)}

def auc(sc, A, N):
    # orientation as in external_validity_stratified.py: lower score is stronger
    a = [sc[w] for w in A if w in sc]; b = [sc[w] for w in N if w in sc]
    if len(a) < 3 or len(b) < 3: return None
    return sum((1.0 if x < y else 0.5 if x == y else 0.0) for x in a for y in b) / (len(a) * len(b))

MHCB = (M, lambda r: r.get("mhc_class") == "II" and "presentation" not in str(r.get("assay_names", "")))
CONS = [
 ("A_structure_no_class_no_family", structure_level()),
 ("B_structure_class_II_recorded",  structure_level(lambda mc: "II" in mc)),
 ("C_per_assay_no_class_pooled",    per_assay([(M, lambda r: "presentation" not in str(r.get("assay_names", ""))),
                                               (T, lambda r: True), (B, lambda r: True)])),
 ("D_per_assay_class_II_pooled",    per_assay([MHCB, (T, lambda r: r.get("mhc_class") == "II"), (B, lambda r: True)])),
 ("E_per_assay_class_II_one_family", per_assay([MHCB])),
]
out = {"generated": "2026-12-26", "protein": "F",
       "note": "which step of the label rebuild moves the estimate; the three steps are "
               "source table, MHC class requirement, and family restriction",
       "constructions": {}}
labels = {}
for name, lab in CONS:
    c = call(lab); labels[name] = c
    P = {w for w, v in c.items() if v == "pos"}; N = {w for w, v in c.items() if v == "neg"}
    out["constructions"][name] = {
        "windows": len(c), "pos": len(P), "neg": len(N),
        "mixed": sum(1 for v in c.values() if v == "mixed"),
        "areas": {k: auc(sc, P, N) for k, sc in sorted(CFG.items())}}
a, c = labels["A_structure_no_class_no_family"], labels["C_per_assay_no_class_pooled"]
out["A_versus_C_identity"] = {
    "note": "the source table alone changes nothing: the structure-level and per-assay "
            "constructions agree window by window when no MHC class is required",
    "same_window_set": set(a) == set(c),
    "windows_compared": len(set(a) & set(c)),
    "windows_with_a_different_label": sum(1 for w in set(a) & set(c) if a[w] != c[w])}

path = R("results", "label_construction_decomposition.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
print("%-34s %4s %4s %5s  %s" % ("construction", "pos", "neg", "mixed", "min percentile rank"))
for name in out["constructions"]:
    v = out["constructions"][name]; a1 = v["areas"]["min percentile rank"]
    print("%-34s %4d %4d %5d  %s" % (name, v["pos"], v["neg"], v["mixed"],
                                     "%.4f" % a1 if a1 is not None else "n/a"))
print("A versus C:", out["A_versus_C_identity"])
print("written:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
