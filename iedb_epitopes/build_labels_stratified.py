# Build external experimental label sets from per-assay IEDB records, one set per
# assay family, with the MHC class stated.
#
# The earlier builder selected on structure type and peptide length only and
# pooled every outcome attached to a structure (D19), and epitope_search cannot
# attribute an outcome to an assay family in any case (D20). Families are kept
# separate here because pooling them destroys unambiguity: a window unanimous
# within one family can be mixed across families.
import json, io, os, re, collections, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
cons = json.load(io.open(os.path.join(ROOT, "measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}
T = json.load(io.open(os.path.join(HERE, "assays_tcell.json"), encoding="utf8"))
B = json.load(io.open(os.path.join(HERE, "assays_bcell.json"), encoding="utf8"))
M = json.load(io.open(os.path.join(HERE, "assays_mhc.json"), encoding="utf8"))

HRE = re.compile(r"h[ae]+magglutinin", re.I); FRE = re.compile(r"fusion", re.I)
def row_prot(r):
    bag = " ".join(str(r.get(k)) for k in ("parent_source_antigen_name",
                   "parent_source_antigen_names") if r.get(k))
    o = set()
    if HRE.search(bag): o.add("H")
    if FRE.search(bag): o.add("F")
    return o

def strat(tab, want):
    lab = {p: collections.defaultdict(lambda: {"pos": 0, "neg": 0}) for p in seq}
    used = 0
    for r in tab:
        if not want(r): continue
        s = r.get("linear_sequence")
        if not s or r.get("linear_sequence_length") != 15: continue
        qm = str(r.get("qualitative_measure") or "")
        if qm.startswith("Positive"): d = "pos"
        elif qm == "Negative": d = "neg"
        else: continue
        hit = False
        for p in row_prot(r):
            for i in range(len(seq[p]) - 14):
                if seq[p][i:i+15] == s:
                    lab[p][i+1][d] += 1; hit = True
        used += 1 if hit else 0
    out = {}
    for p in seq:
        d = {}
        for st, e in lab[p].items():
            u = "pos" if (e["pos"] > 0 and e["neg"] == 0) else ("neg" if (e["neg"] > 0 and e["pos"] == 0) else "mixed")
            d[str(st)] = {"unambiguous": u, "n_pos_assays": e["pos"], "n_neg_assays": e["neg"]}
        out[p] = d
    return out, used

SETS = {
 "mhc_classII_binding": (M, lambda r: r.get("mhc_class") == "II" and "presentation" not in str(r.get("assay_names", ""))),
 "tcell_classII":       (T, lambda r: r.get("mhc_class") == "II"),
 "bcell_linear":        (B, lambda r: True),
}
res = {"generated": "2026-12-26",
       "note": "one label set per assay family, families never pooled",
       "sets": {}}
for name, (tab, want) in SETS.items():
    o, used = strat(tab, want)
    counts = {}
    for p in ("H", "F"):
        counts[p] = {k: sum(1 for v in o[p].values() if v["unambiguous"] == k)
                     for k in ("pos", "neg", "mixed")}
        counts[p]["windows"] = len(o[p])
    res["sets"][name] = {"assay_rows_mapped": used, "counts": counts, "labels": o}
    print("%-22s %4d rows mapped   H %s   F %s" % (name, used, counts["H"], counts["F"]))

path = os.path.join(ROOT, "results", "external_labels_stratified.json")
with io.open(path, "w", encoding="utf8") as fh:
    json.dump(res, fh, indent=1, sort_keys=True)
print("written:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
