# Deposits the collection and record counts that the manuscript states in its
# Methods, so that every such number traces to a result file rather than to an
# earlier session. Also deposits two quantities that were previously reported in
# the text without a deposited source: the parallelism check on the epitope
# table's array fields, and the attainable maximum area given each score's ties.
import collections, glob, io, json, os, re, statistics
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
R = lambda *p: os.path.join(ROOT, *p)
out = {"generated": "2026-12-26", "note": "counts stated in the Methods, recomputed from deposited inputs"}

# ---- sequence collections, by record and by distinct haplotype ----
SPEC = (("H", "seqs_H.txt", 617), ("F", "seqs_F.txt", 550))
coll = {}
for prot, fn, modal in SPEC:
    recs = []
    for line in io.open(R(fn), encoding="utf8"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and len(p[2]) == modal:
            recs.append((p[0], p[1], p[2]))
    by_seq = collections.Counter(r[2] for r in recs)
    by_gt = collections.Counter(r[1] for r in recs)
    coll[prot] = {"n_records": len(recs),
                  "n_distinct_haplotypes": len(by_seq),
                  "commonest_haplotype_records": max(by_seq.values()),
                  "records_by_genotype": dict(by_gt.most_common()),
                  "records_genotype_D8": by_gt.get("D8", 0),
                  "reference_length": modal,
                  "distinct_record_lengths": len({len(r[2]) for r in recs})}
out["sequence_collections"] = coll

# ---- per-assay table row counts ----
rows = {}
for name in ("tcell", "bcell", "mhc"):
    f = R("iedb_epitopes", "assays_%s.json" % name)
    if os.path.exists(f):
        d = json.load(io.open(f, encoding="utf8"))
        key = {"tcell": "tcell_id", "bcell": "bcell_id", "mhc": "elution_id"}[name]
        rows[name] = {"rows": len(d), "distinct_ids": len({r.get(key) for r in d})}
out["assay_table_rows"] = rows

# ---- epitope_search array fields are not parallel ----
raw = json.load(io.open(R("iedb_epitopes", "measles_epitopes_raw.json"), encoding="utf8"))
eq = ne = 0
for r in raw:
    if r.get("structure_type") != "Linear peptide" or r.get("linear_sequence_length") != 15: continue
    a = r.get("assay_names") or []; q = r.get("qualitative_measures") or []
    if not a or not q: continue
    if len(a) == len(q): eq += 1
    else: ne += 1
out["epitope_search_array_parallelism"] = {
    "note": "assay_names and qualitative_measures are deduplicated sets, not parallel arrays",
    "fifteen_mer_records_equal_length": eq,
    "fifteen_mer_records_unequal_length": ne}

# ---- attainable maximum area given each configuration's tie structure ----
esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]; hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index("rank"); o = {}
    for l in lines[1:]:
        q = l.split("\t")
        if q[iL] == "15": o[int(q[iS])] = float(q[iP])
    return o
per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
tabs = per[SHA["F"]]; alle = sorted(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
M = {st: [tabs[a][st] for a in alle] for st in starts}
CFG = {"min percentile rank": {st: min(v) for st, v in M.items()},
       "median percentile rank": {st: statistics.median(v) for st, v in M.items()},
       "count of alleles below rank 10": {st: -sum(1 for x in v if x < 10.0) for st, v in M.items()}}
for mn, vv in esm.items():
    m, p = mn.split("|")
    if p != "F": continue
    x = vv["per_residue_full33"]
    CFG["ESM-2 " + m.split("_")[1] + " w15 mean"] = {st: -sum(x[st-1:st-1+15])/15.0
                                                     for st in starts if st-1+15 <= len(x)}
ls = json.load(io.open(R("results", "external_labels_stratified.json"), encoding="utf8"))
LF = ls["sets"]["mhc_classII_binding"]["labels"]["F"]
pos = sorted(int(s) for s, v in LF.items() if v["unambiguous"] == "pos")
neg = sorted(int(s) for s, v in LF.items() if v["unambiguous"] == "neg")
ceil = {}
for name, sc in CFG.items():
    v = np.array([sc[s] for s in pos] + [sc[s] for s in neg])
    o = np.argsort(v, kind="stable"); best = np.zeros(len(v), dtype=int); best[o[:len(pos)]] = 1
    P, N = v[best == 1], v[best == 0]
    ceil[name] = {"resolution": len(set(sc.values())) / len(sc),
                  "attainable_max_area": float(np.mean((P[:, None] < N[None, :]) + 0.5*(P[:, None] == N[None, :])))}
out["attainable_maximum_area"] = {
    "note": "largest tie-aware area each score could reach if labels were assigned in its own favour",
    "labels": "fusion protein, MHC class II binding family",
    "n_pos": len(pos), "n_neg": len(neg), "by_configuration": ceil}

# Composition of the epitope table, which section 2.8 states. These are counts of
# records and of distinct outcome categories, not of assays, for the reason given
# there: the array fields are deduplicated sets (D20).
import collections as _c
_raw = json.load(io.open(R("iedb_epitopes", "measles_epitopes_raw.json"), encoding="utf8"))
_seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in
        json.load(io.open(R("measles_consensus.json"), encoding="utf8")).items()}
def _maps(x):
    return any(_seq[p][i:i+15] == x for p in _seq for i in range(len(_seq[p]) - 14))
_recs = [r for r in _raw if r.get("linear_sequence")
         and len(r["linear_sequence"]) == 15 and _maps(r["linear_sequence"])]
_cls = _c.Counter(); _fam = _c.Counter()
for r in _recs:
    v = r.get("mhc_classes")
    _cls["+".join(sorted(str(x) for x in v)) if isinstance(v, list) and v else "none"] += 1
    for a in (r.get("assay_names") or []): _fam[str(a)] += 1
out["epitope_table_composition"] = {
    "note": "epitope_search records of length 15 that map to a project consensus",
    "structures_returned_by_query": len(_raw),
    "fifteen_mer_records_mapping_to_a_consensus": len(_recs),
    "by_mhc_class_recorded": dict(_cls),
    "by_assay_name": dict(_fam.most_common())}

path = R("results", "provenance_counts.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
for p in ("H", "F"):
    c = coll[p]
    print("%s: %d records, %d distinct haplotypes, commonest %d, genotype D8 %d, %d distinct lengths"
          % (p, c["n_records"], c["n_distinct_haplotypes"], c["commonest_haplotype_records"],
             c["records_genotype_D8"], c["distinct_record_lengths"]))
print("assay rows:", {k: v["rows"] for k, v in rows.items()})
print("array parallelism: %d equal, %d unequal" % (eq, ne))
for k, v in ceil.items(): print("   ceiling %-32s res %.4f  max %.4f" % (k, v["resolution"], v["attainable_max_area"]))
print("epitope table: %d structures returned, %d mapped 15-mers, classes %s"
      % (len(_raw), len(_recs), dict(_cls)))
print("written results/provenance_counts.json")
