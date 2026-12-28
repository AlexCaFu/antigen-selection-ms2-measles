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

def human_host(r):
    """The assay host must be human.

    The retrieval constrains the antigen's source organism and nothing else, so these
    tables carry rows assayed in mice, rabbits and cattle. Every labelled window is then
    scored by percentile ranks over a 27 molecule human HLA panel. For the T cell class
    II family the non-human rows were the majority, 57.4 per cent of those supplying
    fusion protein labels, and 274 rows in that table carry the restriction string
    H2-d class II. A murine H-2 restricted outcome is not predictable by a human HLA
    class II method, so those rows were measuring something the predictor cannot
    address. The host field was present in the cached responses throughout. See D47.
    """
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")

SETS = {
 "mhc_classII_binding": (M, lambda r: human_host(r) and r.get("mhc_class") == "II" and "presentation" not in str(r.get("assay_names", ""))),
 "tcell_classII":       (T, lambda r: human_host(r) and r.get("mhc_class") == "II"),
 "bcell_linear":        (B, lambda r: human_host(r)),
}
# what the host constraint removes, deposited so the change is auditable
HOST_DROP = {}
for _n, (_tab, _w) in (("mhc_classII_binding", (M, lambda r: r.get("mhc_class") == "II" and "presentation" not in str(r.get("assay_names", "")))),
                       ("tcell_classII", (T, lambda r: r.get("mhc_class") == "II")),
                       ("bcell_linear", (B, lambda r: True))):
    _all = [r for r in _tab if _w(r)]
    _hum = [r for r in _all if human_host(r)]
    _hosts = {}
    for r in _all:
        if not human_host(r):
            _hosts[str(r.get("host_organism_name"))] = _hosts.get(str(r.get("host_organism_name")), 0) + 1
    HOST_DROP[_n] = {"rows_before_host_filter": len(_all), "rows_after": len(_hum),
                     "non_human_rows": len(_all) - len(_hum),
                     "non_human_hosts": dict(sorted(_hosts.items(), key=lambda x: -x[1]))}
    # The constraint does more than remove rows: non-human rows carry a different
    # outcome mix, so they disagreed with human rows on the same window and forced it
    # into the excluded mixed category. Deposited so that claim is checkable. See D56.
    def _qm(r):
        q = str(r.get("qualitative_measure") or "")
        return "pos" if q.startswith("Positive") else ("neg" if q == "Negative" else "other")
    def _tally(rows):
        t = {"pos": 0, "neg": 0, "other": 0}
        for r in rows: t[_qm(r)] += 1
        scored = t["pos"] + t["neg"]
        t["scored"] = scored
        t["negative_share_of_scored"] = round(t["neg"] / scored, 4) if scored else None
        return t
    _non = [r for r in _all if not human_host(r)]
    HOST_DROP[_n]["outcome_by_host"] = {"human": _tally(_hum), "non_human": _tally(_non)}
res = {"generated": "2026-12-28",
       "note": "one label set per assay family, families never pooled, assay host "
               "restricted to human (D47)",
       "host_constraint": HOST_DROP,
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
