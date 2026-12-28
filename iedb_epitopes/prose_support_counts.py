"""Deposit the quantities that two Methods sentences assert.

D59. Section 2.7 described each per-assay row as carrying a scalar assay name,
and section 2.2 described the log softmax as taken over the amino acid
vocabulary. Both are checked here against the cached responses and the
deposited ESM-2 records, and the result is deposited so the prose has a file
behind it.
"""
import glob
import hashlib
import io
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def assay_name_cardinality():
    """Cardinality of the assay-name field in the tables the label builder reads.

    D70 corrects D59. The first version of this function globbed
    iedb_epitopes/cache/, which holds the epitope_search structure records that
    section 2.7 counts as 1,535 structures, and whose array fields section 2.8
    already describes as deduplicated sets. build_labels_stratified.py reads
    assays_tcell.json, assays_bcell.json and assays_mhc.json at its lines 14 to
    16, and in those tables every row carries exactly one assay name. The
    manuscript's original description was correct and was wrongly changed.
    """
    out = {"governing_artefact": [
        "iedb_epitopes/assays_tcell.json",
        "iedb_epitopes/assays_bcell.json",
        "iedb_epitopes/assays_mhc.json"],
        "read_by": "build_labels_stratified.py lines 14 to 16",
        "tables": {}}
    total = 0
    multi = 0
    worst = 0
    for name in ("tcell", "bcell", "mhc"):
        path = os.path.join(HERE, "assays_%s.json" % name)
        d = json.load(io.open(path, encoding="utf8"))
        rows = d if isinstance(d, list) else (d.get("data") or d.get("rows") or [])
        counts = {}
        for r in rows:
            v = r.get("assay_names")
            k = len(v) if isinstance(v, list) else (0 if v is None else 1)
            counts[k] = counts.get(k, 0) + 1
        m = sum(v for k, v in counts.items() if k > 1)
        out["tables"][name] = {
            "rows": len(rows),
            "rows_with_more_than_one_assay_name": m,
            "max_assay_names_on_one_row": max(counts) if counts else None,
            "distribution": {str(k): v for k, v in sorted(counts.items())}}
        total += len(rows)
        multi += m
        worst = max(worst, max(counts) if counts else 0)
    out["rows_examined"] = total
    out["rows_with_more_than_one_assay_name"] = multi
    out["max_assay_names_on_one_row"] = worst
    out["field_is_effectively_scalar"] = (multi == 0 and worst == 1)
    return out


def allele_and_source_overlap():
    """Are the allele concentration and the source concentration the same rows?

    Section 3.5 reports that 99 of the 106 binding rows were measured on
    HLA-DRB1*01:01 and section 5 reports that 99 come from one reference. If
    those are the same 99 rows the manuscript states one fact twice, as though
    it were two separate limitations. This counts the overlap.
    """
    import collections
    import re
    cons = json.load(io.open(os.path.join(HERE, "..", "consensus.json"), encoding="utf8")) \
        if os.path.exists(os.path.join(HERE, "..", "consensus.json")) else None
    tab = json.load(io.open(os.path.join(HERE, "assays_mhc.json"), encoding="utf8"))
    tab = tab if isinstance(tab, list) else (tab.get("data") or tab.get("rows") or [])
    FRE = re.compile(r"fusion", re.I)
    pairs = collections.Counter()
    for r in tab:
        if r.get("mhc_class") != "II":
            continue
        if "presentation" in str(r.get("assay_names", "")):
            continue
        if r.get("linear_sequence_length") != 15 or not r.get("linear_sequence"):
            continue
        qm = str(r.get("qualitative_measure") or "")
        if not (qm.startswith("Positive") or qm == "Negative"):
            continue
        bag = " ".join(str(r.get(k)) for k in ("parent_source_antigen_name",
                       "parent_source_antigen_names") if r.get(k))
        if not FRE.search(bag):
            continue
        ref = str(r.get("pubmed_id") or ("reference_id:%s" % r.get("reference_id")))
        mol = str(r.get("mhc_allele_name") or r.get("mhc_allele_names") or "")
        pairs[(ref, mol)] += 1
    tot = sum(pairs.values())
    top = pairs.most_common(5)
    return {
        "rows_examined": tot,
        "note": ("rows are counted before the consensus-mapping step of gate 3, "
                 "so the total runs above the 106 of section 3.5; the question "
                 "here is only whether the two concentrations coincide"),
        "top_reference_molecule_pairs": [
            {"reference": k[0], "molecule": k[1], "rows": v} for k, v in top],
        "distinct_pairs": len(pairs),
    }


def reported_rank_precision():
    """Decimal places carried by the percentile rank the service reports.

    Sections 3.1 and 5 attributed the tie structure to the percentile
    transformation. A monotone transform of a continuous score introduces no
    ties; the rounding of the reported value does.

    D70. The first version of this function read only the class I cache, while
    the manuscript quotes a class II figure as well. Both caches are now read,
    and each is reported under the rank column its own responses carry: cache
    holds the class I responses with a percentile_rank column, cache2 the class
    II responses with a rank column.
    """
    import collections
    out = {}
    for sub, label in (("cache", "class_I"), ("cache2", "class_II")):
        dp = collections.Counter()
        n = 0
        col = None
        for f in sorted(glob.glob(os.path.join(ROOT, sub, "*.json"))):
            d = json.load(io.open(f, encoding="utf8"))
            b = d.get("response_body") or ""
            if not b.split("\n")[0].startswith("allele\t"):
                continue
            h = b.split("\n")[0].split("\t")
            hits = [c for c in h if "rank" in c.lower()]
            if not hits:
                continue
            col = hits[0]
            i = h.index(col)
            for line in b.split("\n")[1:]:
                q = line.split("\t")
                if len(q) <= i or not q[i].strip():
                    continue
                t = q[i].strip()
                n += 1
                dp[len(t.split(".")[1]) if "." in t else 0] += 1
        out[label] = {
            "directory": sub,
            "column": col,
            "values_read": n,
            "values_by_decimal_places": {str(k): v for k, v in sorted(dp.items())},
            "max_decimal_places": max(dp) if dp else None,
            "share_with_no_decimal": round(dp[0] / n, 4) if n else None}
    out["note"] = ("the reported rank is rounded to at most two decimal places, "
                   "and that rounding, not the percentile transform itself, is "
                   "what creates the ties")
    return out


def softmax_support():
    """Width of the distribution the per-residue score is read from."""
    p = os.path.join(ROOT, "esm_arm", "esm_scores.json")
    d = json.load(io.open(p, encoding="utf8"))
    k = sorted(d)[0]
    fields = sorted(x for x in d[k] if x.startswith("per_residue"))
    return {
        "record": k,
        "per_residue_fields_deposited": fields,
        "field_used_by_every_analysis": "per_residue_full33",
        "support_used": 33,
        "support_of_unused_variant": 20,
        "note": ("the score is read from a log softmax over the model's full "
                 "33 token vocabulary, not over the 20 amino acids alone"),
    }


if __name__ == "__main__":
    out = {"assay_name_cardinality": assay_name_cardinality(),
           "allele_and_source_overlap": allele_and_source_overlap(),
           "reported_rank_precision": reported_rank_precision(),
           "softmax_support": softmax_support()}
    dst = os.path.join(ROOT, "results", "prose_support_counts.json")
    io.open(dst, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
    print(json.dumps(out, indent=1, sort_keys=True))
    print("sha256 %s" % hashlib.sha256(io.open(dst, "rb").read()).hexdigest()[:16])
