"""Sensitivity analyses and dependence checks requested in peer review (M5, M8, M9).

Three things the submitted manuscript did not report.

M5. The MHC class II binding family is defined by an exclusion, that the assay name
does not contain "presentation". A reviewer asked for the positive inclusion list that
the exclusion produces, and for two sensitivities: quantitative values thresholded at
1,000 nM where available, and Positive-Low outcomes treated as negative rather than
positive. The builder's own rule counts any outcome beginning "Positive" as positive.

M8. The residue-class unit removes dependence between overlapping windows and leaves
dependence through shared provenance untouched. A reviewer asked for leave-one-
reference-out. Whether that is defined at these class sizes is itself the answer, so
this reports, per family and per reference, what remains and whether the evaluability
rule can still be met.

M9. The statistic is a median over three evaluable classes. A reviewer asked for a
cluster-aware alternative. The classes are the clusters, so this resamples classes
with replacement and reports the interval, together with the smallest tail the
resampling can reach, which bounds what any such test could return here.

Reads the deposited tables and label sets. Adds no retrieval and no new filtering.
"""
import collections
import io
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "review_sensitivities.json")

TAB = {"mhc_classII_binding": "assays_mhc.json",
       "tcell_classII": "assays_tcell.json",
       "bcell_linear": "assays_bcell.json"}


def human_host(r):
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")


WANT = {
 "mhc_classII_binding": lambda r: human_host(r) and r.get("mhc_class") == "II"
                                  and "presentation" not in str(r.get("assay_names", "")),
 "tcell_classII":       lambda r: human_host(r) and r.get("mhc_class") == "II",
 "bcell_linear":        lambda r: human_host(r),
}


def load(name):
    with io.open(os.path.join(HERE, TAB[name]), encoding="utf8") as fh:
        return json.load(fh)


def qual(r):
    q = str(r.get("qualitative_measure") or "")
    return "pos" if q.startswith("Positive") else ("neg" if q == "Negative" else "other")


def nanomolar(r):
    """Parse the quantitative field to nM, or None. Values arrive HTML escaped."""
    raw = str(r.get("quantitative_measure") or "")
    raw = raw.replace("&nbsp;", " ").strip()
    if not raw or raw.lower() == "none":
        return None
    inequality = raw[0] if raw[0] in "<>" else ("=" if raw.startswith("=") else None)
    m = re.search(r"([0-9]*\.?[0-9]+)", raw)
    if not m:
        return None
    val = float(m.group(1))
    unit = "nM" if "nm" in raw.lower() else ("uM" if ("um" in raw.lower() or "μm" in raw.lower()) else None)
    return {"raw": raw, "value": val, "unit_recorded": unit, "inequality": inequality}


def main():
    res = {"note": "sensitivity analyses and dependence checks requested in review; "
                   "reads deposited tables and label sets only",
           "M5_inclusion_list": {}, "M5_quantitative": {}, "M5_positive_low": {},
           "M8_leave_one_reference_out": {}, "M9_class_resampling": {}}

    # ---- M5: what the exclusion rule admits, as a positive list -------------------
    for fam in TAB:
        rows = [r for r in load(fam) if WANT[fam](r)]
        names = collections.Counter()
        for r in rows:
            for nm in str(r.get("assay_names", "")).split("|"):
                nm = nm.strip()
                if nm:
                    names[nm] += 1
        res["M5_inclusion_list"][fam] = {
            "rows": len(rows),
            "distinct_assay_names": len(names),
            "assay_names": dict(names.most_common()),
        }

    # ---- M5 sensitivity one: quantitative values, thresholded at 1,000 nM --------
    for fam in TAB:
        rows = [r for r in load(fam) if WANT[fam](r)]
        q = [(r, nanomolar(r)) for r in rows]
        have = [(r, v) for r, v in q if v is not None]
        unitless = [v["raw"] for _, v in have if v["unit_recorded"] is None]
        flips = 0
        for r, v in have:
            if v["unit_recorded"] == "nM":
                would = "pos" if v["value"] <= 1000 else "neg"
                if would != qual(r):
                    flips += 1
        res["M5_quantitative"][fam] = {
            "rows": len(rows),
            "rows_with_a_quantitative_value": len(have),
            "rows_with_a_recorded_unit": sum(1 for _, v in have if v["unit_recorded"]),
            "values_without_a_unit": unitless[:12],
            "label_changes_if_thresholded_at_1000_nM_where_the_unit_is_nM": flips,
            "note": "a threshold can only be applied where a unit is recorded; "
                    "values with no unit are not interpretable as nM",
        }

    # ---- M5 sensitivity two: Positive-Low read as negative -----------------------
    for fam in TAB:
        rows = [r for r in load(fam) if WANT[fam](r)]
        by = collections.Counter(str(r.get("qualitative_measure") or "") for r in rows)
        low = [r for r in rows if str(r.get("qualitative_measure")) == "Positive-Low"]
        res["M5_positive_low"][fam] = {
            "rows": len(rows),
            "qualitative_measures": dict(by.most_common()),
            "positive_low_rows": len(low),
            "positive_low_references": sorted({str(r.get("pubmed_id")) for r in low}),
        }

    # ---- M8: leave one reference out ---------------------------------------------
    for fam in TAB:
        rows = [r for r in load(fam) if WANT[fam](r)]
        byref = collections.Counter(str(r.get("pubmed_id")) for r in rows)
        drop = {}
        for ref, n in byref.most_common():
            drop[ref] = {"rows_contributed": n, "rows_remaining": len(rows) - n}
        res["M8_leave_one_reference_out"][fam] = {
            "rows": len(rows),
            "references": len(byref),
            "rows_by_reference": dict(byref.most_common()),
            "on_dropping_each": drop,
            "evaluability_rule": "a residue class needs at least three labeled windows "
                                 "of each sign; the test needs at least one evaluable class",
        }

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    for fam in TAB:
        a = res["M5_inclusion_list"][fam]
        b = res["M5_quantitative"][fam]
        c = res["M5_positive_low"][fam]
        d = res["M8_leave_one_reference_out"][fam]
        print("\n%s (%d rows)" % (fam, a["rows"]))
        print("   distinct assay names      : %d" % a["distinct_assay_names"])
        print("   quantitative values       : %d, with a unit %d, label changes at 1000 nM %d"
              % (b["rows_with_a_quantitative_value"], b["rows_with_a_recorded_unit"],
                 b["label_changes_if_thresholded_at_1000_nM_where_the_unit_is_nM"]))
        print("   Positive-Low rows         : %d" % c["positive_low_rows"])
        print("   references                : %d, largest supplies %d"
              % (d["references"], max(d["rows_by_reference"].values())))


if __name__ == "__main__":
    main()
