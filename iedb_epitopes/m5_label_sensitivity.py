"""What the two label sensitivities do to the result, not only to the rows (M5).

Counting the rows a sensitivity touches is not the same as showing what it does to the
labels and to the statistic. This rebuilds the MHC class II binding labels under each
alternative rule and recomputes the class medians with the deposited machinery.

Rule one: quantitative values thresholded at 1,000 nM where a unit is recorded, in place
of the curated qualitative call.
Rule two: outcomes recorded as Positive-Low read as negative rather than positive.
"""
import contextlib
import importlib.util
import io
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "m5_label_sensitivity.json")
W = 15
SEED = 42


def load(name, path, **env):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    saved = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                spec.loader.exec_module(m)
            except SystemExit:
                pass
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return m


ccc = load("ccc", os.path.join(HERE, "central_claim_controls.py"), PERM=1, CCC_IMPORT_ONLY=1)
bls = load("bls", os.path.join(HERE, "build_labels_stratified.py"))
CFG, strat_test_many = ccc.CFG, ccc.strat_test_many


def human_host(r):
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")


def rows():
    with io.open(os.path.join(HERE, "assays_mhc.json"), encoding="utf8") as fh:
        tab = json.load(fh)
    return [r for r in tab if human_host(r) and r.get("mhc_class") == "II"
            and "presentation" not in str(r.get("assay_names", ""))]


def nm(r):
    raw = str(r.get("quantitative_measure") or "").replace("&nbsp;", " ").strip()
    if not raw or raw.lower() == "none" or "nm" not in raw.lower():
        return None
    m = re.search(r"([0-9]*\.?[0-9]+)", raw)
    return float(m.group(1)) if m else None


def labels(rs, protein="F"):
    o, _ = bls.strat(rs, lambda r: True)
    d = o.get(protein, {})
    P = sorted(int(s) for s, v in d.items() if v["unambiguous"] == "pos")
    N = sorted(int(s) for s, v in d.items() if v["unambiguous"] == "neg")
    return P, N


def medians(P, N):
    r, ev = strat_test_many(CFG, P, N, perm=20000, seed=SEED)
    return {k: round(v["t"], 4) for k, v in r.items()}, ev


def main():
    base = rows()
    P0, N0 = labels(base)
    m0, ev0 = medians(P0, N0)
    res = {"note": "the MHC class II binding family on fusion protein under two alternative "
                   "label rules, rebuilt and re-tested with the deposited machinery",
           "baseline": {"rows": len(base), "pos": len(P0), "neg": len(N0),
                        "evaluable_classes": ev0, "class_median": m0}}

    # rule one: threshold the quantitative values at 1,000 nM
    changed = 0
    alt = []
    for r in base:
        v = nm(r)
        c = dict(r)
        if v is not None:
            want = "Positive" if v <= 1000.0 else "Negative"
            if str(r.get("qualitative_measure")) != want:
                changed += 1
            c["qualitative_measure"] = want
        alt.append(c)
    P1, N1 = labels(alt)
    m1, ev1 = medians(P1, N1)
    res["quantitative_threshold_1000nM"] = {
        "rows_with_a_unit": sum(1 for r in base if nm(r) is not None),
        "rows_whose_call_changes": changed,
        "pos": len(P1), "neg": len(N1), "evaluable_classes": ev1, "class_median": m1,
        "largest_shift": round(max(abs(m1[k] - m0[k]) for k in m1 if k in m0), 4) if m1 else None,
        "windows_changed": sorted(set(P0) ^ set(P1) | set(N0) ^ set(N1)),
    }

    # rule two: Positive-Low read as negative
    low = 0
    alt2 = []
    for r in base:
        c = dict(r)
        if str(r.get("qualitative_measure")) == "Positive-Low":
            c["qualitative_measure"] = "Negative"
            low += 1
        alt2.append(c)
    P2, N2 = labels(alt2)
    m2, ev2 = medians(P2, N2)
    res["positive_low_as_negative"] = {
        "rows_affected": low, "pos": len(P2), "neg": len(N2),
        "evaluable_classes": ev2, "class_median": m2,
        "largest_shift": round(max(abs(m2[k] - m0[k]) for k in m2 if k in m0), 4) if m2 else None,
    }

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    b = res["baseline"]
    print("baseline: %d rows, %d pos / %d neg, classes %s" % (b["rows"], b["pos"], b["neg"], b["evaluable_classes"]))
    q = res["quantitative_threshold_1000nM"]
    print("1,000 nM threshold: %d rows with a unit, %d calls change -> %d pos / %d neg, "
          "classes %s, largest shift %s, windows changed %s"
          % (q["rows_with_a_unit"], q["rows_whose_call_changes"], q["pos"], q["neg"],
             q["evaluable_classes"], q["largest_shift"], q["windows_changed"]))
    p = res["positive_low_as_negative"]
    print("Positive-Low as negative: %d rows -> %d pos / %d neg, classes %s, largest shift %s"
          % (p["rows_affected"], p["pos"], p["neg"], p["evaluable_classes"], p["largest_shift"]))


if __name__ == "__main__":
    main()
