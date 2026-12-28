"""D71. Source provenance of the pooled label set, which gate 3 never computed.

Section 2.8 states that the source reference of every assay row contributing a
label was recorded "so that dependence through shared provenance can be read
from the deposit rather than assumed absent". gate_3_reference_provenance in
claim_design_audit.py records that provenance for the three assay families and
not for the pooled construction, which is the detecting arm of the paper's
central contrast. Without it the contrast cannot be separated from a
single-study effect.

Governing artefacts, named before use:
  iedb_epitopes/classII_external_labels.json  window -> structure_ids, written
      by label_construction_decomposition.py, structure_level()
  iedb_epitopes/measles_epitopes_raw.json     structure_id -> pubmed_ids

The unit here is the labeled window, not the assay row, because the pooled set
is built at the structure level and has no per-assay rows to count. Window
counts and row counts are therefore not comparable with gate 3 directly, and
both are reported so the difference is visible.
"""
import collections
import io
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

POOL = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"),
                         encoding="utf8"))
RAW = json.load(io.open(os.path.join(HERE, "measles_epitopes_raw.json"),
                        encoding="utf8"))
RAW = RAW if isinstance(RAW, list) else (RAW.get("data") or RAW.get("rows") or [])
REF = {r.get("structure_id"): (r.get("pubmed_ids") or []) for r in RAW}


def composition(prot):
    windows = POOL[prot]
    out = {}
    for label in ("pos", "neg"):
        sel = {w: v for w, v in windows.items() if v.get("unambiguous") == label}
        per_ref = collections.Counter()
        structs = set()
        for w, v in sel.items():
            refs = set()
            for sid in v.get("structure_ids") or []:
                structs.add(sid)
                refs.update(REF.get(sid) or [])
            for r in refs:
                per_ref[r] += 1
        n = len(sel)
        top = per_ref.most_common(1)[0] if per_ref else (None, 0)
        out[label] = {
            "windows": n,
            "structures": len(structs),
            "distinct_references": len(per_ref),
            "largest_reference": {"id": top[0], "windows": top[1],
                                  "share": round(top[1] / n, 4) if n else None},
            "windows_per_reference": dict(per_ref.most_common()),
        }
    both = collections.Counter()
    allsel = {w: v for w, v in windows.items()
              if v.get("unambiguous") in ("pos", "neg")}
    for w, v in allsel.items():
        refs = set()
        for sid in v.get("structure_ids") or []:
            refs.update(REF.get(sid) or [])
        for r in refs:
            both[r] += 1
    n = len(allsel)
    top = both.most_common(1)[0] if both else (None, 0)
    out["labeled_total"] = {
        "windows": n,
        "distinct_references": len(both),
        "largest_reference": {"id": top[0], "windows": top[1],
                              "share": round(top[1] / n, 4) if n else None},
        "windows_per_reference": dict(both.most_common()),
        "share_touching_8671631": round(both.get("8671631", 0) / n, 4) if n else None,
        "windows_touching_8671631": both.get("8671631", 0),
    }
    return out


def assay_composition(prot):
    """What assays carry the pooled labels, and how many record an MHC class.

    Section 2.8 reports that requiring a recorded MHC class reduces the
    unambiguous labels from 112 to 24. That requirement is described as a label
    construction step. This reports what it actually removes.
    """
    windows = POOL[prot]
    S = {r.get("structure_id"): r for r in RAW}
    an = collections.Counter()
    cls = collections.Counter()
    n = 0
    for w, v in windows.items():
        if v.get("unambiguous") not in ("pos", "neg"):
            continue
        n += 1
        names = set()
        has = False
        for sid in v.get("structure_ids") or []:
            r = S.get(sid) or {}
            names.update(r.get("assay_names") or [])
            if r.get("mhc_classes"):
                has = True
        for a in names:
            an[a] += 1
        cls["class_recorded" if has else "no_class_recorded"] += 1
    return {"labeled_windows": n,
            "windows_per_assay_name": dict(an.most_common()),
            "mhc_class_recorded": dict(cls)}


if __name__ == "__main__":
    out = {"unit": "labeled window",
           "note": ("a window may trace to several structures and a structure to "
                    "several references, so reference counts sum above the window "
                    "count and a share is the fraction of windows that any part of "
                    "that reference contributed to"),
           "proteins": {p: composition(p) for p in sorted(POOL)},
           "assay_composition": {p: assay_composition(p) for p in sorted(POOL)}}
    dst = os.path.join(ROOT, "results", "pooled_provenance.json")
    io.open(dst, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
    f = out["proteins"]["F"]["labeled_total"]
    print("fusion protein, pooled labeled windows: %d" % f["windows"])
    print("  distinct source references : %d" % f["distinct_references"])
    print("  largest reference          : %s on %d windows (share %.4f)"
          % (f["largest_reference"]["id"], f["largest_reference"]["windows"],
             f["largest_reference"]["share"]))
    print("  windows touching 8671631   : %d (share %.4f)"
          % (f["windows_touching_8671631"], f["share_touching_8671631"]))
    print("  top references             :")
    for k, v in list(f["windows_per_reference"].items())[:8]:
        print("     %-10s %4d windows" % (k, v))
    print("wrote %s" % dst)
