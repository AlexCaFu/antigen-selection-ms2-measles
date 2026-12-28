"""Per-locus medians of the single-molecule control, deposited as derived values.

Section 3.5 compares DR, DQ and DP molecules at both units. Those medians were
computed from the single-molecule control rows but were never deposited, so the
six numbers in that sentence could not be traced to a file. This script derives
them from results/central_claim_controls.json and deposits them. It runs no
model and no permutation; it is arithmetic over an existing deposited result.

Run: python3 locus_summary.py
"""
import json, os, statistics

ROOT = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(ROOT, "results", "central_claim_controls.json")
rows = json.load(open(src))["single_allele_control"]["rows"]

def locus(a):
    a = a.replace("HLA-", "")
    for k in ("DRB", "DR", "DQA", "DQB", "DQ", "DPA", "DPB", "DP"):
        if a.startswith(k):
            return k[:2]
    return "other"

g = {}
for r in rows:
    g.setdefault(locus(r["allele"]), []).append(r)

out = {"note": "median tie-aware area by HLA class II locus, over the single-molecule "
               "control panel, at both units; derived from central_claim_controls.json",
       "source": "results/central_claim_controls.json",
       "panel_size": len(rows), "by_locus": {}}
for k in sorted(g):
    v = g[k]
    out["by_locus"][k] = {
        "n_molecules": len(v),
        "median_area_window": round(statistics.median(x["area_window"] for x in v), 4),
        "median_area_residue_class": round(statistics.median(x["class_median"] for x in v), 4)}

path = os.path.join(ROOT, "results", "locus_summary.json")
open(path, "w").write(json.dumps(out, indent=1, sort_keys=True))
for k, v in sorted(out["by_locus"].items()):
    print("  %-6s n=%-3d window %.4f   residue class %.4f"
          % (k, v["n_molecules"], v["median_area_window"], v["median_area_residue_class"]))
print("written: results/locus_summary.json")
