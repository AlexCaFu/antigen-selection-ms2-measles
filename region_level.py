# Residue-level counterpart to every axis of the decomposition.
#
# Selected windows overlap at stride one, so two selections can share few window
# start positions while covering nearly the same residues. The window-level
# Jaccard index then measures the unit of comparison as much as it measures
# disagreement. This script recomputes every axis on the residue sets the
# selected windows cover, alongside the window-level value, so the two can be
# read together.
#
# Raised by the pre-submission review of the companion manuscript, which found
# that roughly half of its window-level disjointness was attributable to the
# unit of comparison.
import io, json, os, statistics
from itertools import combinations
import decomposition as D

ROOT = os.path.dirname(os.path.abspath(__file__))

def residues(starts, width):
    out = set()
    for s in starts:
        out.update(range(s, s + width))
    return out

def jac(a, b):
    A, B = set(a), set(b)
    return len(A & B) / len(A | B) if (A | B) else float("nan")

def both(sel_a, sel_b, width):
    return jac(sel_a, sel_b), jac(residues(sel_a, width), residues(sel_b, width))

def arm_region(cachedir, want_len, rank_col, cnt_thr, thrs, seq_sha, width):
    pcs = {}
    for d, b in D.responses(cachedir):
        if d["sequence_sha256"] != seq_sha:
            continue
        pc, _ = D.rows(b, want_len, rank_col)
        pcs[d["allele_requested"]] = pc
    alleles = sorted(pcs)
    starts = sorted(set.intersection(*[set(pcs[a]) for a in alleles]))
    M = {s: [pcs[a][s] for a in alleles] for s in starts}
    ag = {"min": {s: min(v) for s, v in M.items()},
          "median": {s: statistics.median(v) for s, v in M.items()},
          "count": {s: -sum(1 for x in v if x < cnt_thr) for s, v in M.items()}}
    sel = {k: D.seltop(v) for k, v in ag.items()}
    aw, ar = [], []
    for a, b in combinations(sorted(sel), 2):
        w, r = both(sel[a], sel[b], width); aw.append(w); ar.append(r)
    mn = ag["min"]
    ts = {t: [s for s, x in mn.items() if x < t] for t in thrs}
    tw, tr = [], []
    for a, b in combinations(thrs, 2):
        w, r = both(ts[a], ts[b], width); tw.append(w); tr.append(r)
    cov = {k: len(residues(v, width)) for k, v in sel.items()}
    return {"agg_window_median": statistics.median(aw), "agg_residue_median": statistics.median(ar),
            "thr_window_median": statistics.median(tw), "thr_residue_median": statistics.median(tr),
            "selected_window_counts": {k: len(v) for k, v in sel.items()},
            "residues_covered_by_top20": cov,
            # per-cut sizes and coverage, so the percentile-cut arithmetic in the text
            # rests on deposited counts rather than on the medians alone. See D56.
            "threshold_selected_sizes": {str(t): len(v) for t, v in sorted(ts.items())},
            "threshold_residues_covered": {str(t): len(residues(v, width)) for t, v in sorted(ts.items())}}

def sampling_region(cachedir, want_len, rank_col, prot, width):
    samp = json.load(io.open(os.path.join(ROOT, "sampled_sequences.json"), encoding="utf8"))
    shas = []
    for e in samp[prot]["sequences"]:
        if e["sha256"] not in shas:
            shas.append(e["sha256"])
    by = {}
    for d, b in D.responses(cachedir):
        if d["sequence_sha256"] in shas:
            pc, _ = D.rows(b, want_len, rank_col)
            by.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = pc
    sels = {}
    for sha, tabs in by.items():
        al = sorted(tabs)
        st = sorted(set.intersection(*[set(tabs[a]) for a in al]))
        sels[sha] = D.seltop({s: min(tabs[a][s] for a in al) for s in st})
    ws, rs = [], []
    for a, b in combinations(sorted(sels), 2):
        w, r = both(sels[a], sels[b], width); ws.append(w); rs.append(r)
    return {"n_distinct_sequences": len(sels),
            "window_median": statistics.median(ws), "residue_median": statistics.median(rs),
            "window_min": min(ws), "residue_min": min(rs)}

def esm_region(prot, width):
    esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
    sels = {}
    for key, v in esm.items():
        m, p = key.split("|")
        if p != prot: continue
        x = v["per_residue_full33"]
        w = {i + 1: sum(x[i:i + width]) / width for i in range(len(x) - width + 1)}
        cut = sorted(w.values())[-20]
        sels[m] = [s for s, y in w.items() if y >= cut]
    ws, rs = [], []
    for a, b in combinations(sorted(sels), 2):
        wv, rv = both(sels[a], sels[b], width); ws.append(wv); rs.append(rv)
    return {"window_median": statistics.median(ws), "residue_median": statistics.median(rs)}

SHA = {"H": "845e304e7f5ad66d60cf1913833c45ad83696684be50a519a00545d122caeba8",
       "F": "f04f29c1ed94740dba2117f9bfb21ea87d5faf1084ac96938c5153900ba50932"}
out = {"generated": "2026-12-26", "note": "window-level against residue-level for every axis"}
for prot in ("H", "F"):
    sha = D.SHA[prot] if hasattr(D, "SHA") else SHA[prot]
    out.setdefault("classI", {})[prot] = arm_region("cache", 9, "percentile_rank", 2.0, [0.5,1.0,2.0,10.0], sha, 9)
    out.setdefault("classII", {})[prot] = arm_region("cache2", 15, "rank", 10.0, [1.0,2.0,10.0,20.0], sha, 15)
    out.setdefault("samplingI", {})[prot] = sampling_region("cache", 9, "percentile_rank", prot, 9)
    out.setdefault("samplingII", {})[prot] = sampling_region("cache2", 15, "rank", prot, 15)
    out.setdefault("esm", {})[prot] = esm_region(prot, 9)
json.dump(out, io.open(os.path.join(ROOT, "results", "region_level.json"), "w", encoding="utf8"), indent=1)

print("%-34s %-10s %-10s" % ("axis", "window", "residue"))
rows = [("aggregation rule, class I", "classI", "agg"), ("threshold, class I", "classI", "thr"),
        ("aggregation rule, class II", "classII", "agg"), ("threshold, class II", "classII", "thr")]
for label, key, kind in rows:
    for prot in ("H", "F"):
        r = out[key][prot]
        print("%-34s %-10.4f %-10.4f   %s" % (label, r[kind+"_window_median"], r[kind+"_residue_median"], prot))
for label, key in (("input sampling, class I", "samplingI"), ("input sampling, class II", "samplingII"), ("ESM-2 model size", "esm")):
    for prot in ("H", "F"):
        r = out[key][prot]
        print("%-34s %-10.4f %-10.4f   %s" % (label, r["window_median"], r["residue_median"], prot))
print()
for prot in ("H","F"):
    print("%s residues covered by a top-20 class II selection: %s of %d" % (
        prot, out["classII"][prot]["residues_covered_by_top20"], 617 if prot=="H" else 550))
