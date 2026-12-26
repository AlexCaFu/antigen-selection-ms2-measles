# Python reference implementation of the specification-grid decomposition.
# Written from the specification, not transcribed from R/verify_all.R, so that
# agreement between the two is evidence rather than a shared lineage.
#
# Specification.
#   Window scores come from cached IEDB responses. Rows are filtered to the
#   requested peptide length and keyed on their start column, because the
#   service returns rows in score order and not in start order.
#   Aggregation across alleles, all oriented so that a lower value is better:
#     min      per-window minimum percentile rank
#     median   per-window median percentile rank
#     count    negated number of alleles scoring below the count threshold
#   Selection at k = 20 with ties closed: take the k-th smallest value as the
#   cut and select every window at or below it, so a tie spanning the boundary
#   admits all of its members.
#   Threshold selection uses the min aggregation and takes windows strictly
#   below each percentile threshold.
#   Agreement between two selections is the Jaccard index of their start sets.
#   Resolution is the per-allele fraction of windows with a distinct value,
#   reported as the median across alleles.
import glob, io, json, os, statistics, sys
from itertools import combinations

ROOT = os.path.dirname(os.path.abspath(__file__))

def responses(cachedir):
    for f in sorted(glob.glob(os.path.join(ROOT, cachedir, "*.json"))):
        d = json.load(io.open(f, encoding="utf8"))
        b = d.get("response_body") or ""
        if b.split("\n")[0].startswith("allele\t"):
            yield d, b

def rows(body, want_len, rank_col):
    lines = [l for l in body.split("\n") if l.strip()]
    h = lines[0].split("\t")
    iS, iL = h.index("start"), h.index("length")
    iP, iR = h.index(rank_col), h.index("score")
    pc, raw = {}, {}
    for l in lines[1:]:
        p = l.split("\t")
        if p[iL] != str(want_len):
            continue
        st = int(p[iS])
        pc[st] = float(p[iP]); raw[st] = float(p[iR])
    return pc, raw

def jaccard(a, b):
    A, B = set(a), set(b)
    return len(A & B) / len(A | B) if (A | B) else float("nan")

def seltop(v, k=20):
    cut = sorted(v.values())[k - 1]
    return [s for s, x in v.items() if x <= cut]

def arm(cachedir, want_len, rank_col, cnt_thr, thrs, seq_sha):
    pcs, raws = {}, {}
    for d, b in responses(cachedir):
        if d["sequence_sha256"] != seq_sha:
            continue
        pc, raw = rows(b, want_len, rank_col)
        pcs[d["allele_requested"]] = pc; raws[d["allele_requested"]] = raw
    alleles = sorted(pcs)
    starts = sorted(set.intersection(*[set(pcs[a]) for a in alleles]))
    M = {s: [pcs[a][s] for a in alleles] for s in starts}
    dp = [len(set(pcs[a].values())) / len(pcs[a]) for a in alleles]
    dr = [len(set(raws[a].values())) / len(raws[a]) for a in alleles]
    ag = {"min": {s: min(v) for s, v in M.items()},
          "median": {s: statistics.median(v) for s, v in M.items()},
          "count": {s: -sum(1 for x in v if x < cnt_thr) for s, v in M.items()}}
    sel = {k: seltop(v) for k, v in ag.items()}
    aj = [jaccard(sel[a], sel[b]) for a, b in combinations(sorted(sel), 2)]
    mn = ag["min"]
    ts = {t: [s for s, x in mn.items() if x < t] for t in thrs}
    tj = [jaccard(ts[a], ts[b]) for a, b in combinations(thrs, 2)]
    return {"n_windows": len(starts), "n_alleles": len(alleles),
            "distinct_pct_median": statistics.median(dp),
            "distinct_raw_median": statistics.median(dr),
            "agg_jaccard": aj, "agg_jaccard_median": statistics.median(aj),
            "thr_sizes": {str(t): len(v) for t, v in ts.items()},
            "thr_jaccard": tj, "thr_jaccard_median": statistics.median(tj)}

def esm_axis(prot, width=9):
    esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
    sels, dfr = {}, []
    for key, v in esm.items():
        m, p = key.split("|")
        if p != prot:
            continue
        x = v["per_residue_full33"]
        w = {i + 1: sum(x[i:i + width]) / width for i in range(len(x) - width + 1)}
        dfr.append(len(set(w.values())) / len(w))
        cut = sorted(w.values())[-20]
        sels[m] = [s for s, y in w.items() if y >= cut]
    js = [jaccard(sels[a], sels[b]) for a, b in combinations(sorted(sels), 2)]
    return {"distinct_window_score_fraction_median": statistics.median(dfr),
            "model_size_jaccard": js, "model_size_jaccard_median": statistics.median(js)}


def sampling_axis(cachedir, want_len, rank_col, prot):
    """Input sequence sampling: selections built on each distinct real sequence
    drawn for this protein, compared pairwise. Duplicate draws collapse to one
    sequence, so the count of distinct sequences is reported with the result."""
    samp = json.load(io.open(os.path.join(ROOT, "sampled_sequences.json"), encoding="utf8"))
    shas = []
    for e in samp[prot]["sequences"]:
        if e["sha256"] not in shas:
            shas.append(e["sha256"])
    by_sha = {}
    for d, b in responses(cachedir):
        if d["sequence_sha256"] in shas:
            pc, _ = rows(b, want_len, rank_col)
            by_sha.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = pc
    sels, sizes = {}, {}
    for sha, tabs in by_sha.items():
        alleles = sorted(tabs)
        starts = sorted(set.intersection(*[set(tabs[a]) for a in alleles]))
        mn = {s: min(tabs[a][s] for a in alleles) for s in starts}
        sels[sha] = seltop(mn); sizes[sha] = len(sels[sha])
    js = [jaccard(sels[a], sels[b]) for a, b in combinations(sorted(sels), 2)]
    return {"n_distinct_sequences": len(sels), "n_drawn": samp[prot]["n_drawn"],
            "seed": samp[prot]["seed"], "selected_sizes": sorted(sizes.values()),
            "pairs": len(js), "jaccard_median": statistics.median(js),
            "jaccard_min": min(js), "jaccard_max": max(js)}

# The entry point is guarded. Importing this module defines the functions and
# computes nothing, because region_level.py and sampling_comparison.py import it
# and a deposited result file must have exactly one generator.
if __name__ == "__main__":
    SHA = {"H": "845e304e7f5ad66d60cf1913833c45ad83696684be50a519a00545d122caeba8",
           "F": "f04f29c1ed94740dba2117f9bfb21ea87d5faf1084ac96938c5153900ba50932"}
    out = {"generated": "2026-12-26", "implementation": "python",
           "classI": {}, "classII": {}, "esm": {},
           "samplingI": {}, "samplingII": {}}
    for p in ("H", "F"):
        out["classI"][p] = arm("cache", 9, "percentile_rank", 2.0, [0.5, 1.0, 2.0, 10.0], SHA[p])
        out["classII"][p] = arm("cache2", 15, "rank", 10.0, [1.0, 2.0, 10.0, 20.0], SHA[p])
        out["esm"][p] = esm_axis(p)
        out["samplingI"][p] = sampling_axis("cache", 9, "percentile_rank", p)
        out["samplingII"][p] = sampling_axis("cache2", 15, "rank", p)
    json.dump(out, io.open(os.path.join(ROOT, "results", "decomposition_python.json"), "w", encoding="utf8"), indent=1)
    for a in ("classI", "classII"):
        for p in ("H", "F"):
            r = out[a][p]
            print("%-8s %s  n_win=%3d n_all=%2d  distinct_pct=%.10f  distinct_raw=%.10f  aggJ=%.4f  thrJ=%.4f"
                  % (a, p, r["n_windows"], r["n_alleles"], r["distinct_pct_median"],
                     r["distinct_raw_median"], r["agg_jaccard_median"], r["thr_jaccard_median"]))
    for a in ("samplingI", "samplingII"):
        for p in ("H", "F"):
            r = out[a][p]
            print("%-9s %s  distinct_seq=%d of %d drawn  pairs=%2d  medianJ=%.10f  min=%.4f max=%.4f"
                  % (a, p, r["n_distinct_sequences"], r["n_drawn"], r["pairs"],
                     r["jaccard_median"], r["jaccard_min"], r["jaccard_max"]))
    for p in ("H", "F"):
        r = out["esm"][p]
        print("esm      %s  distinct=%.4f  model-size medianJ=%.4f" % (p, r["distinct_window_score_fraction_median"], r["model_size_jaccard_median"]))
