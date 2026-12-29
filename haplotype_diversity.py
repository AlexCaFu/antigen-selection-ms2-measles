"""How much sequence variation the data axis actually spans.

Gate 2 of the claim and design audit asks whether an association is partly true
by construction. For the headline comparison the specific worry is that the
input axis perturbs the selection little because measles hemagglutinin and
fusion protein are conserved, in which case the comparison would be a statement
about the material rather than about the axes.

This measures the variation the axis carries: pairwise identity among the ten
drawn distinct haplotypes, and the fraction of fifteen-mer windows that differ
between pairs, which is the unit the selection is made on.

Reads haplotype_sequences.json, the haplotype draw. Note that
sampled_sequences.json is the record draw and is NOT the input to this axis: it
contains repeated protein sequences by construction, which is the point of
section 3.3.
"""
import json, io, os, itertools, statistics

HERE = os.path.dirname(os.path.abspath(__file__))
W = 15

def load():
    d = json.load(io.open(os.path.join(HERE, "haplotype_sequences.json"), encoding="utf8"))
    assert d["draw_unit"].startswith("distinct haplotype"), d["draw_unit"]
    return d

def measure(seqs):
    pairs = [(a, b) for a, b in itertools.combinations(seqs, 2) if len(a) == len(b)]
    assert len(pairs) == len(seqs) * (len(seqs) - 1) // 2, "unequal lengths among drawn haplotypes"
    ident, wdiff = [], []
    for a, b in pairs:
        ident.append(100.0 * sum(1 for p, q in zip(a, b) if p == q) / len(a))
        n = len(a) - W + 1
        wdiff.append(100.0 * sum(1 for i in range(n) if a[i:i+W] != b[i:i+W]) / n)
    return {
        "pairs": len(pairs),
        "n_windows": len(seqs[0]) - W + 1,
        "identity_min": round(min(ident), 4),
        "identity_median": round(statistics.median(ident), 4),
        "identity_max": round(max(ident), 4),
        "window_diff_min": round(min(wdiff), 4),
        "window_diff_mean": round(statistics.fmean(wdiff), 4),
        "window_diff_max": round(max(wdiff), 4),
    }

def main():
    d = load()
    out = {"generated": "2026-12-29", "window_width": W,
           "draw_unit": d["draw_unit"], "seed": d["seed"], "n_drawn": d["n_drawn"],
           "note": "percent identity and percent of fifteen-mer windows differing, "
                   "over all pairs of the drawn distinct haplotypes",
           "proteins": {}}
    for prot, b in d["proteins"].items():
        S = b["sequences"] if isinstance(b, dict) and "sequences" in b else b
        key = [k for k in S[0] if isinstance(S[0][k], str) and len(S[0][k]) > 100][0]
        seqs = [e[key] for e in S]
        assert len(set(seqs)) == len(seqs), "the distinct haplotype draw contains a repeat"
        out["proteins"][prot] = measure(seqs)
    p = os.path.join(HERE, "results", "haplotype_diversity.json")
    json.dump(out, io.open(p, "w", encoding="utf8"), indent=1, sort_keys=True)
    for prot, m in out["proteins"].items():
        print("  %s: identity %.2f to %.2f percent (median %.2f); fifteen-mer windows differing "
              "%.1f to %.1f percent, mean %.1f, over %d pairs"
              % (prot, m["identity_min"], m["identity_max"], m["identity_median"],
                 m["window_diff_min"], m["window_diff_max"], m["window_diff_mean"], m["pairs"]))
    print("  written: results/haplotype_diversity.json")

if __name__ == "__main__":
    main()
