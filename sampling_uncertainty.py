# Uncertainty on the input sampling axis.
#
# The axis median is taken over all pairs of drawn sequences, and those pairs are
# not independent: ten sequences give forty-five pairs, each sequence appearing
# in nine of them. Resampling pairs would treat one sequence's behaviour as nine
# observations. The resampling unit is therefore the sequence: sequences are
# drawn with replacement and the pairwise median recomputed among the draw.
#
# The analyst axes carry no comparable interval. Three aggregation rules and four
# thresholds are chosen levels compared exhaustively, not a sample from a
# population of rules, so there is no sampling distribution to resample. A point
# value for an analyst axis is compared against an interval for the data axis,
# and the manuscript must say so.
import io, json, os, random, statistics
from itertools import combinations
import decomposition as D

ROOT = os.path.dirname(os.path.abspath(__file__))
B = 2000; SEED = 42

def residues(starts, width):
    out = set()
    for s in starts: out.update(range(s, s + width))
    return out

def jac(a, b):
    A, B_ = set(a), set(b)
    return len(A & B_) / len(A | B_) if (A | B_) else float("nan")

def selections(cachedir, want_len, rank_col, shas):
    by = {}
    for d, b in D.responses(cachedir):
        if d["sequence_sha256"] in shas:
            pc, _ = D.rows(b, want_len, rank_col)
            by.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = pc
    sels = {}
    for sha, tabs in by.items():
        if len(tabs) != 27: continue
        al = sorted(tabs)
        st = sorted(set.intersection(*[set(tabs[a]) for a in al]))
        sels[sha] = D.seltop({s: min(tabs[a][s] for a in al) for s in st})
    return sels

def boot(sels, width, residue, B=B, seed=SEED):
    keys = sorted(sels)
    rng = random.Random(seed)
    vals = []
    for _ in range(B):
        draw = [rng.choice(keys) for _ in keys]
        js = []
        for i, j in combinations(range(len(draw)), 2):
            a, b = sels[draw[i]], sels[draw[j]]
            if residue:
                js.append(jac(residues(a, width), residues(b, width)))
            else:
                js.append(jac(a, b))
        if js: vals.append(statistics.median(js))
    vals.sort()
    return vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))]

def point(sels, width, residue):
    ks = sorted(sels)
    js = []
    for a, b in combinations(ks, 2):
        x, y = sels[a], sels[b]
        js.append(jac(residues(x, width), residues(y, width)) if residue else jac(x, y))
    return statistics.median(js)

hap = json.load(io.open(os.path.join(ROOT, "haplotype_sequences.json"), encoding="utf8"))
out = {"generated": "2026-12-26", "resamples": B, "seed": SEED,
       "resampling_unit": "sequence, not pair", "arms": {}}
for arm, cachedir, want_len, rank_col, width in (("classI","cache",9,"percentile_rank",9),
                                                 ("classII","cache2",15,"rank",15)):
    out["arms"][arm] = {}
    for prot in ("H","F"):
        shas = [e["sha256"] for e in hap["proteins"][prot]["sequences"]]
        sels = selections(cachedir, want_len, rank_col, shas)
        if len(sels) < len(shas):
            print("%-8s %s: only %d of %d haplotypes complete, skipped" % (arm, prot, len(sels), len(shas)))
            out["arms"][arm][prot] = {"status": "incomplete", "n_complete": len(sels)}
            continue
        rec = {}
        for label, residue in (("window", False), ("residue", True)):
            p = point(sels, width, residue)
            lo, hi = boot(sels, width, residue)
            rec[label] = {"median": p, "ci_low": lo, "ci_high": hi}
            print("%-8s %s %-8s median %.4f  95%% CI %.4f to %.4f   (n=%d sequences, %d pairs)"
                  % (arm, prot, label, p, lo, hi, len(sels), len(sels)*(len(sels)-1)//2))
        rec["status"] = "complete"; rec["n_sequences"] = len(sels)
        out["arms"][arm][prot] = rec
json.dump(out, io.open(os.path.join(ROOT, "results", "sampling_uncertainty.json"), "w", encoding="utf8"), indent=1)
print("\nwritten results/sampling_uncertainty.json")
