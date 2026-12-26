# Model size axis with an interval obtained by resampling input sequences.
#
# Four checkpoints are a chosen set, so they are compared exhaustively and the
# six pairwise agreements are reported individually rather than only as a median.
# The interval comes from the ten drawn haplotypes per protein: the axis is
# computed separately on each sequence and sequences are resampled.
#
# The consensus is recomputed through this same code and checked against the
# deposited value, so that any difference between the haplotype result and the
# deposited one is attributable to the sequences and not to the analysis.
import io, json, os, random, statistics
from itertools import combinations

WIDTH = 9; K = 20; B = 2000; SEED = 42
ORDER = ["esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D", "esm2_t33_650M_UR50D"]
SIZE = {"esm2_t6_8M_UR50D": 7512474, "esm2_t12_35M_UR50D": 33501394,
        "esm2_t30_150M_UR50D": 148140154, "esm2_t33_650M_UR50D": 651043254}
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

def windows(x, width=WIDTH):
    return {i + 1: sum(x[i:i + width]) / width for i in range(len(x) - width + 1)}

def seltop_high(w, k=K):
    cut = sorted(w.values())[-k]
    return [s for s, y in w.items() if y >= cut]

def residues(starts, width=WIDTH):
    out = set()
    for s in starts: out.update(range(s, s + width))
    return out

def jac(a, b):
    A, Bb = set(a), set(b)
    return len(A & Bb) / len(A | Bb) if (A | Bb) else float("nan")

def axis_for(vectors, residue=False):
    """vectors: repo -> per-residue list. Returns the six pairwise agreements."""
    sels = {r: seltop_high(windows(v)) for r, v in vectors.items()}
    vals = {}
    for a, b in combinations(ORDER, 2):
        if residue:
            vals[(a, b)] = jac(residues(sels[a]), residues(sels[b]))
        else:
            vals[(a, b)] = jac(sels[a], sels[b])
    return vals

# consistency check against the deposited consensus run
cons_scores = json.load(io.open(os.path.join(HERE, "esm_scores.json"), encoding="utf8"))
check = {}
for prot in ("H", "F"):
    vec = {r: cons_scores["%s|%s" % (r, prot)]["per_residue_full33"] for r in ORDER}
    v = axis_for(vec)
    check[prot] = {"median": statistics.median(v.values()), "pairs": sorted(round(x, 4) for x in v.values())}
    print("consensus through this code, %s: median %.4f  pairs %s" % (prot, check[prot]["median"], check[prot]["pairs"]))
print("deposited consensus values for comparison: H 0.4815, F 0.1943\n")

hap = json.load(io.open(os.path.join(ROOT, "haplotype_sequences.json"), encoding="utf8"))
S = json.load(io.open(os.path.join(HERE, "esm_haplotype_scores.json"), encoding="utf8"))["scores"]
out = {"generated": "2026-12-26", "width": WIDTH, "k": K, "resamples": B, "seed": SEED,
       "interval_unit": "input sequence, not checkpoint",
       "consensus_check": check, "proteins": {}}
for prot in ("H", "F"):
    shas = [e["sha256"] for e in hap["proteins"][prot]["sequences"]]
    per_seq_w, per_seq_r, pair_acc = [], [], {("%s|%s" % (a, b)): [] for a, b in combinations(ORDER, 2)}
    for sha in shas:
        vec = {r: S["%s|%s|%s" % (r, prot, sha)]["per_residue"] for r in ORDER}
        vw = axis_for(vec); vr = axis_for(vec, residue=True)
        per_seq_w.append(statistics.median(vw.values()))
        per_seq_r.append(statistics.median(vr.values()))
        for (a, b), x in vw.items(): pair_acc["%s|%s" % (a, b)].append(x)
    def boot(vals):
        rng = random.Random(SEED); m = []
        for _ in range(B):
            d = [rng.choice(vals) for _ in vals]
            m.append(statistics.median(d))
        m.sort(); return m[int(0.025 * B)], m[int(0.975 * B)]
    lw, hw = boot(per_seq_w); lr, hr = boot(per_seq_r)
    out["proteins"][prot] = {
        "n_sequences": len(shas),
        "per_sequence_window": [round(x, 4) for x in per_seq_w],
        "per_sequence_residue": [round(x, 4) for x in per_seq_r],
        "window_median": statistics.median(per_seq_w), "window_ci": [lw, hw],
        "residue_median": statistics.median(per_seq_r), "residue_ci": [lr, hr],
        "pairwise_window_median_over_sequences": {k: statistics.median(v) for k, v in pair_acc.items()}}
    r = out["proteins"][prot]
    print("== %s, %d sequences" % (prot, len(shas)))
    print("   window  median %.4f  95%% CI %.4f to %.4f   per sequence %s"
          % (r["window_median"], lw, hw, r["per_sequence_window"]))
    print("   residue median %.4f  95%% CI %.4f to %.4f" % (r["residue_median"], lr, hr))
    print("   pairwise agreement, median over the ten sequences, by checkpoint pair:")
    for k, v in sorted(r["pairwise_window_median_over_sequences"].items(), key=lambda t: t[1]):
        a, b = k.split("|")
        print("      %-22s vs %-22s ratio %5.1fx   %.4f" % (a.split("_")[1], b.split("_")[1], SIZE[b]/SIZE[a], v))
json.dump(out, io.open(os.path.join(ROOT, "results", "model_size_axis.json"), "w", encoding="utf8"), indent=1)
print("\nwritten model_size_axis.json")
