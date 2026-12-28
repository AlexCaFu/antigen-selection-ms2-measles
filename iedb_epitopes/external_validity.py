# External validity of each scoring method against curated IEDB experimental
# labels for class II (15-mer) windows of measles H and F.
#
# Resolution and accuracy are reported side by side, because they are different
# quantities: resolution is the fraction of windows receiving a distinct score,
# accuracy is tie-aware AUC for discriminating experimentally positive from
# experimentally negative windows. Ties receive half credit, so a score that
# ties every window scores exactly 0.5 by construction.
import json, io, os, glob, random, statistics

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
L = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))

def parse(body, want_len="15", rank_col="rank"):
    lines = [l for l in body.split("\n") if l.strip()]
    hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index(rank_col)
    out = {}
    for l in lines[1:]:
        p = l.split("\t")
        if p[iL] != want_len: continue
        out[int(p[iS])] = float(p[iP])
    return out

def predictor_tables(cachedir):
    per = {}
    for f in glob.glob(os.path.join(ROOT, cachedir, "*.json")):
        d = json.load(io.open(f, encoding="utf8"))
        b = d.get("response_body") or ""
        if not b.split("\n")[0].startswith("allele\t"): continue
        key = d["sequence_sha256"]
        per.setdefault(key, {})[d["allele_requested"]] = parse(b)
    return per

def auc_tie_aware(scores, pos, neg):
    """Probability a positive outranks a negative, ties at half credit.
    Lower score means better binding, so a good score gives positives LOWER values."""
    n = 0.0; d = 0
    for a in pos:
        for b in neg:
            sa, sb = scores[a], scores[b]
            d += 1
            if sa < sb: n += 1.0
            elif sa == sb: n += 0.5
    return n / d if d else float("nan")

def boot_ci(scores, pos, neg, B=2000, seed=42):
    rng = random.Random(seed)
    vals = []
    for _ in range(B):
        p = [rng.choice(pos) for _ in pos]; q = [rng.choice(neg) for _ in neg]
        vals.append(auc_tie_aware(scores, p, q))
    vals.sort()
    return vals[int(0.025 * B)], vals[int(0.975 * B)]

SHA = {"H": None, "F": None}
for k, v in esm.items():
    m, p = k.split("|"); SHA[p] = v["sequence_sha256"]

per_prot = predictor_tables("cache2")
print("cache2 sequence hashes found:", [h[:12] for h in per_prot])

rows = []
for prot in ("H", "F"):
    lab = L[prot]
    pos = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
    neg = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
    print("\n== %s: %d unambiguous positive, %d unambiguous negative labelled windows (base rate %.4f)"
          % (prot, len(pos), len(neg), len(pos) / (len(pos) + len(neg))))
    tabs = per_prot.get(SHA[prot])
    if not tabs:
        print("   no class II cache for this sequence hash"); continue
    starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
    alleles = sorted(tabs)
    M = {st: [tabs[a][st] for a in alleles] for st in starts}
    agg = {
        "min percentile rank":    {st: min(v) for st, v in M.items()},
        "median percentile rank": {st: statistics.median(v) for st, v in M.items()},
        "count of alleles below rank 10": {st: -sum(1 for x in v if x < 10.0) for st, v in M.items()},
    }
    for mname, vv in esm.items():
        m, p = mname.split("|")
        if p != prot: continue
        x = vv["per_residue_full33"]
        # ESM mean log probability: higher means more expected, so negate to put it
        # on the same "lower is better" orientation as a percentile rank.
        agg["ESM-2 " + m.split("_")[1] + " w15 mean"] = {
            st: -sum(x[st-1:st-1+15]) / 15.0 for st in starts if st - 1 + 15 <= len(x)}
    for name, sc in agg.items():
        P = [s for s in pos if s in sc]; N = [s for s in neg if s in sc]
        if len(P) < 5 or len(N) < 5:
            print("   %-34s n_pos=%d n_neg=%d  too few to test" % (name, len(P), len(N))); continue
        distinct = len(set(sc.values())) / len(sc)
        a = auc_tie_aware(sc, P, N)
        lo, hi = boot_ci(sc, P, N)
        print("   %-34s resolution %.4f   AUC %.4f  95%% CI %.4f to %.4f   (n_pos=%d n_neg=%d)"
              % (name, distinct, a, lo, hi, len(P), len(N)))
        rows.append({"protein": prot, "method": name, "resolution": distinct,
                     "auc": a, "ci_low": lo, "ci_high": hi, "n_pos": len(P), "n_neg": len(N)})

with io.open(os.path.join(ROOT, "results", "external_validity_classII.json"), "w", encoding="utf8") as fh:
    json.dump({"generated": "2026-12-26", "metric": "tie-aware AUC, ties at half credit, bootstrap 2000, seed 42",
               "labels": "curated IEDB measles records, unambiguous positive vs unambiguous negative",
               "rows": rows}, fh, indent=1)
print("\nwritten results/external_validity_classII.json")
