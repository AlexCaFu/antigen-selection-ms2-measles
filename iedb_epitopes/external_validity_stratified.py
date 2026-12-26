# External agreement for each scoring configuration against one assay family at a
# time, reported at two units.
#
# The window unit treats every labelled 15-mer as an observation although
# adjacent labelled windows share 14 of 15 residues. The tile unit groups 15
# consecutive window starts, so no two tiles share a residue, and assigns each
# tile the majority label of its labelled windows with ties dropped. Tile phase is
# an analyst choice, so every tile quantity is reported as the median over all 15
# phases with its range rather than for one arbitrary tiling.
#
# Blocks defined as runs of same-labelled windows were rejected: that makes the
# clustering unit a function of the outcome under test (D18).
import json, io, os, glob, statistics, random

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
W = 15; PERM = 10000; SEED = 42
L = json.load(io.open(os.path.join(ROOT, "results", "external_labels_stratified.json"), encoding="utf8"))
esm = json.load(io.open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))

def parse(body, want_len="15", rank_col="rank"):
    lines = [l for l in body.split("\n") if l.strip()]; hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index(rank_col); out = {}
    for l in lines[1:]:
        p = l.split("\t")
        if p[iL] != want_len: continue
        out[int(p[iS])] = float(p[iP])
    return out

per = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if not b.split("\n")[0].startswith("allele\t"): continue
    per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}

def configs(prot):
    tabs = per[SHA[prot]]; alleles = sorted(tabs)
    starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
    M = {st: [tabs[a][st] for a in alleles] for st in starts}
    agg = {"min percentile rank": {st: min(v) for st, v in M.items()},
           "median percentile rank": {st: statistics.median(v) for st, v in M.items()},
           "count of alleles below rank 10": {st: -sum(1 for x in v if x < 10.0) for st, v in M.items()}}
    for mname, vv in esm.items():
        m, p = mname.split("|")
        if p != prot: continue
        x = vv["per_residue_full33"]
        agg["ESM-2 " + m.split("_")[1] + " w15 mean"] = {
            st: -sum(x[st-1:st-1+15]) / 15.0 for st in starts if st - 1 + 15 <= len(x)}
    return agg

def auc(sc, P, N):
    n = 0.0; d = 0
    for a in P:
        for b in N:
            d += 1
            if sc[a] < sc[b]: n += 1.0
            elif sc[a] == sc[b]: n += 0.5
    return n / d if d else float("nan")

def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i]); m = len(ps)
    adj = [0.0] * m; run = 0.0
    for i, k in enumerate(order):
        run = max(run, (m - i) * ps[k]); adj[k] = min(1.0, run)
    return adj

out = {"generated": "2026-12-26", "window_width": W, "permutations": PERM, "seed": SEED,
       "tile_rule": "15 consecutive window starts, majority label, ties dropped",
       "reporting": "tile quantities are the median over all 15 phases with the range",
       "sets": {}}
for setname, S in sorted(L["sets"].items()):
    for prot in ("H", "F"):
        lab = S["labels"][prot]
        pos = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
        neg = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
        if len(pos) < 5 or len(neg) < 5:
            out["sets"]["%s|%s" % (setname, prot)] = {
                "status": "not testable", "n_pos_windows": len(pos), "n_neg_windows": len(neg)}
            continue
        CFG = configs(prot); rows = []; pvals = []
        for name, sc in CFG.items():
            P = [s for s in pos if s in sc]; N = [s for s in neg if s in sc]
            a_w = auc(sc, P, N)
            ph_a = []; ph_p = []
            allst = sorted(set(pos) | set(neg))
            for phase in range(W):
                t0 = min(allst) - phase; tt = {}
                for s in allst: tt.setdefault((s - t0) // W, []).append(s)
                tl = {}
                for t, ss in tt.items():
                    p_ = sum(1 for s in ss if s in pos); n_ = sum(1 for s in ss if s in neg)
                    if p_ > n_: tl[t] = 1
                    elif n_ > p_: tl[t] = 0
                tv = {t: sum(sc[s] for s in tt[t] if s in sc) / max(1, sum(1 for s in tt[t] if s in sc))
                      for t in tl if any(s in sc for s in tt[t])}
                Pt = [t for t in tv if tl[t] == 1]; Nt = [t for t in tv if tl[t] == 0]
                if len(Pt) < 4 or len(Nt) < 4: continue
                a = auc(tv, Pt, Nt); ph_a.append(a)
                rng = random.Random(SEED); lv = [1] * len(Pt) + [0] * len(Nt)
                vals = [tv[t] for t in Pt + Nt]; c = 0
                for _ in range(PERM):
                    rng.shuffle(lv)
                    d2 = {i: vals[i] for i in range(len(vals))}
                    Pp = [i for i in range(len(lv)) if lv[i] == 1]
                    Np = [i for i in range(len(lv)) if lv[i] == 0]
                    if auc(d2, Pp, Np) >= a - 1e-12: c += 1
                ph_p.append((c + 1) / (PERM + 1))
            if not ph_a: continue
            ph_a.sort(); ph_p.sort()
            rows.append({"configuration": name, "auc_window": a_w,
                         "auc_tile_median": statistics.median(ph_a),
                         "auc_tile_min": ph_a[0], "auc_tile_max": ph_a[-1],
                         "p_tile_median": statistics.median(ph_p), "phases": len(ph_a)})
            pvals.append(statistics.median(ph_p))
        for r, h in zip(rows, holm(pvals)): r["p_holm_tile"] = h
        out["sets"]["%s|%s" % (setname, prot)] = {
            "status": "tested", "n_pos_windows": len(pos), "n_neg_windows": len(neg),
            "rows": sorted(rows, key=lambda r: -r["auc_tile_median"])}

path = os.path.join(ROOT, "results", "external_validity_stratified.json")
with io.open(path, "w", encoding="utf8") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
for k, v in sorted(out["sets"].items()):
    if v["status"] != "tested":
        print("%-28s not testable (%d pos, %d neg windows)" % (k, v["n_pos_windows"], v["n_neg_windows"])); continue
    print("\n%s  (%d pos, %d neg windows)" % (k, v["n_pos_windows"], v["n_neg_windows"]))
    for r in v["rows"]:
        print("   %-32s win %.4f  tile %.4f (%.4f-%.4f)  Holm %.4f"
              % (r["configuration"], r["auc_window"], r["auc_tile_median"],
                 r["auc_tile_min"], r["auc_tile_max"], r["p_holm_tile"]))
print("\nwritten results/external_validity_stratified.json")
