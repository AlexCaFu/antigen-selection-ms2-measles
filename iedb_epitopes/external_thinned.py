# The external arm at a residue-disjoint unit, replacing the geometric tile.
#
# The tile unit grouped fifteen consecutive window starts and was described as
# leaving no two observations sharing a residue. That was false: fifteen
# consecutive starts of fifteen-mers span twenty-nine residues, so adjacent
# tiles share fourteen (D32).
#
# The labelled sets are not a stride-one scan. Consecutive labelled windows of
# the class II families lie five apart in ninety of a hundred consecutive pairs,
# with no gap of one anywhere, because the labels come from one laboratory's
# offset-five peptide walk. Their starts therefore fall into residue classes
# modulo fifteen, and each class is a set of labelled windows at least fifteen
# apart, hence residue-disjoint by construction. The classes partition the
# labelled set, so no window is counted twice and none is discarded.
#
# This removes the majority-label rule and the dropping of tied tiles, and
# reduces the phase choice from fifteen arbitrary offsets to the classes the
# panel geometry itself defines. A class with fewer than three labelled windows
# of either sign is not evaluable and is reported as such rather than pooled.
#
# The permutation is two-sided. The score orientation is a stated convention, so
# a one-sided upper-tail test cannot distinguish a score that is uninformative
# from one that is informative with the opposite sign (D33).
import json, io, os, glob, statistics, collections, random, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
R = lambda *p: os.path.join(ROOT, *p)
import os as _os
W = 15
# 10,000 draws left the fourth decimal of every reported p value as Monte Carlo
# noise: across generators and seeds the matched configuration ran from 0.0086 to
# 0.0113 across six seeds. A value that moves with the seed is not a result, so the
# count was raised until the Monte Carlo half-width was small against the fourth
# decimal. results/mc_error_check.json deposits the low-draw range. See D41 and D56.
PERM = int(_os.environ.get("PERM", "1000000")); SEED = int(_os.environ.get("SEED", "42"))
# The arm ran on fusion protein alone while the assay host was unconstrained, because
# hemagglutinin's antibody labels were almost all excluded as mixed: human and non-human
# rows disagreed on the same window. With the host restricted to human (D47) that family
# carries 48 positive and 31 negative hemagglutinin windows across three evaluable
# classes, so the protein is testable and is reported. PROT selects which consensus is
# scored; the cached class II table for each is already in the deposit.
PROT = _os.environ.get("PROT", "F")
# The retired median-of-per-class rule (D38) is still computed so the register can be
# checked against it, but it is not reported, so it keeps the old count rather than
# paying for a precision nothing reads.
PERM_PERCLASS = 10000
L = json.load(io.open(R("results", "external_labels_stratified.json"), encoding="utf8"))["sets"]
DEP = json.load(io.open(R("results", "external_validity_stratified.json"), encoding="utf8"))["sets"]
esm = json.load(io.open(R("esm_arm", "esm_scores.json"), encoding="utf8"))
cons = json.load(io.open(R("measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}

def parse(b):
    Ls = [l for l in b.split("\n") if l.strip()]; h = Ls[0].split("\t")
    iS, iL, iP = h.index("start"), h.index("length"), h.index("rank"); o = {}
    for l in Ls[1:]:
        p = l.split("\t")
        if p[iL] == str(W): o[int(p[iS])] = float(p[iP])
    return o

per = {}
for f in glob.glob(R("cache2", "*.json")):
    d = json.load(io.open(f, encoding="utf8")); b = d.get("response_body") or ""
    if not b.split("\n")[0].startswith("allele\t"): continue
    t = parse(b)
    if t: per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = t

# Select the consensus table by its sequence digest, as the deposit's other
# scripts do. Two weaker rules both fail here and were both tried. Taking the
# table with the largest maximum start returns hemagglutinin, 603 windows
# against fusion protein's 536, and scores one protein against the other's
# labels. Taking every table whose starts end at 536 returns seventeen tables,
# because the ten drawn fusion haplotypes are also 550 residues long.
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
assert SHA[PROT] in per, "no cached class II table for the %s consensus" % PROT
tabs = per[SHA[PROT]]
assert max(max(v) for v in tabs.values()) == len(seq[PROT]) - W + 1, \
    "the selected table does not have the window count of protein " + PROT
al = sorted(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
Mx = {s: [tabs[a][s] for a in al] for s in starts}
CFG = collections.OrderedDict()
CFG["DRB1*01:01 percentile rank, matched"] = tabs["HLA-DRB1*01:01"]
CFG["min percentile rank"] = {s: min(v) for s, v in Mx.items()}
CFG["median percentile rank"] = {s: statistics.median(v) for s, v in Mx.items()}
CFG["count of alleles below rank 10"] = {s: -sum(1 for x in v if x < 10.0) for s, v in Mx.items()}
for mname, vv in esm.items():
    m, p = mname.split("|")
    if p != PROT: continue
    x = vv["per_residue_full33"]
    CFG["ESM-2 " + m.split("_")[1] + " w%d mean" % W] = {
        s: -sum(x[s-1:s-1+W]) / float(W) for s in starts if s - 1 + W <= len(x)}

def auc(sc, P, N):
    a = [sc[w] for w in P if w in sc]; b = [sc[w] for w in N if w in sc]
    if not a or not b: return None
    return sum((1.0 if x < y else 0.5 if x == y else 0.0) for x in a for y in b) / (len(a) * len(b))

# Self-check: the window-unit areas must reproduce the deposited file exactly.
bad = []
for fam in sorted(L):
    d = L[fam]["labels"].get(PROT, {})
    P = {int(s) for s, v in d.items() if v["unambiguous"] == "pos"}
    N = {int(s) for s, v in d.items() if v["unambiguous"] == "neg"}
    if len(P) < 3 or len(N) < 3: continue
    key = fam + "|" + PROT
    if key not in DEP: continue
    idx = {r["configuration"]: r for r in DEP[key]["rows"]}
    for k, sc in CFG.items():
        if k not in idx: continue
        mine = auc(sc, P, N)
        if mine is None or abs(mine - idx[k]["auc_window"]) > 5e-5:
            bad.append((fam, k, mine, idx[k]["auc_window"]))
assert not bad, "window-unit self-check failed:\n" + "\n".join(map(str, bad))
print("self-check: window-unit areas reproduce results/external_validity_stratified.json exactly")

def perm_two_sided(sc, P, N, seed):
    obs = auc(sc, P, N)
    if obs is None: return None, None
    pool = [w for w in list(P) + list(N) if w in sc]; k = len([w for w in P if w in sc])
    rnd = random.Random(seed); c = 0; d0 = abs(obs - 0.5)
    for _ in range(PERM_PERCLASS):
        rnd.shuffle(pool)
        v = auc(sc, set(pool[:k]), set(pool[k:]))
        if v is not None and abs(v - 0.5) >= d0 - 1e-12: c += 1
    return obs, (c + 1) / float(PERM_PERCLASS + 1)

def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i]); m = len(ps)
    adj = [0.0] * m; run = 0.0
    for i, k in enumerate(order):
        run = max(run, (m - i) * ps[k]); adj[k] = min(1.0, run)
    return adj

out = {"generated": "2026-12-28", "protein": PROT, "window_width": W,
       "unit": "residue class of the labelled start modulo the window width",
       "note": "classes partition the labelled set; each is residue-disjoint by "
               "construction; two-sided permutation; Holm within each family",
       "permutations": PERM, "seed": SEED, "families": {}}
for fam in sorted(L):
    d = L[fam]["labels"].get(PROT, {})
    P0 = {int(s) for s, v in d.items() if v["unambiguous"] == "pos"}
    N0 = {int(s) for s, v in d.items() if v["unambiguous"] == "neg"}
    if len(P0) < 3 or len(N0) < 3: continue
    allst = sorted(P0 | N0)
    classes = sorted({s % W for s in allst})
    evaluable = []
    for ph in classes:
        keep = [s for s in allst if s % W == ph]
        p = sum(1 for s in keep if s in P0); n = sum(1 for s in keep if s in N0)
        evaluable.append({"class": ph, "n": len(keep), "n_pos": p, "n_neg": n,
                          "evaluable": p >= 3 and n >= 3})
    # Family-level significance is a STRATIFIED permutation test on the statistic the
    # paper reports, which is the median area across the evaluable classes. Labels are
    # permuted within every class simultaneously in each draw, and the median across
    # classes is recomputed. The observed median is compared with its own permutation
    # distribution. An earlier version combined the per class p values by taking their
    # median and passed that to Holm. That quantity is not a p value, it was severely
    # conservative on three classes, and it was never stated in the Methods. It is
    # replaced here rather than merely disclosed, because no combination rule is needed:
    # permuting within strata tests the reported statistic directly and assumes nothing
    # about independence between classes, which matters because 99 of the 106 assay rows
    # that carry a label come from one reference.
    ev_classes = [e["class"] for e in evaluable if e["evaluable"]]
    strata = {c: [s for s in allst if s % W == c] for c in ev_classes}
    npos = {c: sum(1 for s in strata[c] if s in P0) for c in ev_classes}

    def midranks(vals):
        # ascending midranks, so the lowest score takes rank 1 and ties share a midrank
        order = sorted(range(len(vals)), key=lambda i: vals[i])
        r = [0.0] * len(vals); i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]: j += 1
            m = (i + j + 2) / 2.0
            for k in range(i, j + 1): r[order[k]] = m
            i = j + 1
        return r

    # One set of stratified draws is shared by every configuration in the family. What
    # that buys is comparability and exact reproducibility: the configurations are
    # judged against the same rearrangements rather than against different ones. It does
    # not license the correction. Holm is valid under arbitrary dependence between the
    # tests, so it neither needs nor gains from the preserved correlation; a procedure
    # that would exploit it is Westfall-Young step-down, which is not what is done here.
    # The draws are regenerated from the same seed for each configuration rather than
    # held in memory, which is identical in effect and costs nothing at this count.
    def shared_draws():
        r = random.Random(SEED)
        for _ in range(PERM):
            yield {c: r.sample(range(len(strata[c])), npos[c]) for c in ev_classes}

    rows = []; pv = []; specs = []
    for name, sc in CFG.items():
        pp = []
        for e in evaluable:
            if not e["evaluable"]: continue
            keep = [s for s in allst if s % W == e["class"]]
            a, p = perm_two_sided(sc, {s for s in keep if s in P0},
                                  {s for s in keep if s in N0}, SEED + e["class"])
            if a is not None: pp.append({"class": e["class"], "area": round(a, 4),
                                         "_area_full": a, "p": round(p, 4)})
        if not pp: continue
        # medians are taken on full precision values; rounding each class area first
        # and then taking the median moved the last digit on one configuration
        ar = [r["_area_full"] for r in pp]; ps = [r["p"] for r in pp]

        # stratified permutation on the median across classes
        usable = [c for c in ev_classes if all(s in sc for s in strata[c])]
        if len(usable) == len(ev_classes) and usable:
            rk = {c: midranks([sc[s] for s in strata[c]]) for c in usable}
            npair = {c: npos[c] * (len(strata[c]) - npos[c]) for c in usable}
            base = {c: npair[c] + npos[c] * (npos[c] + 1) / 2.0 for c in usable}
            def med_from(sel):
                return statistics.median([(base[c] - sum(rk[c][i] for i in sel[c])) / npair[c]
                                          for c in usable])
            obs_idx = {c: [i for i, s in enumerate(strata[c]) if s in P0] for c in usable}
            t_obs = med_from(obs_idx)
            d0 = abs(t_obs - 0.5)
            # Inclusive tail: a draw landing exactly on the observed distance counts
            # towards the p value. The statistic is discrete, so this is not negligible;
            # the exclusive convention moves one configuration by 0.02. With the add-one
            # correction below the reported value can never be zero.
            # Scored in the single pass below rather than here, so that the draws are
            # generated once for the whole family instead of once per configuration.
            # That is what sharing the draws means, and it is eight times cheaper.
            specs.append((len(rows), usable, rk, npair, base, d0))
            p_strat = mc_half = None
        else:
            t_obs, p_strat, mc_half = None, None, None
        # The window-unit area over the whole labelled set is recorded alongside
        # the class-unit summary so that every value a figure draws comes from one
        # file. For the configurations that external_validity_stratified.json also
        # carries, the self-check above has already shown the two agree; the matched
        # single-molecule rank is not in that file and is only available here.
        aw = auc(sc, P0, N0)
        # Resolution of the score on the labelled windows, the fraction receiving a
        # distinct value. Table 1 reports it for every configuration, so it is
        # deposited here rather than recomputed where it is drawn.
        # Over every scored window of the protein, which is the denominator Table 1
        # uses. Restricting to the labelled windows would give a different quantity
        # and must not be tabulated beside the others.
        vals = list(sc.values())
        res = len(set(vals)) / float(len(vals)) if vals else None
        rows.append({"configuration": name, "area_median": round(statistics.median(ar), 4),
                     "resolution": None if res is None else round(res, 6),
                     "area_min": round(min(ar), 4), "area_max": round(max(ar), 4),
                     "area_window": None if aw is None else round(aw, 4),
                     "p_median_of_per_class": round(statistics.median(ps), 4),
                     "p_stratified": None if p_strat is None else round(p_strat, 4),
                     "p_stratified_mc_half_width_95": None if p_strat is None else round(mc_half, 5),
                     "median_statistic": None if t_obs is None else round(t_obs, 4),
                     "per_class": [{k: v for k, v in c.items() if k != "_area_full"} for c in pp]})
        pv.append(1.0 if p_strat is None else p_strat)
    if specs:
        hits = [0] * len(specs)
        # The exclusive tail counts only draws strictly beyond the observed deviation.
        # The statistic is discrete and many draws land exactly on it, so the two
        # conventions are not interchangeable and the gap is deposited rather than
        # described. See D58.
        hits_excl = [0] * len(specs)
        for dr in shared_draws():
            for k, (ri, usable, rk, npair, base, d0) in enumerate(specs):
                m = statistics.median([(base[c] - sum(rk[c][i] for i in dr[c])) / npair[c]
                                       for c in usable])
                dv = abs(m - 0.5)
                if dv >= d0 - 1e-12:
                    hits[k] += 1
                    if dv > d0 + 1e-12: hits_excl[k] += 1
        for k, (ri, usable, rk, npair, base, d0) in enumerate(specs):
            ps_ = (hits[k] + 1) / float(PERM + 1)
            pe_ = (hits_excl[k] + 1) / float(PERM + 1)
            rows[ri]["p_stratified_exclusive"] = round(pe_, 4)
            rows[ri]["p_stratified_exclusive_full"] = pe_
            rows[ri]["draws_on_the_observed_deviation"] = hits[k] - hits_excl[k]
            rows[ri]["p_stratified"] = round(ps_, 4)
            # full precision as well, because a Holm value recomputed from the rounded
            # p disagrees with the deposited one in the last digit
            rows[ri]["p_stratified_full"] = ps_
            rows[ri]["p_stratified_mc_half_width_95"] = round(
                1.96 * ((ps_ * (1 - ps_) / PERM) ** 0.5), 5)
            pv[ri] = ps_
    for r, a in zip(rows, holm(pv)): r["p_holm"] = round(a, 4)
    # The multiplicity family is itself a specification choice. The grouping used
    # throughout is one family of eight. The obvious alternative separates the language
    # model checkpoints from the rules derived from binding predictions, and it moves the
    # leading configuration across the conventional threshold. Deposited so that the
    # sensitivity is a value read from a file rather than an assertion. See D41.
    alt = None
    gi = [i for i, r in enumerate(rows) if r["configuration"].startswith("ESM-2")]
    gj = [i for i, r in enumerate(rows) if not r["configuration"].startswith("ESM-2")]
    if len(gi) == 4 and len(gj) == 4:
        alt = {}
        for grp in (gi, gj):
            sub = holm([pv[i] for i in grp])
            for j, i in enumerate(grp): alt[rows[i]["configuration"]] = round(sub[j], 4)
    # Summary statistics Figure 6 and section 3.5 report. Deposited because a value a
    # reader sees must come from a file, and a span or a median width computed in prose
    # is a value no one can check.
    meds = [r["area_median"] for r in rows]
    widths = sorted(r["area_max"] - r["area_min"] for r in rows)
    spread = {"span_of_class_medians": round(max(meds) - min(meds), 4),
              "range_width_median": round(statistics.median(widths), 4),
              "range_width_max": round(max(widths), 4)} if rows else None
    out["families"][fam] = {"labelled_windows": len(allst), "pos": len(P0), "neg": len(N0),
                            "classes": evaluable, "rows": rows,
                            "holm_under_two_families_of_four": alt,
                            "class_spread": spread}

# OUT_NAME lets the Monte Carlo error check write elsewhere, so a short exploratory
# run can never overwrite the deposited result. See D51 and D55 for why that matters.
path = R("results", _os.environ.get("OUT_NAME") or ("external_thinned.json" if PROT == "F"
            else "external_thinned_%s.json" % PROT))
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
for fam, dd in out["families"].items():
    ev = [c for c in dd["classes"] if c["evaluable"]]
    print("\n%s  %d labelled, %d pos, %d neg; %d of %d classes evaluable %s"
          % (fam, dd["labelled_windows"], dd["pos"], dd["neg"], len(ev), len(dd["classes"]),
             [(c["class"], c["n_pos"], c["n_neg"]) for c in ev]))
    for r in sorted(dd["rows"], key=lambda r: -r["area_median"]):
        print("   %-40s %.4f  (%.4f to %.4f)  p %.4f  Holm %.4f"
              % (r["configuration"], r["area_median"], r["area_min"], r["area_max"],
                 r["p_stratified"], r["p_holm"]))
print("\nwritten:", os.path.relpath(path, ROOT),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
