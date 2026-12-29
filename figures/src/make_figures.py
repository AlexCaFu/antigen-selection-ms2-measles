# Regenerates every figure in the manuscript from deposited result files.
#
# Plain matplotlib only, so the script runs anywhere with numpy and matplotlib.
# Each figure is written to figures/ beside this script's parent directory.
import json, os, re, glob, statistics, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(os.path.dirname(HERE))
J = lambda n: json.load(open(os.path.join(ROOT, "results", n), encoding="utf8"))

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.direction": "out", "ytick.direction": "out",
                     "savefig.dpi": 400, "savefig.bbox": "tight",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


# Figures are written to a temporary file and then copied into place. A direct
# save into a cloud-synced folder can fail with "Resource deadlock avoided",
# which is the same class of defect recorded as D7 for a redirected write.
import shutil, tempfile
# FIGFMT and FIGDPI select the output format. The default reproduces the PNG set
# at 400 dpi. FIGFMT=tiff FIGDPI=1200 writes the submission set as LZW-compressed
# TIFF into figures/tiff/, which is what the journal asks for. The drawing code is
# identical in both cases, so the two sets cannot diverge.
FMT = os.environ.get("FIGFMT", "png")
FDPI = int(os.environ.get("FIGDPI", "400"))
SUB = os.path.join(OUT, "tiff") if FMT == "tiff" else OUT
if not os.path.isdir(SUB): os.makedirs(SUB)
# Panel letters, drawn on every multi-panel figure so each panel can be cited by letter.
PL = dict(fontsize=11, fontweight="bold", va="bottom", ha="right")

def save(fig, name):
    name = os.path.splitext(name)[0] + (".tif" if FMT == "tiff" else "." + FMT)
    tmp = os.path.join(tempfile.gettempdir(), name)
    kw = {"dpi": FDPI}
    if FMT == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
    fig.savefig(tmp, **kw)
    if FMT == "tiff":
        # Matplotlib hands Pillow an RGBA buffer. An alpha channel in a submitted
        # TIFF is a production hazard, because a transparent background is rendered
        # black by some prepress tools. The background is already opaque white, so
        # compositing onto white and dropping alpha changes no pixel value.
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        with Image.open(tmp) as im:
            if im.mode == "RGBA":
                flat = Image.new("RGB", im.size, (255, 255, 255))
                flat.paste(im, mask=im.split()[3])
                flat.save(tmp, dpi=(FDPI, FDPI), compression="tiff_lzw")
                flat.close()
    shutil.copy(tmp, os.path.join(SUB, name))
    os.remove(tmp)
    plt.close(fig)
    print("  wrote %s (%.1f MB)" % (name, os.path.getsize(os.path.join(SUB, name)) / 1e6))

rl, ms, ev = J("region_level.json"), J("model_size_axis.json"), J("external_validity_stratified.json")
th = J("external_thinned.json")
ls, fi, sc_ = J("external_labels_stratified.json"), J("figure_inputs.json"), J("sampling_comparison.json")
COL = {"analyst": "#C2362F", "data": "#2B6CA3", "model": "#6B6B6B"}
MK = {"analyst": "o", "data": "s", "model": "D"}

# ---- Figure 1, score resolution ----
F2 = [("modal residue frequency","cons","modal"), ("Shannon entropy","cons","shannon"),
      ("relative entropy","cons","relent"), ("BLOSUM-weighted","cons","blosum"),
      ("NetMHCpan-4.1, percentile","classI","distinct_pct"), ("NetMHCpan-4.1, raw score","classI","distinct_raw"),
      ("NetMHCIIpan-4.3, percentile","classII","distinct_pct"), ("NetMHCIIpan-4.3, raw score","classII","distinct_raw"),
      ("ESM-2, all four checkpoints","esm",None)]
fig, ax = plt.subplots(figsize=(5.4, 3.6), layout="constrained")
yy = np.arange(len(F2))[::-1]
for prot, col, mk, off, lab in (("H","#2B6CA3","o",.14,"hemagglutinin"), ("F","#C2362F","s",-.14,"fusion protein")):
    xs = [1.0 if src == "esm" else (fi["conservation"][prot]["w9"][key] if src == "cons"
          else float(np.median(fi[src][prot][key]))) for _, src, key in F2]
    ax.plot(xs, yy + off, mk, color=col, ms=5.5, ls="none", label=lab)
ax.set_yticks(yy); ax.set_yticklabels([f[0] for f in F2]); ax.set_xlim(0, 1.04)
ax.set_xlabel("fraction of windows receiving a distinct score")
ax.grid(axis="x", color="#E6E6E6", lw=.6); ax.set_axisbelow(True)
fig.legend(handles=[plt.Line2D([],[],marker=mk,color=col,ls="none",ms=5.5,label=lab)
                    for col,mk,lab in (("#2B6CA3","o","hemagglutinin"),("#C2362F","s","fusion protein"))],
           loc="outside lower center", ncols=2)
save(fig, "fig1_score_resolution.png")

# ---- Figure 2, the specification grid ----
rows = []
for arm, lab in (("classI","Class I"), ("classII","Class II")):
    for k, al in (("agg","aggregation rule"),):
        for p in ("H","F"):
            rows.append((f"{lab}, {al}", p, "analyst",
                         rl[arm][p][k+"_window_median"], rl[arm][p][k+"_residue_median"], None, None))
for arm, lab, key in (("samplingI","Class I","classI"), ("samplingII","Class II","classII")):
    for p in ("H","F"):
        h = sc_["arms"][key][p]["haplotype"]
        rows.append((f"{lab}, input sampling", p, "data", h["window_median"], h["residue_median"], None, None))
for p in ("H","F"):
    m = ms["proteins"][p]
    rows.append(("ESM-2, model size", p, "model", m["window_median"], m["residue_median"], m["window_ci"], m["residue_ci"]))
fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.4), sharey=True, layout="constrained")
ypos = list(range(len(rows)))[::-1]
for axp, ttl, vi, ci in ((axes[0],"Window level",3,5), (axes[1],"Residue level",4,6)):
    for y, r in zip(ypos, rows):
        c = COL[r[2]]
        if r[ci]: axp.plot(r[ci], [y,y], color=c, lw=1.6, solid_capstyle="butt", zorder=2)
        axp.plot(r[vi], y, MK[r[2]], color=c, ms=5.5, zorder=3,
                 mec="white" if r[2]=="model" else c, mew=0.6)
    axp.set_xlim(0,1.02); axp.set_title(ttl)
    axp.set_xlabel("Jaccard agreement\n(lower = axis perturbs selection more)")
    axp.grid(axis="x", color="#E6E6E6", lw=.6); axp.set_axisbelow(True)
axes[0].set_yticks(ypos); axes[0].set_yticklabels([f"{r[0]} ({r[1]})" for r in rows])
fig.legend(handles=[plt.Line2D([],[],marker=MK[k],color=COL[k],ls="none",ms=5.5,label=l)
                    for k,l in (("analyst","analyst choice"),("data","input sequence (data)"),("model","model checkpoint"))],
           loc="outside lower center", ncols=3)
for _l, _a in zip("ab", axes):
    _a.text(-0.08, 1.02, _l, transform=_a.transAxes, **PL)
save(fig, "fig2_specification_grid.png")

# ---- Figure 3, checkpoint agreement ----
CK = ["esm2_t6_8M_UR50D","esm2_t12_35M_UR50D","esm2_t30_150M_UR50D","esm2_t33_650M_UR50D"]
LBL = ["8M","35M","150M","650M"]
fig, axes = plt.subplots(1, 2, figsize=(6.0, 3.0), layout="constrained")
for axp, p, ttl in ((axes[0],"H","Hemagglutinin"), (axes[1],"F","Fusion protein")):
    pw = ms["proteins"][p]["pairwise_window_median_over_sequences"]
    M = np.full((4,4), np.nan)
    for i in range(4):
        for j in range(4):
            if i == j: continue
            k = "|".join(sorted([CK[i],CK[j]], key=CK.index))
            if k in pw: M[i,j] = M[j,i] = pw[k]
    im = axp.imshow(M, cmap="viridis", vmin=0, vmax=.7)
    axp.set_xticks(range(4)); axp.set_xticklabels(LBL)
    axp.set_yticks(range(4)); axp.set_yticklabels(LBL); axp.set_title(ttl)
    for sp in axp.spines.values(): sp.set_visible(False)
    for i in range(4):
        for j in range(4):
            if not np.isnan(M[i,j]):
                axp.text(j, i, "%.2f" % M[i,j], ha="center", va="center", fontsize=8,
                         color="white" if M[i,j] < .42 else "black")
cb = fig.colorbar(im, ax=axes, shrink=.86, pad=.02)
cb.set_label("Jaccard agreement\nbetween checkpoints", fontsize=8)
for _l, _a in zip("ab", axes):
    _a.text(-0.08, 1.02, _l, transform=_a.transAxes, **PL)
save(fig, "fig3_checkpoint_agreement.png")
print("figures 1 to 3 written")

# ---- score tables for the label-level figures ----
esm = json.load(open(os.path.join(ROOT, "esm_arm", "esm_scores.json"), encoding="utf8"))
def parse(body):
    lines = [l for l in body.split("\n") if l.strip()]; hdr = lines[0].split("\t")
    iS, iL, iP = hdr.index("start"), hdr.index("length"), hdr.index("rank"); out = {}
    for l in lines[1:]:
        q = l.split("\t")
        if q[iL] == "15": out[int(q[iS])] = float(q[iP])
    return out
per = {}
for f in glob.glob(os.path.join(ROOT, "cache2", "*.json")):
    d = json.load(open(f, encoding="utf8")); b = d.get("response_body") or ""
    if b.split("\n")[0].startswith("allele\t"):
        per.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = parse(b)
SHA = {k.split("|")[1]: v["sequence_sha256"] for k, v in esm.items()}
tabs = per[SHA["F"]]; alle = sorted(tabs)
starts = sorted(set.intersection(*[set(t) for t in tabs.values()]))
M = {st: [tabs[a][st] for a in alle] for st in starts}
CFGF = {"min percentile rank": {st: min(v) for st, v in M.items()},
        "median percentile rank": {st: statistics.median(v) for st, v in M.items()},
        "count of alleles below rank 10": {st: -sum(1 for x in v if x < 10.0) for st, v in M.items()}}
CFGF["DRB1*01:01 percentile rank, matched"] = {st: tabs["HLA-DRB1*01:01"][st] for st in starts}
for mn, vv in esm.items():
    m, p = mn.split("|")
    if p != "F": continue
    x = vv["per_residue_full33"]
    CFGF["ESM-2 " + m.split("_")[1] + " w15 mean"] = {st: -sum(x[st-1:st-1+15])/15.0
                                                      for st in starts if st-1+15 <= len(x)}
LF = ls["sets"]["mhc_classII_binding"]["labels"]["F"]
pos = sorted(int(s) for s, v in LF.items() if v["unambiguous"] == "pos")
neg = sorted(int(s) for s, v in LF.items() if v["unambiguous"] == "neg")
def auc(s_, P, N):
    n = 0.0
    for a in P:
        for b in N: n += 1.0 if s_[a] < s_[b] else (0.5 if s_[a] == s_[b] else 0.0)
    return n / (len(P) * len(N))
def tile_area(s_, phase, W=15):
    allst = sorted(set(pos) | set(neg)); t0 = min(allst) - phase; tt = {}
    for st in allst: tt.setdefault((st - t0) // W, []).append(st)
    tl = {}
    for t, ss in tt.items():
        pp = sum(1 for st in ss if st in pos); nn = sum(1 for st in ss if st in neg)
        if pp > nn: tl[t] = 1
        elif nn > pp: tl[t] = 0
    tv = {t: float(np.mean([s_[st] for st in tt[t] if st in s_])) for t in tl if any(st in s_ for st in tt[t])}
    P = [t for t in tv if tl[t] == 1]; N = [t for t in tv if tl[t] == 0]
    return auc(tv, P, N) if len(P) >= 4 and len(N) >= 4 else float("nan")

ORDER = ["DRB1*01:01 percentile rank, matched","min percentile rank","median percentile rank",
         "count of alleles below rank 10","ESM-2 t33 w15 mean","ESM-2 t30 w15 mean",
         "ESM-2 t12 w15 mean","ESM-2 t6 w15 mean"]
NICE = {"DRB1*01:01 percentile rank, matched":"DRB1*01:01, matched","min percentile rank":"min percentile rank","median percentile rank":"median percentile rank",
        "count of alleles below rank 10":"count below rank 10","ESM-2 t33 w15 mean":"ESM-2 650M",
        "ESM-2 t30 w15 mean":"ESM-2 150M","ESM-2 t12 w15 mean":"ESM-2 35M","ESM-2 t6 w15 mean":"ESM-2 8M"}
SUP = lambda c: c.startswith(("min","median","count"))
MATCH = "DRB1*01:01 percentile rank, matched"
def colour(c): return "#B8860B" if c == MATCH else ("#1F7A4C" if SUP(c) else "#7A3FA0")
TH = {f: {r["configuration"]: r for r in b["rows"]} for f, b in th["families"].items()}
THC = {f: [c["class"] for c in b["classes"] if c["evaluable"]] for f, b in th["families"].items()}

# ---- Figure 4, label composition ----
raw = json.load(open(os.path.join(ROOT, "iedb_epitopes", "measles_epitopes_raw.json"), encoding="utf8"))
cons = json.load(open(os.path.join(ROOT, "measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}
HRE, FRE = re.compile(r"h[ae]+magglutinin", re.I), re.compile(r"fusion", re.I)
asy, cls = collections.Counter(), collections.Counter()
for r in raw:
    if r.get("structure_type") != "Linear peptide" or r.get("linear_sequence_length") != 15: continue
    s_ = r.get("linear_sequence")
    if not s_: continue
    pr = set()
    for a in (r.get("curated_source_antigens") or []):
        nm = a.get("name", "")
        if HRE.search(nm): pr.add("H")
        if FRE.search(nm): pr.add("F")
    if not any(s_ in seq[p] for p in pr): continue
    mc = r.get("mhc_classes")
    cls["no MHC class" if not mc else "class " + "/".join(mc)] += 1
    for a in (r.get("assay_names") or []): asy[str(a)] += 1
FAM = {"ELISA":"antibody binding","microarray":"antibody binding","neutrali":"antibody binding",
       "IFNg":"T cell","proliferation":"T cell","ICS":"T cell","antibody help":"T cell",
       "purified MHC":"MHC binding","dissociation constant":"MHC binding"}
FAMC = {"antibody binding":"#C2362F","T cell":"#2B6CA3","MHC binding":"#1F7A4C","other":"#9A9A9A"}
SHORT = {"qualitative binding|ELISA":"ELISA (antibody)","IFNg release|ELISPOT":"IFNg ELISPOT",
 "proliferation|3H-thymidine":"proliferation","qualitative binding|purified MHC/competitive/fluorescence":"purified MHC competition",
 "IFNg release|ICS":"IFNg ICS","antibody help|in vivo assay":"antibody help, in vivo",
 "qualitative binding|microarray":"microarray (antibody)",
 "dissociation constant KD (~EC50)|purified MHC/direct/fluorescence|nM":"KD, purified MHC"}
famof = lambda k: next((f for pat, f in FAM.items() if pat in k), "other")
top = [(SHORT.get(k, k[:26]), v, famof(k)) for k, v in asy.most_common(8)]
sets = [("MHC class II\nbinding","mhc_classII_binding"),("T cell\nclass II","tcell_classII"),("antibody\nbinding","bcell_linear")]
cl = [x for x, _ in cls.most_common()]; cv = [cls[x] for x in cl]
fig = plt.figure(figsize=(6.6, 5.2), layout="constrained"); gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1])
a = fig.add_subplot(gs[0, :]); yy = np.arange(len(top))[::-1]
a.barh(yy, [t[1] for t in top], color=[FAMC[t[2]] for t in top], height=.66)
a.set_yticks(yy); a.set_yticklabels([t[0] for t in top]); a.margins(x=.16)
a.set_xlabel("assay records on mapped 15-mer epitopes")
a.set_title("Assay types pooled into a single positive or negative label")
for y, t in zip(yy, top): a.text(t[1] + 3, y, str(t[1]), va="center", fontsize=8)
a.legend(handles=[plt.Rectangle((0,0),1,1,color=FAMC[f],label=f) for f in ("antibody binding","T cell","MHC binding")],
         loc="lower right", fontsize=8)
a.text(-0.16, 1.02, "a", transform=a.transAxes, **PL)
b = fig.add_subplot(gs[1, 0])
b.barh(range(len(cl))[::-1], cv, color=["#6B6B6B" if "no MHC" in x else "#2B6CA3" for x in cl], height=.6)
b.set_yticks(range(len(cl))[::-1]); b.set_yticklabels(cl); b.margins(x=.24)
b.set_xlabel("epitope structures"); b.set_title("MHC class recorded")
for yv, v in zip(range(len(cl))[::-1], cv): b.text(v + 4, yv, str(v), va="center", fontsize=8)
b.text(-0.30, 1.02, "b", transform=b.transAxes, **PL)
c = fig.add_subplot(gs[1, 1]); x = np.arange(3); w = .26
for off, key, col, lab in ((-w,"pos","#1F7A4C","positive"), (0,"neg","#C2362F","negative"), (w,"mixed","#9A9A9A","mixed")):
    c.bar(x + off, [ls["sets"][k]["counts"]["F"][key] for _, k in sets], w, color=col, label=lab)
c.set_xticks(x); c.set_xticklabels(["MHC II\nbinding","T cell\nclass II","antibody"])
c.set_ylabel("labeled windows"); c.set_title("Fusion protein, by family"); c.set_ylim(0, 112)
c.text(-0.18, 1.02, "c", transform=c.transAxes, **PL)
c.legend(fontsize=8, ncols=3, loc="upper center", columnspacing=.8, handlelength=1.1)
save(fig, "fig4_label_composition.png")

# ---- Figure 5, external agreement by family, residue-class unit ----
FAMS = [("mhc_classII_binding","MHC class II binding"),("tcell_classII","T cell class II"),
        ("bcell_linear","antibody binding")]
fig, axes = plt.subplots(1, 3, figsize=(6.7, 3.8), sharey=True, layout="constrained")
yy = np.arange(len(ORDER))[::-1]
for axp, (fam, ttl) in zip(axes, FAMS):
    B = th["families"][fam]; byc = TH[fam]
    axp.axvline(.5, color="#9A9A9A", lw=.9, ls=(0,(4,3)), zorder=1)
    for y, cfg in zip(yy, ORDER):
        r = byc.get(cfg)
        if r is None: continue
        # area_window is deposited for every configuration including the matched
        # one, so the window-level tick is drawn on every row rather than only on
        # the rows that external_validity_stratified.json happens to carry.
        if r.get("area_window") is not None:
            axp.plot(r["area_window"], y, "|", color="#404040", ms=9, mew=1.4, zorder=3)
        col = colour(cfg)
        axp.plot([r["area_min"], r["area_max"]], [y,y], color=col, lw=1.5, solid_capstyle="butt", zorder=2)
        axp.plot(r["area_median"], y, "o", color=col, ms=6, zorder=4)
    axp.set_xlim(.05, 1.0); axp.set_xlabel("tie-aware area")
    axp.set_title("%s\n%d pos, %d neg\n%d of %d classes evaluable"
                  % (ttl, B["pos"], B["neg"], len(THC[fam]), len(B["classes"])), fontsize=8)
    axp.grid(axis="x", color="#EDEDED", lw=.6); axp.set_axisbelow(True)
axes[0].set_yticks(yy); axes[0].set_yticklabels([NICE[c] for c in ORDER])
fig.legend(handles=[plt.Line2D([],[],marker="o",color="#B8860B",ls="none",ms=6,label="matched molecule"),
                    plt.Line2D([],[],marker="o",color="#1F7A4C",ls="none",ms=6,label="panel-aggregated"),
                    plt.Line2D([],[],marker="o",color="#7A3FA0",ls="none",ms=6,label="ESM-2"),
                    plt.Line2D([],[],color="#404040",marker="|",ls="none",ms=9,mew=1.4,label="window-level area"),
                    plt.Line2D([],[],color="#6B6B6B",lw=1.5,label="range over residue classes")],
           loc="outside lower center", ncols=5, fontsize=7.5)
for _l, _a in zip("abc", axes):
    _a.text(-0.08, 1.02, _l, transform=_a.transAxes, **PL)
save(fig, "fig5_external_agreement.png")

# ---- Figure 6, spread across residue classes against spread across configurations ----
FAM6 = "mhc_classII_binding"
fig, ax = plt.subplots(figsize=(5.6, 3.6), layout="constrained")
cls = THC[FAM6]
MKR = {"DRB1*01:01 percentile rank, matched":"o","min percentile rank":"s",
       "median percentile rank":"^","count of alleles below rank 10":"D",
       "ESM-2 t33 w15 mean":"v","ESM-2 t30 w15 mean":"P","ESM-2 t12 w15 mean":"X",
       "ESM-2 t6 w15 mean":"*"}
for cfg in ORDER:
    r = TH[FAM6].get(cfg)
    if r is None: continue
    pc = {c["class"]: c["area"] for c in r["per_class"]}
    ax.plot(cls, [pc[c] for c in cls], "-", marker=MKR[cfg], color=colour(cfg),
            ms=6 if MKR[cfg] != "*" else 8, lw=1.2,
            alpha=.95 if cfg == MATCH else .8, zorder=4 if cfg == MATCH else 3)
ax.axhline(.5, color="#9A9A9A", lw=.9, ls=(0,(4,3)))
ax.set_xlabel("residue class of the labeled start, modulo the window width")
ax.set_ylabel("tie-aware area"); ax.set_xticks(cls); ax.margins(x=.18, y=.10)
ax.grid(color="#EDEDED", lw=.6); ax.set_axisbelow(True)
meds = [TH[FAM6][c]["area_median"] for c in ORDER if c in TH[FAM6]]
wid = sorted(TH[FAM6][c]["area_max"] - TH[FAM6][c]["area_min"] for c in ORDER if c in TH[FAM6])
ax.set_title("configuration medians span %.4f; class ranges have median width %.4f"
             % (max(meds) - min(meds), wid[len(wid)//2]), fontsize=8)
fig.legend(handles=[plt.Line2D([],[],color=colour(c),marker=MKR[c],ms=5,label=NICE[c])
                    for c in ORDER if c in TH[FAM6]]
                   + [plt.Line2D([],[],color="#9A9A9A",ls=(0,(4,3)),label="chance")],
           loc="outside lower center", ncols=3, fontsize=7.5)
save(fig, "fig6_residue_class_spread.png")

# ---- Figure 7, label geometry and the residue classes ----
W = 15
CLSCOL = {1: "#2B6CA3", 6: "#C2362F", 11: "#1F7A4C"}
fig, ax = plt.subplots(figsize=(7.0, 2.6), layout="constrained")
for st in neg:
    ax.add_patch(plt.Rectangle((st, 0.06), W, 0.30, lw=0, alpha=.55,
                               color=CLSCOL.get(st % W, "#B9B9B9")))
for st in pos:
    ax.add_patch(plt.Rectangle((st, 0.54), W, 0.30, lw=0, alpha=.55,
                               color=CLSCOL.get(st % W, "#B9B9B9")))
ax.set_xlim(0, 552); ax.set_ylim(0, 1.0)
ax.set_yticks([0.21, 0.69]); ax.set_yticklabels(["negative","positive"])
ax.set_xlabel("residue position on measles fusion protein")
allp = sorted(pos + neg)
gaps = collections.Counter(b - a for a, b in zip(allp, allp[1:]))
ov = sum(1 for a, b in zip(allp, allp[1:]) if b - a < W)
ax.set_title("Every labeled 15-mer drawn at its true extent, colored by residue class", fontsize=8.5)
ax.text(552, 0.97, "%d of %d consecutive pairs share residues; %d of them lie %d starts apart"
        % (ov, len(allp) - 1, gaps[5], 5), fontsize=7.5, color="#404040", ha="right", va="top")
fig.legend(handles=[plt.Line2D([],[],color=CLSCOL[c],lw=6,alpha=.55,label="class %d" % c) for c in sorted(CLSCOL)]
                   + [plt.Line2D([],[],color="#B9B9B9",lw=6,alpha=.55,label="classes with too few labels to evaluate")],
           loc="outside lower center", ncols=4, fontsize=8)
save(fig, "fig7_label_geometry.png")

# ---- Figure 8, resolution against agreement ----
byc = TH["mhc_classII_binding"]
fig, ax = plt.subplots(figsize=(5.6, 3.6), layout="constrained")
for cfg in ORDER:
    r = byc.get(cfg)
    if r is None: continue
    s_ = CFGF[cfg]; res = len(set(s_.values())) / len(s_); col = colour(cfg)
    # No range bars here. The four ESM-2 checkpoints resolve exactly 1.0, so their
    # bars coincide, and offsetting them along x would place points beyond 1.0,
    # which no fraction can take. The ranges across classes are in Figures 5 and 6.
    ax.plot(res, r["area_median"], "o", color=col, ms=7, zorder=3)
    ax.annotate(NICE[cfg], (res, r["area_median"]), textcoords="offset points",
                xytext=(7, -13 if cfg == "ESM-2 t33 w15 mean" else 7), fontsize=7.5, color=col)
ax.axhline(.5, color="#9A9A9A", lw=.9, ls=(0,(2,2)))
ax.text(.52, .455, "chance", fontsize=7.5, color="#6B6B6B", ha="center")
ax.set_xlabel("fraction of windows receiving a distinct score")
ax.set_ylabel("tie-aware area, median over residue classes")
ax.set_xlim(-.05, 1.15); ax.margins(y=.10)
ax.grid(color="#EDEDED", lw=.6); ax.set_axisbelow(True)
save(fig, "fig8_resolution_vs_agreement.png")
print("all eight manuscript figures written to figures/")
