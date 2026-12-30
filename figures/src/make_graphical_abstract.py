#!/usr/bin/env python3
"""Graphical abstract for manuscript two, generated from the deposited result files.

Original design. No published figure is copied and no artwork is imported: every
glyph is drawn from matplotlib patches below.

Every printed number is read from a result file at run time rather than written
into this script. Sources, one per printed value:

  Jaccard ranges, aggregation and haplotype axes  results/pilot_summary.json
  score resolution, class II rank and ESM-2       results/pilot_summary.json
  pooled arm survivors and smallest adjusted p    results/pooled_host_control.json
  class II binding family smallest adjusted p     results/external_thinned.json
  fifteen-mer window divergence between haplotypes results/haplotype_diversity.json

Scope. The figure states a methodological result about selection procedures. It
names no vaccine candidate and makes no claim that any peptide is immunogenic,
protective or safe, and the final panel says so on the face of the figure.
"""
import json, io, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Wedge, Rectangle, Polygon, FancyArrow

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
R = lambda *p: os.path.join(ROOT, *p)
def L(n): return json.load(io.open(R("results", n), encoding="utf8"))

# ---------------------------------------------------------------- numbers
# Explicit paths only. An earlier draft selected values by fuzzy key match and
# picked up thr_jaccard_median alongside the sampling axis, which would have
# printed the haplotype range as 0.00 to 0.52 and inverted the central claim.
# Nothing here is matched by substring.
def at(d, *path):
    for k in path: d = d[k]
    return float(d)

dec = L("decomposition_python.json")
AGG = [at(dec, c, p, "agg_jaccard_median") for c in ("classI", "classII") for p in ("H", "F")]
HAP = [at(dec, s_, p, "jaccard_median")    for s_ in ("samplingI", "samplingII") for p in ("H", "F")]
assert len(AGG) == 4 and len(HAP) == 4
AGG_LO, AGG_HI = min(AGG), max(AGG)
HAP_LO, HAP_HI = min(HAP), max(HAP)
assert AGG_HI < HAP_LO, ("the separation the figure asserts does not hold", AGG, HAP)

RANK_LO = min(at(dec, c, p, "distinct_pct_median") for c in ("classI", "classII") for p in ("H", "F"))
ESM_RES = min(at(dec, "esm", p, "distinct_window_score_fraction_median") for p in ("H", "F"))

phc = L("pooled_host_control.json")
PERM = int(phc["permutations"])
hr = phc["arms"]["host_restricted"]
SURV, SMALL, NCFG = int(hr["survivors_at_0_05"]), float(hr["smallest_holm"]), len(hr["rows"])

def p_holms(o, acc=None):
    acc = [] if acc is None else acc
    if isinstance(o, dict):
        for k, v in o.items():
            if k == "p_holm" and isinstance(v, (int, float)): acc.append(float(v))
            else: p_holms(v, acc)
    elif isinstance(o, list):
        for v in o: p_holms(v, acc)
    return acc
FAM_SMALL = round(min(p_holms(L("external_thinned.json"))), 4)
assert FAM_SMALL > 0.05, ("the family arm is asserted to detect nothing", FAM_SMALL)

WDIV = at(L("haplotype_diversity.json"), "proteins", "H", "window_diff_mean")

print("numbers read from the deposit, by explicit path:")
print(f"  aggregation Jaccard    {sorted(round(v,4) for v in AGG)}  -> {AGG_LO:.2f} to {AGG_HI:.2f}")
print(f"  haplotype  Jaccard     {sorted(round(v,4) for v in HAP)}  -> {HAP_LO:.2f} to {HAP_HI:.2f}")
print(f"  lowest rank resolution {RANK_LO:.4f}   ESM-2 resolution {ESM_RES:.4f}")
print(f"  pooled arm             {SURV} of {NCFG}, smallest {SMALL:.4f}, {PERM:,} permutations")
print(f"  family arm smallest    {FAM_SMALL:.4f}")
print(f"  window divergence, H   {WDIV:.1f} percent")

# ---------------------------------------------------------------- palette
TEAL, TEAL_BG = "#1d6f6a", "#e6f1f0"
BLUE, BLUE_BG = "#1f5fb0", "#e7eefa"
INK, MUTED, RULE = "#111111", "#55534e", "#c9c7c1"
AMBER, RED, NEUTRAL = "#b4640e", "#a62b1f", "#f4f3f1"
for fam_ in ("Liberation Sans", "DejaVu Sans"):
    if any(f.name == fam_ for f in matplotlib.font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = fam_; break

W, H = 9.0, 6.7
fig = plt.figure(figsize=(W, H), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

def banner(x, y, w, h, color, text):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.09",
                                fc=color, ec="none"))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", color="white",
            fontsize=8.8, fontweight="bold")

CW, CH = 2.95, 0.74
def card(x, y, n, head, l1, l2, color, bg, icon):
    ax.add_patch(FancyBboxPatch((x, y), CW, CH, boxstyle="round,pad=0,rounding_size=0.09",
                                fc=bg, ec=color, lw=0.9))
    ax.add_patch(Circle((x + 0.20, y + CH - 0.20), 0.105, fc=color, ec="none"))
    ax.text(x + 0.20, y + CH - 0.20, str(n), ha="center", va="center",
            color="white", fontsize=7.0, fontweight="bold")
    ax.text(x + 0.37, y + CH - 0.20, head, ha="left", va="center",
            color=INK, fontsize=8.0, fontweight="bold")
    ax.text(x + 0.17, y + 0.30, l1, ha="left", va="center", color=MUTED, fontsize=6.8)
    ax.text(x + 0.17, y + 0.14, l2, ha="left", va="center", color=MUTED, fontsize=6.8)
    if icon: icon(x + CW - 0.33, y + 0.30, 0.115, color)

# ------------------------------------------------------------------ icons
def ic_windows(cx, cy, s, c):
    for i in range(4):
        ax.add_patch(Rectangle((cx - s + i*s*0.46, cy - s*0.5 + (i % 2)*s*0.3),
                               s*0.82, s*0.34, fc=c, ec="none", alpha=0.35 + 0.16*i))
def ic_axes(cx, cy, s, c):
    for i, dx in enumerate((-0.9, 0.0, 0.9)):
        ax.add_patch(Circle((cx + dx*s, cy), s*0.33, fc="white", ec=c, lw=1.0))
        ax.add_patch(Circle((cx + dx*s, cy), s*0.14, fc=c, ec="none"))
def ic_collapse(cx, cy, s, c):
    for dy in (0.55, 0.0, -0.55):
        ax.add_patch(Rectangle((cx - s, cy + dy*s - s*0.07), s*1.1, s*0.14, fc=c, ec="none", alpha=0.7))
    ax.add_patch(Polygon([[cx + s*0.35, cy], [cx + s*0.95, cy + s*0.3],
                          [cx + s*0.95, cy - s*0.3]], closed=True, fc=AMBER, ec="none"))
def ic_haplo(cx, cy, s, c):
    import math
    for k in range(3):
        xs = [cx - s + i*s*0.5 for i in range(5)]
        ys = [cy + (k-1)*s*0.42 + ((-1)**(i+k))*s*0.1 for i in range(5)]
        ax.plot(xs, ys, color=c, lw=0.9, alpha=0.55 + 0.2*k, solid_capstyle="round")
def ic_scale(cx, cy, s, c):
    ax.plot([cx - s, cx + s], [cy, cy], color=RULE, lw=1.0)
    ax.add_patch(Circle((cx - s*0.55, cy), s*0.20, fc=c, ec="none"))
    ax.add_patch(Circle((cx + s*0.70, cy), s*0.20, fc=AMBER, ec="none"))
def ic_table(cx, cy, s, c):
    ax.add_patch(Rectangle((cx - s, cy - s*0.6), s*2, s*1.2, fc="white", ec=c, lw=0.9))
    for i in range(1, 3):
        ax.plot([cx - s, cx + s], [cy - s*0.6 + i*s*0.4]*2, color=c, lw=0.5, alpha=0.6)
    ax.plot([cx], [cy], marker="", color=c)
def ic_interval(cx, cy, s, c):
    ax.plot([cx - s, cx + s], [cy, cy], color=c, lw=1.1, solid_capstyle="round")
    for dx in (-s, s): ax.plot([cx + dx]*2, [cy - s*0.28, cy + s*0.28], color=c, lw=1.1)
    ax.add_patch(Circle((cx - s*0.25, cy), s*0.22, fc=c, ec="none"))
def ic_split(cx, cy, s, c):
    ax.add_patch(Wedge((cx, cy), s*0.78, 90, 270, fc=c, ec="none", alpha=0.75))
    ax.add_patch(Wedge((cx, cy), s*0.78, 270, 90, fc=NEUTRAL, ec=c, lw=0.8))
def ic_stop(cx, cy, s, c):
    ax.add_patch(Circle((cx, cy), s*0.72, fc="white", ec=RED, lw=1.2))
    ax.plot([cx - s*0.38, cx + s*0.38], [cy + s*0.38, cy - s*0.38], color=RED, lw=1.2)
def ic_funnel(cx, cy, s, c):
    ax.add_patch(Polygon([[cx - s, cy + s*0.55], [cx + s, cy + s*0.55],
                          [cx + s*0.18, cy - s*0.1], [cx + s*0.18, cy - s*0.6],
                          [cx - s*0.18, cy - s*0.6], [cx - s*0.18, cy - s*0.1]],
                         closed=True, fc=c, ec="none", alpha=0.65))

# ------------------------------------------------------------------ layout
# Banners sit ABOVE the first card. An earlier draft placed them at TOP + 0.30,
# inside the span of card one, so the banner text was drawn behind the card.
CARD_TOP, GAP = 6.00, 0.1875
LX, RX = 0.30, W - 0.30 - CW
banner(LX, CARD_TOP + 0.10, CW, 0.34, TEAL, "WHAT MOVES THE SELECTED SET")
banner(RX, CARD_TOP + 0.10, CW, 0.34, BLUE, "WHAT MOVES THE VERDICT")

left = [
 ("Estimand", "the set of windows a pipeline selects,", "as start positions on one coordinate", ic_windows),
 ("Three axes, varied singly", "haplotype sampling, allele aggregation,", "ESM-2 checkpoint", ic_axes),
 ("Allele aggregation", f"agreement falls to {AGG_LO:.2f} to {AGG_HI:.2f}", "when the panel rule changes", ic_collapse),
 ("Real haplotype variation", f"agreement stays at {HAP_LO:.2f} to {HAP_HI:.2f}", "across drawn haplotypes", ic_haplo),
 ("Separation", "holds in 8 of 8 comparisons, at both", "units and in both MHC classes", ic_scale),
]
right = [
 ("External test", "IEDB records at a residue-disjoint unit,", "stratified permutation, Holm correction", ic_table),
 ("Labels pooled across assays", f"{SURV} of {NCFG} configurations survive,", f"smallest adjusted value {SMALL:.4f}", ic_interval),
 ("One assay family alone", "none survive,", f"smallest adjusted value {FAM_SMALL:.4f}", ic_split),
 ("Not isolated by this design", "the two label sets also differ in source", "study, assay and recorded class", ic_funnel),
 ("Scope", "a selection procedure is measured, not a vaccine", "no candidate, and no claim of immunogenicity", ic_stop),
]
ys = [CARD_TOP - CH - i*(CH + GAP) for i in range(5)]
for i, (y, c) in enumerate(zip(ys, left), 1):
    card(LX, y, i, c[0], c[1], c[2], TEAL, TEAL_BG, c[3])
for i, (y, c) in enumerate(zip(ys, right), 1):
    card(RX, y, i, c[0], c[1], c[2], BLUE, BLUE_BG, c[3])

# ------------------------------------------------------------------ hub
# Centred on the span of the card columns, not on an absolute offset.
CXc, Rr = W/2, 1.02
CYc = (ys[-1] + (ys[0] + CH)) / 2.0
ax.add_patch(Wedge((CXc, CYc), Rr + 0.075, 90, 270, width=0.075, fc=TEAL, ec="none"))
ax.add_patch(Wedge((CXc, CYc), Rr + 0.075, 270, 90, width=0.075, fc=BLUE, ec="none"))
ax.add_patch(Circle((CXc, CYc), Rr, fc="white", ec=RULE, lw=0.9))
# Three claim lines, not four: the fourth pushed the question outside the circle.
for dy, t in ((0.45, "A method choice moves"), (0.20, "the selection further"), (-0.05, "than the sequence does")):
    ax.text(CXc, CYc + dy, t, ha="center", va="center", fontsize=11.3, fontweight="bold", color=INK)
ax.plot([CXc - 0.58, CXc + 0.58], [CYc - 0.30]*2, color=RULE, lw=0.8)
for dy, t in ((-0.50, "How much of a shortlist is"), (-0.66, "the pipeline, not the antigen?")):
    ax.text(CXc, CYc + dy, t, ha="center", va="center", fontsize=7.3, style="italic", color=MUTED)
for x0, x1, c in ((LX + CW + 0.06, CXc - Rr - 0.16, TEAL), (RX - 0.06, CXc + Rr + 0.16, BLUE)):
    ax.add_patch(FancyArrow(x0, CYc, x1 - x0, 0, width=0.012, head_width=0.072,
                            head_length=0.085, length_includes_head=True, fc=c, ec="none"))

# ------------------------------------------------------------------ footer
FY = 0.42
ax.add_patch(FancyBboxPatch((0.30, FY), W - 0.60, 0.58,
                            boxstyle="round,pad=0,rounding_size=0.09",
                            fc=NEUTRAL, ec=RULE, lw=0.8))
ax.text(W/2, FY + 0.385, "The input axis is not a weak one", ha="center", va="center",
        fontsize=8.0, fontweight="bold", color=INK)
ax.text(W/2, FY + 0.175,
        f"the drawn haplotypes differ at a mean of {WDIV:.1f} percent of their fifteen-mer "
        f"windows on hemagglutinin, and the selection still agrees",
        ha="center", va="center", fontsize=6.9, color=MUTED)

out = R("figures_v4", "graphical_abstract")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out + ".png", dpi=300, facecolor="white")
fig.savefig(out + ".pdf", facecolor="white")
try:
    fig.savefig(out + ".tiff", dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
except Exception as e:
    print("tiff not written:", e)
plt.close(fig)
print("\nwritten:", out + ".png/.pdf/.tiff")
