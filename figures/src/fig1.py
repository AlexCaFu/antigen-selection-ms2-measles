# Figure 1: every axis of the specification grid at two units, with intervals
# only where a resampling unit exists.
import json, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans"],
                     "font.size": 8, "axes.linewidth": 0.6})

# window, residue, and (low, high) for each unit where an interval exists
ROWS = [
 ("Aggregation rule, class I",      0.2432, 0.4188, None, None, "analyst"),
 ("Aggregation rule, class II",     0.1795, 0.2941, None, None, "analyst"),
 ("Percentile threshold, class I",  0.5217, 0.9350, None, None, "analyst"),
 ("Percentile threshold, class II", 0.3887, 0.8043, None, None, "analyst"),
 ("ESM-2 model size, width 9",      0.4550, 0.4947, (0.4286,0.5385), (0.4669,0.5080), "model"),
 ("Input sampling, class I",        0.7083, 0.8242, (0.7083,0.9048), (0.7487,0.9053), "data"),
 ("Input sampling, class II",       0.7500, 0.8070, (0.6400,0.8261), (0.7134,0.9226), "data"),
]
ROWS_F = [
 ("Aggregation rule, class I",      0.2632, 0.3941, None, None, "analyst"),
 ("Aggregation rule, class II",     0.2059, 0.4152, None, None, "analyst"),
 ("Percentile threshold, class I",  0.4897, 0.9106, None, None, "analyst"),
 ("Percentile threshold, class II", 0.3987, 0.8060, None, None, "analyst"),
 ("ESM-2 model size, width 9",      0.2032, 0.2198, (0.1943,0.2121), (0.2168,0.2232), "model"),
 ("Input sampling, class I",        0.8261, 0.8564, (0.7917,0.9091), (0.8380,0.9222), "data"),
 ("Input sampling, class II",       0.9091, 0.8897, (0.8636,1.0000), (0.7794,1.0000), "data"),
]
COL = {"analyst": "#1f4e79", "data": "#8c3b00", "model": "#4a6741"}
MK = {"window": "o", "residue": "s"}

fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.5), sharey=True)
for ax, rows, title in zip(axes, (ROWS, ROWS_F), ("Haemagglutinin", "Fusion protein")):
    ys = range(len(rows))
    for y, (label, w, r, wci, rci, kind) in zip(ys, rows):
        c = COL[kind]
        ax.plot([0, 1], [y + 0.16, y + 0.16], lw=0, zorder=0)
        if wci: ax.plot(wci, [y + 0.16, y + 0.16], color=c, lw=1.0, solid_capstyle="butt", alpha=0.85)
        if rci: ax.plot(rci, [y - 0.16, y - 0.16], color=c, lw=1.0, solid_capstyle="butt", alpha=0.85)
        ax.plot([w], [y + 0.16], MK["window"], color=c, ms=4.4, mec="white", mew=0.5, zorder=3)
        ax.plot([r], [y - 0.16], MK["residue"], color=c, ms=4.2, mec="white", mew=0.5, zorder=3)
    ax.set_yticks(list(ys))
    if ax is axes[0]:
        ax.set_yticklabels([r[0] for r in rows])
    else:
        # with sharey, an empty label list would clear the formatter for both
        ax.tick_params(labelleft=False)
    ax.set_xlim(0, 1.02); ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("Median pairwise Jaccard index of the selected set")
    ax.set_title(title, fontsize=8.5, pad=16)
    ax.grid(axis="x", lw=0.35, color="#cccccc", zorder=0)
    ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)

handles = [Line2D([], [], marker="o", color="#555555", lw=0, ms=4.4, label="windows"),
           Line2D([], [], marker="s", color="#555555", lw=0, ms=4.2, label="residues covered"),
           Line2D([], [], color=COL["analyst"], lw=2.2, label="analyst choice"),
           Line2D([], [], color=COL["data"], lw=2.2, label="input data"),
           Line2D([], [], color=COL["model"], lw=2.2, label="model size")]
fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, fontsize=7.4,
           bbox_to_anchor=(0.5, 1.005), handlelength=1.6, columnspacing=1.4)
fig.text(0.5, 0.005, "Bars show 95 percent intervals from resampling input sequences. "
         "Analyst axes compare chosen levels exhaustively and have no resampling unit.",
         ha="center", fontsize=6.6, color="#444444")
fig.tight_layout(rect=[0, 0.045, 1, 0.90])
fig.savefig("Figure1_decomposition.pdf"); fig.savefig("Figure1_decomposition.png", dpi=600)
print("Figure 1 written")
