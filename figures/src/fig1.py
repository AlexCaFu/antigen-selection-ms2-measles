import json, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Liberation Sans","font.size":9,"axes.linewidth":0.8,
                     "xtick.direction":"out","ytick.direction":"out","savefig.dpi":600})
D=json.load(open("/mnt/user-data/uploads/A SARAMPION/ms2_measles_pilot/results/figure_inputs.json"))
def med(x): return st.median(x)
rows=[]
for lab,key,fn in [
 ("Input sequence sampling, class II","classII","sampling_jaccard"),
 ("Input sequence sampling, class I","classI","sampling_jaccard"),
 ("Percentile threshold, class I","classI","thr_jaccard"),
 ("Percentile threshold, class II","classII","thr_jaccard"),
 ("Aggregation rule, class I","classI","agg_jaccard"),
 ("Aggregation rule, class II","classII","agg_jaccard")]:
    rows.append((lab,[D[key]["H"][fn],D[key]["F"][fn]]))
rows.append(("ESM-2 model size",[[0.3333,0.4815,0.5385],[0.0811,0.1943,0.5385]]))
rows.append(("Conservation score choice (ref. 1)",[[D["ms1_between_score_tier_jaccard"]["H"]["w9"]],
                                                   [D["ms1_between_score_tier_jaccard"]["F"]["w9"]]]))
rows.sort(key=lambda r: -(med(r[1][0])+med(r[1][1]))/2)
fig,ax=plt.subplots(figsize=(6.6,3.5))
y=range(len(rows))
for i,(lab,(h,f)) in enumerate(rows):
    for vals,off,col,mk in ((h,0.16,"#1f4e79","o"),(f,-0.16,"#a33a00","s")):
        if len(vals)>1: ax.plot([min(vals),max(vals)],[i+off]*2,color=col,lw=1.0,alpha=.55,solid_capstyle="butt")
        ax.plot(med(vals),i+off,mk,color=col,ms=4.6,mec="white",mew=.6,zorder=3)
ax.set_yticks(list(y)); ax.set_yticklabels([r[0] for r in rows])
ax.invert_yaxis(); ax.set_xlim(-0.02,1.02)
ax.set_xlabel("Agreement of the selected window set (Jaccard index)")
ax.axvspan(-0.02,0.0,color="none")
ax.grid(axis="x",lw=.4,alpha=.35); ax.set_axisbelow(True)
for s in ("top","right"): ax.spines[s].set_visible(False)
h1,=ax.plot([],[],"o",color="#1f4e79",ms=4.6,label="Haemagglutinin")
h2,=ax.plot([],[],"s",color="#a33a00",ms=4.6,label="Fusion protein")
ax.legend(handles=[h1,h2],frameon=False,ncol=2,fontsize=8,loc="lower left",bbox_to_anchor=(0.0,1.01))
ax.set_title("Sources of variation in the selected peptide set",loc="left",fontweight="bold",fontsize=10,pad=18)
fig.tight_layout(); fig.savefig("Figure1_decomposition.pdf"); fig.savefig("Figure1_decomposition.png")
print("Figure 1 written. Rows, in plotted order:")
for lab,(h,f) in rows: print(f"   {lab:38s} H {med(h):.4f}  F {med(f):.4f}")
