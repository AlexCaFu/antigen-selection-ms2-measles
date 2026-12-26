import json, statistics as st
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({"font.family":"Liberation Sans","font.size":9,"axes.linewidth":0.8,"savefig.dpi":600})
D=json.load(open("/mnt/user-data/uploads/A SARAMPION/ms2_measles_pilot/results/figure_inputs.json"))
C=D["conservation"]
fig,axes=plt.subplots(1,2,figsize=(7.2,3.4),sharey=True)
for ax,prot,title in zip(axes,("H","F"),("Haemagglutinin","Fusion protein")):
    labs,vals,cols=[],[],[]
    for k in ("modal","shannon","relent","jsd","blosum"):
        labs.append({"modal":"Modal frequency","shannon":"Shannon entropy","relent":"Relative entropy",
                     "jsd":"Jensen-Shannon","blosum":"BLOSUM"}[k])
        vals.append(C[prot]["w9"][k]); cols.append("#8c8c8c")
    labs += ["NetMHCpan-4.1, raw score","NetMHCpan-4.1, percentile",
             "NetMHCIIpan-4.3, raw score","NetMHCIIpan-4.3, percentile","ESM-2, all four sizes"]
    vals += [D["classI"][prot]["distinct_raw_median"], D["classI"][prot]["distinct_pct_median"],
             D["classII"][prot]["distinct_raw_median"], D["classII"][prot]["distinct_pct_median"], 1.0]
    cols += ["#1f4e79","#1f4e79","#2e75b6","#2e75b6","#2e7d32"]
    y=np.arange(len(labs))
    ax.barh(y,vals,color=cols,height=.66)
    ax.set_yticks(y); ax.set_yticklabels(labs); ax.invert_yaxis()
    ax.set_xlim(0,1.04); ax.set_xlabel("Fraction of windows with a distinct score")
    ax.set_title(title,loc="left",fontsize=9.5,fontweight="bold")
    ax.grid(axis="x",lw=.4,alpha=.35); ax.set_axisbelow(True)
    for s in ("top","right"): ax.spines[s].set_visible(False)
    for yi,v in zip(y,vals): ax.text(v+0.015,yi,f"{v:.3f}",va="center",fontsize=7.4)
fig.suptitle("Score degeneracy: conservation scores, learned predictors, and a protein language model",
             x=0.005,ha="left",fontweight="bold",fontsize=10)
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig("Figure2_degeneracy.pdf"); fig.savefig("Figure2_degeneracy.png")
print("fig2 written")
