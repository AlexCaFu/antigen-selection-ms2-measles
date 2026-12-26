import json, statistics as st, itertools
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({"font.family":"Liberation Sans","font.size":9,"axes.linewidth":0.8,"savefig.dpi":600})
D=json.load(open("/mnt/user-data/uploads/A SARAMPION/ms2_measles_pilot/results/figure_inputs.json"))

# Figure 3: threshold moves the size of the selected set
fig,axes=plt.subplots(1,2,figsize=(6.8,3.0))
for ax,prot,title,nw in zip(axes,("H","F"),("Haemagglutinin","Fusion protein"),
                            (D["classI"]["H"]["n_windows"],D["classI"]["F"]["n_windows"])):
    for arm,col,mk,lab in (("classI","#1f4e79","o","Class I, NetMHCpan-4.1"),
                           ("classII","#2e75b6","s","Class II, NetMHCIIpan-4.3")):
        d=D[arm][prot]["thr_sizes"]
        xs=sorted(float(k) for k in d); ys=[d[str(x) if str(x) in d else f"{x}"] for x in xs]
        ax.plot(xs,ys,mk+"-",color=col,ms=4.4,lw=1.1,label=lab)
    ax.set_xscale("log"); ax.set_xticks([0.5,1,2,10,20]); ax.set_xticklabels(["0.5","1","2","10","20"])
    ax.set_xlabel("Percentile rank cutoff (%)"); ax.set_title(title,loc="left",fontsize=9.5,fontweight="bold")
    ax.grid(lw=.4,alpha=.35); ax.set_axisbelow(True)
    for s in ("top","right"): ax.spines[s].set_visible(False)
axes[0].set_ylabel("Windows selected")
axes[0].legend(frameon=False,fontsize=7.6,loc="upper left")
fig.suptitle("The threshold sets how much is selected, independently of what is selected",
             x=0.005,ha="left",fontweight="bold",fontsize=10)
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig("Figure3_threshold.pdf"); fig.savefig("Figure3_threshold.png")
print("fig3 written")

# Figure 4: ESM-2 selected windows move with checkpoint size
E=json.load(open("/home/claude/esm_arm/esm_scores.json"))
ORDER=["esm2_t6_8M_UR50D","esm2_t12_35M_UR50D","esm2_t30_150M_UR50D","esm2_t33_650M_UR50D"]
SHORT=["ESM-2 8M","ESM-2 35M","ESM-2 150M","ESM-2 650M"]
def jac(a,b):
    a,b=set(a),set(b); return len(a&b)/len(a|b) if (a|b) else 1.0
fig,axes=plt.subplots(2,1,figsize=(7.0,3.8))
for ax,prot,title in zip(axes,("H","F"),("Haemagglutinin, 609 windows","Fusion protein, 542 windows")):
    sels=[]
    for rp in ORDER:
        x=E[f"{rp}|{prot}"]["per_residue_full33"]
        w=np.array([np.mean(x[j:j+9]) for j in range(len(x)-8)])
        cut=np.sort(w)[-20]
        sels.append(np.where(w>=cut)[0]+1)
    for i,(s,lab) in enumerate(zip(sels,SHORT)):
        ax.vlines(s,i-0.34,i+0.34,color="#2e7d32",lw=1.4)
    ax.set_yticks(range(4)); ax.set_yticklabels(SHORT); ax.invert_yaxis()
    ax.set_xlim(0,len(E[f'{ORDER[0]}|{prot}']["per_residue_full33"]))
    ax.set_title(title,loc="left",fontsize=9,fontweight="bold")
    for s_ in ("top","right","left"): ax.spines[s_].set_visible(False)
    ax.tick_params(axis="y",length=0)
    mj=[jac(sels[a],sels[b]) for a,b in itertools.combinations(range(4),2)]
    ax.set_title(title+f"   (median pairwise Jaccard {st.median(mj):.4f})",loc="left",fontsize=9,fontweight="bold")
axes[1].set_xlabel("Residue position of the selected window start")
fig.suptitle("The same model family at four sizes selects different peptides",
             x=0.005,ha="left",fontweight="bold",fontsize=10)
fig.tight_layout(rect=[0,0,1,0.92]); fig.savefig("Figure4_esm_modelsize.pdf"); fig.savefig("Figure4_esm_modelsize.png")
print("fig4 written")
