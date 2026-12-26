import json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Liberation Sans","font.size":9,"axes.linewidth":0.8,"savefig.dpi":600})
L=json.load(open("leak_positions.json"))
COL={"el_pos":"#b22222","ba":"#1f4e79","el_dec":"#999999"}
LAB={"el_pos":"Eluted-ligand positive","ba":"Binding-affinity row","el_dec":"Eluted-ligand decoy"}
fig,axes=plt.subplots(2,1,figsize=(7.0,2.9))
for ax,prot,title in zip(axes,("H","F"),("Haemagglutinin","Fusion protein")):
    d=L[prot]; n=d["n_windows"]; hits=d["hits"]
    ax.hlines(0,1,n,color="#dddddd",lw=5,zorder=1)
    for k in ("el_dec","ba","el_pos"):
        xs=[p for p,c in hits if c==k]
        if xs: ax.vlines(xs,-0.42,0.42,color=COL[k],lw=1.5,zorder=3,label=LAB[k] if prot=="H" else None)
    frac=len(hits)/n
    ax.set_title(f"{title}: {len(hits)} of {n} windows present verbatim in the training data ({frac:.4f})",
                 loc="left",fontsize=9,fontweight="bold")
    ax.set_xlim(0,n+1); ax.set_ylim(-1,1); ax.set_yticks([])
    for s in ("top","right","left"): ax.spines[s].set_visible(False)
axes[0].legend(frameon=False,fontsize=7.4,ncol=3,loc="lower left",bbox_to_anchor=(0,0.62))
axes[1].set_xlabel("Residue position of the window start")
fig.suptitle("Overlap between the measles glycoproteins and the NetMHCpan-4.1 training data",
             x=0.005,ha="left",fontweight="bold",fontsize=10)
fig.tight_layout(rect=[0,0,1,0.9]); fig.savefig("Figure5_leakage.pdf"); fig.savefig("Figure5_leakage.png")
print("fig5 written")
