# NPD-20: figure for the short communication (presentation only; reads npd-18 and npd-19 outputs).
import glob, os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
def find(name):
    for root in ["/kaggle/input", os.environ.get("FIGDATA", ".")]:
        h=sorted(glob.glob(f"{root}/**/{name}", recursive=True))
        if h: return h[0]
    raise FileNotFoundError(name)
D=pd.read_csv(find("detectability_panel.csv")); T=pd.read_csv(find("islet_thinned_detection.csv"))
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","Arial","DejaVu Sans"],"font.size":7,"axes.labelsize":7,
 "xtick.labelsize":6.3,"ytick.labelsize":6.3,"axes.linewidth":0.55,"xtick.major.width":0.55,"ytick.major.width":0.55,"xtick.major.size":2.4,"ytick.major.size":2.4,
 "axes.spines.top":False,"axes.spines.right":False,"legend.fontsize":6.0,"legend.frameon":False,"pdf.fonttype":42,"savefig.dpi":300,
 "axes.edgecolor":"#3a3936","xtick.color":"#3a3936","ytick.color":"#3a3936","axes.labelcolor":"#1c1b19"})
MM=1/25.4; INK,INK2,MUTED,GRID="#1c1b19","#5a5852","#a3a099","#ecebe6"
RED,BLUE,TEAL,GOLD,GREY="#E0482A","#3D4F8F","#14907F","#C9932B","#C4BFB3"
PAPER="#f8f6f0"; XC="#8c877c"
NEG=["ALB","SFTPC","MYH6","TG","PRL","GCG","INS"]
GPCR=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
SETS=[("GSE168243","GSE168243\nsnRNA-seq","nociceptors"),("GSE201586","GSE201586\nsnRNA-seq","nociceptors"),("GSE310000","GSE310000\nsnRNA-seq","nociceptors"),
      ("GSE249746 deep single-soma","GSE249746\ndeep single-soma","SCN10A/PRDM12-positive neurons")]
def letter(ax,s,x,y): ax.text(x,y,s,transform=ax.transAxes,fontsize=9.5,fontweight="bold",va="bottom",ha="left")
def title(ax,s,x,y): ax.text(x,y,s,transform=ax.transAxes,fontsize=7.0,fontweight="bold",va="bottom",ha="left",color=INK)
FLOOR=0.01  # % shown for zero detection on the log axis
fig=plt.figure(figsize=(183*MM,92*MM))
# ---------- a: GLP1R vs off-target background and known low-abundance GPCRs, nociceptors
ax=fig.add_axes([0.13,0.15,0.38,0.70]); letter(ax,"a",-0.28,1.04); title(ax,"Nociceptors: detection per nucleus vs background and known receptors",-0.21,1.04)
for i,(ds,lab,grp) in enumerate(SETS):
    y=len(SETS)-1-i; t=D[(D.dataset==ds)&(D.group==grp)].set_index("gene")
    neg=100*t.loc[[g for g in NEG if g in t.index and g not in ("INS","GCG")],"frac1"]; pos=100*t.loc[[g for g in GPCR if g in t.index],"frac1"]
    ax.axhspan(y-0.46,y+0.46,xmin=0,xmax=1,color=PAPER if i%2==0 else "white",zorder=0,lw=0)
    nz=neg[neg>0]; ax.fill_betweenx([y-0.34,y+0.34],nz.min(),nz.max(),color=GREY,alpha=0.30,lw=0,zorder=1)
    for xv in (nz.min(),nz.max()): ax.plot([xv,xv],[y-0.34,y+0.34],color=GREY,lw=0.6,zorder=1)
    ax.scatter(np.where(neg.values>0,neg.values,FLOOR),np.full(len(neg),y)+np.linspace(-0.3,0.3,len(neg)),s=14,marker="x",color=XC,lw=0.75,zorder=2)
    ax.scatter(np.where(pos.values>0,pos.values,FLOOR),np.full(len(pos),y)+np.linspace(-0.18,0.18,len(pos)),s=10,color=BLUE,alpha=0.9,edgecolor="white",lw=0.3,zorder=3)
    for g,c,dy,mk in [("GIPR",GOLD,-0.25,"D"),("GCGR",TEAL,0.25,"D"),("GLP1R",RED,0.0,"o")]:
        v=max(100*t.loc[g,"frac1"],FLOOR)
        if g=="GLP1R":
            ax.scatter([v],[y+dy],s=130,color=c,alpha=0.16,lw=0,zorder=4)
            ax.text(v,y-0.30,f"{100*t.loc[g,'frac1']:.2f}%",ha="center",va="center",fontsize=4.9,color="white",fontweight="bold",zorder=8,
                    bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.5",fc=c,ec="none"))
        ax.scatter([v],[y+dy],s=40 if g=="GLP1R" else 18,marker=mk,color=c,edgecolor="white",lw=0.8,zorder=5)
    unit=("neurons","reads") if "soma" in ds else ("nuclei","UMI")
    ax.text(1.02,y,f"{int(t['n'].iloc[0]):,} {unit[0]}\n{int(t['median_umi'].iloc[0]):,} {unit[1]}",transform=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData),fontsize=5.4,color=INK2,va="center")
ax.set_yticks(range(len(SETS))); ax.set_yticklabels([s[1] for s in SETS][::-1],fontsize=6.2); ax.set_ylim(-0.6,len(SETS)-0.4)
ax.set_xscale("log"); ax.set_xlim(0.007,120); ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0","0.1","1","10","100"]); ax.axvline(0.03,color=MUTED,lw=0.5,ls=(0,(1,2)))
ax.set_xlabel("Nuclei or neurons with ≥1 transcript (%, log)"); ax.grid(axis="x",color=GRID,lw=0.5); ax.set_axisbelow(True); ax.spines["left"].set_visible(False); ax.tick_params(axis="y",length=0)
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=RED,ms=5,mec="white",label="GLP1R"),Line2D([],[],marker="D",ls="",color=GOLD,ms=3.5,label="GIPR"),Line2D([],[],marker="D",ls="",color=TEAL,ms=3.5,label="GCGR"),
                   Line2D([],[],marker="o",ls="",color=BLUE,ms=3,label="16 low-abundance GPCRs\nknown in DRG"),Line2D([],[],marker="x",ls="",color=XC,ms=4,label="off-target genes\n(ALB, SFTPC, MYH6, TG, PRL)")],
          loc="upper center",bbox_to_anchor=(0.5,-0.15),ncol=5,fontsize=5.4,handletextpad=0.3,columnspacing=0.9)
# ---------- b: positive control at matched depth
ax=fig.add_axes([0.72,0.53,0.27,0.32]); letter(ax,"b",-0.36,1.08); title(ax,"Positive control: human islet nuclei",-0.28,1.08)
depths=[("native","native"),("GSE168243","3,923"),("GSE201586","3,491"),("GSE310000","2,063")]
x=np.arange(len(depths))
for ct,c,mk in [("beta",RED,"o"),("SC_beta","#F08A73","s"),("alpha",GREY,"^")]:
    v=[100*T[(T.cell_type==ct)&(T.depth_of==d)&(T.gene=="GLP1R")]["mean"].iloc[0] for d,_ in depths]
    ax.plot(x,np.maximum(v,FLOOR),marker=mk,color=c,lw=1.2,ms=4.0,mec="white",mew=0.7,label={"beta":"adult β cells","SC_beta":"stem-cell β cells","alpha":"adult α cells"}[ct])
dr=[100*D[(D.dataset==d)&(D.group=="nociceptors")&(D.gene=="GLP1R")]["frac1"].iloc[0] for d,_ in depths[1:]]
bv=[100*T[(T.cell_type=="beta")&(T.depth_of==d)&(T.gene=="GLP1R")]["mean"].iloc[0] for d,_ in depths[1:]]
ax.fill_between(x[1:],dr,bv,color=RED,alpha=0.08,lw=0,zorder=0)
ax.scatter(x[1:],np.maximum(dr,FLOOR),marker="*",s=55,color=INK,edgecolor="white",lw=0.4,zorder=5,label="DRG nociceptors (same depth)")
ax.set_yscale("log"); ax.set_ylim(0.05,600); ax.set_yticks([0.1,1,10]); ax.set_yticklabels(["0.1","1","10"])
ax.set_xticks(x); ax.set_xticklabels([lab for _,lab in depths],fontsize=5.8); ax.set_xlabel("Thinned to UMI per nucleus",fontsize=6.3)
ax.set_ylabel("GLP1R detected (%)"); ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
ax.legend(loc="upper center",ncol=2,fontsize=5.0,handlelength=1.2,labelspacing=0.25,columnspacing=0.8,borderaxespad=0.1)
# ---------- c: depth artifact
ax=fig.add_axes([0.72,0.13,0.27,0.24]); letter(ax,"c",-0.36,1.08); title(ax,"Nociceptor excess incl. off-target genes",-0.28,1.08)
t=D[D.dataset=="GSE201586"].pivot_table(index="gene",columns="group",values="frac1")
genes=["GLP1R","GIPR","GCGR","ALB","SFTPC","TG"]; r=(t.loc[genes,"nociceptors"]/t.loc[genes,"other neurons"]).values
cols=[RED,GOLD,TEAL,GREY,GREY,GREY]
ax.bar(range(len(genes)),r,color=cols,width=0.62,edgecolor="white",lw=0.6); ax.axhline(1,color=MUTED,lw=0.6,ls=(0,(2,2)))
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes,fontsize=5.8,style="italic"); ax.set_ylabel("Nociceptor / other-neuron\ndetection ratio",fontsize=6.0)
for i,v in enumerate(r): ax.text(i,v+0.4,f"{v:.1f}",ha="center",fontsize=5.4,color=INK2)
ax.set_ylim(0,max(r)*1.25)
for ext in ["png","pdf"]: fig.savefig(f"FigDetect.{ext}",bbox_inches="tight")
fig.savefig("FigDetect.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"})
print("saved FigDetect")
