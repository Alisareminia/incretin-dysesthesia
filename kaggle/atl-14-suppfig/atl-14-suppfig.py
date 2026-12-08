# ATL-14: Supplemental Figure S1 of the receptor paper (plot-only; reads atl-13-harmonized tables). 183 mm width, 5-7 pt.
import glob, os, sys, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, Circle, Polygon, FancyArrowPatch, Rectangle, PathPatch, Wedge, Arc
from matplotlib.path import Path
from matplotlib.lines import Line2D
from scipy import stats
def find(name):
    for root in ["/kaggle/input", os.environ.get("FIGDATA", ".")]:
        h=sorted(glob.glob(f"{root}/**/{name}",recursive=True))
        if h: return h[0]
    raise FileNotFoundError(name)
rd=lambda n: pd.read_csv(find(n))
def rdall(name):
    fs=[]
    for root in ["/kaggle/input", os.environ.get("FIGDATA", ".")]: fs+=sorted(glob.glob(f"{root}/**/{name}",recursive=True))
    return pd.concat([pd.read_csv(f) for f in fs],ignore_index=True).drop_duplicates()
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","Arial","DejaVu Sans"],"font.size":6.2,"axes.labelsize":6.2,
 "xtick.labelsize":5.7,"ytick.labelsize":5.7,"axes.linewidth":0.5,"xtick.major.width":0.5,"ytick.major.width":0.5,"xtick.major.size":2.2,"ytick.major.size":2.2,
 "xtick.minor.width":0.35,"ytick.minor.width":0.35,"axes.spines.top":False,"axes.spines.right":False,"legend.fontsize":5.5,"legend.frameon":False,
 "pdf.fonttype":42,"savefig.dpi":300,"axes.edgecolor":"#3a3936","xtick.color":"#3a3936","ytick.color":"#3a3936","axes.labelcolor":"#1c1b19",
 "hatch.linewidth":0.35,"axes.titlesize":6.4,"axes.titleweight":"bold","axes.titlelocation":"left","axes.titlepad":3})
MM=1/25.4; INK,INK2,MUTED,GRID="#1c1b19","#55534d","#a3a099","#ebe9e3"
RED,BLUE,TEAL,GOLD,GREY,SAND,NAVY="#D6492F","#3C5488","#00897B","#C9932B","#C4BFB3","#EFE8DA","#26365F"
PAPER="#f7f5ef"; XC="#8c877c"; RC={"GLP1R":RED,"GIPR":GOLD,"GCGR":TEAL,"CALCR":NAVY}
SPC={"human":"#1c1b19","macaque":"#6b5b95","mouse":"#7f9aa3","guinea pig":"#b08d57"}
T4=["GLP1R","GIPR","GCGR","CALCR"]
RNG=np.random.default_rng(7)
def letter(fig,s,x,y,title=None):
    W,H=fig.get_figwidth(),fig.get_figheight()
    fig.text(x*MM/W,1-y*MM/H,s,fontsize=8.5,fontweight="bold",va="top",ha="left")
    if title: fig.text((x+4.2)*MM/W,1-(y+0.55)*MM/H,title,fontsize=6.6,fontweight="bold",va="top",ha="left",color=INK2)
def ax_mm(fig,x,y,w,h,**kw):
    W,H=fig.get_figwidth()/MM,fig.get_figheight()/MM; return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H],**kw)
def canvas(fig,H):
    a=ax_mm(fig,0,0,183,H); a.set_xlim(0,183); a.set_ylim(H,0); a.axis("off"); a.set_zorder(-5); return a
def save(fig,name):
    for ext in ["png","pdf"]: fig.savefig(f"{name}.{ext}",bbox_inches="tight",pad_inches=0.03)
    fig.savefig(f"{name}.tiff",dpi=600,bbox_inches="tight",pad_inches=0.03,pil_kwargs={"compression":"tiff_lzw"}); plt.close(fig); print("saved",name)
def cp(k,n):  # Clopper-Pearson 95% interval
    lo=0.0 if k==0 else stats.beta.ppf(0.025,k,n-k+1); hi=1.0 if k==n else stats.beta.ppf(0.975,k+1,n-k); return lo,hi
def clean(ax,left=True):
    ax.grid(axis="x" if not left else "y",color=GRID,lw=0.45); ax.set_axisbelow(True)
fmt=lambda v:f"{int(v):,}"
def tag(a,x,y,lines,ha="center",w=None):
    """dataset tag: rounded white label with bold first line"""
    n=len(lines); h=2.55*n+1.6; w=w or max(len(t) for t,_ in lines)*1.02+3
    x0={"center":x-w/2,"left":x,"right":x-w}[ha]
    a.add_patch(FancyBboxPatch((x0,y),w,h,boxstyle="round,pad=0,rounding_size=1.1",fc="white",ec="#cfc9bc",lw=0.45,zorder=6))
    for i,(t,b) in enumerate(lines):
        a.text(x0+w/2,y+1.85+2.55*i,t,ha="center",va="center",fontsize=5.0,color=INK if b else INK2,fontweight="bold" if b else "normal",zorder=7)
def leader(a,xy,xyt,t,ha="left",fs=4.8,col=INK2):
    a.annotate(t,xy=xy,xytext=xyt,fontsize=fs,color=col,ha=ha,va="center",zorder=9,
               arrowprops=dict(arrowstyle="-",lw=0.35,color="#8c877c",shrinkA=0.5,shrinkB=0.3))
def stipple(a,patch,n,box,col,s=0.25,alpha=1,z=2):
    x0,x1,y0,y1=box; xs=RNG.uniform(x0,x1,n); ys=RNG.uniform(y0,y1,n)
    sc=a.scatter(xs,ys,s=s,c=col,lw=0,alpha=alpha,zorder=z); sc.set_clip_path(patch); return sc
def bez(p0,p1,p2,p3,n=40):
    t=np.linspace(0,1,n)[:,None]; P=[np.array(p) for p in (p0,p1,p2,p3)]
    return (1-t)**3*P[0]+3*(1-t)**2*t*P[1]+3*(1-t)*t**2*P[2]+t**3*P[3]
def soma(a,x,y,r,col,glia=True,z=5):
    if glia:
        k=max(6,int(r*4.2))
        for th in np.linspace(0,2*np.pi,k,endpoint=False)+RNG.uniform(0,0.5):
            a.add_patch(Ellipse((x+(r+0.42)*np.cos(th),y+(r+0.42)*np.sin(th)),0.75,0.42,angle=np.degrees(th)+90,fc="#b9ad95",ec="none",zorder=z-1))
    c=Circle((x,y),r,fc=col,ec="white",lw=0.35,zorder=z); a.add_patch(c)
    n=int(14*r*r); th=RNG.uniform(0,2*np.pi,n); rr=r*np.sqrt(RNG.uniform(0.3,0.95,n))   # Nissl substance
    a.scatter(x+rr*np.cos(th),y+rr*np.sin(th),s=0.18,c="black",alpha=0.16,lw=0,zorder=z+0.05).set_clip_path(c)
    a.add_patch(Circle((x,y),0.4*r,fc="white",alpha=0.28,ec="none",zorder=z+0.1))
    a.add_patch(Circle((x+0.08*r,y-0.06*r),0.12*r,fc=INK,alpha=0.4,ec="none",zorder=z+0.2))
def myelin_fibre(a,pts,col,lw=0.6,seg=2.2,gap=0.55,width=0.9,z=4):
    a.plot(pts[:,0],pts[:,1],color=col,lw=lw,zorder=z,solid_capstyle="round")
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))]; s=0.6
    while s+seg<d[-1]:
        i0=np.searchsorted(d,s); i1=np.searchsorted(d,s+seg); q=pts[i0:i1+1]
        if len(q)>1: a.plot(q[:,0],q[:,1],color=col,lw=width*2.4,alpha=0.28,zorder=z-0.1,solid_capstyle="round")
        s+=seg+gap
# ======================================================================= Supplemental Figure S1: harmonized DRG neuron atlas
NULLG="ALB APOA1 APOC3 FGA FGB SERPINC1 CYP2E1 HP AHSG SFTPC SFTPB SFTPA1 SFTPA2 MYH6 MYH7 NPPA NPPB MYL7 ACTA1 MYH1 MYH2 CKM MYLPF INS GCG PRSS1 CPA1 CELA3A CTRB1 PNLIP TG TPO PRL GH1 LHB UMOD SLC34A1 NPHS1 NPHS2 GKN1 GKN2 LIPF PGA3 PRM1 PRM2 STATH HTN3 CSN2 LALBA KLK3".split()
ROWS=[("Harmonized human Jung_2023","Human, GSE201586","snRNA-seq; also in main analysis","human"),
      ("Harmonized human Nguyen_2021","Human, GSE168243","snRNA-seq; also in main analysis","human"),
      ("Harmonized human Tavares-Ferreira_2022","Human, spatial","Visium barcodes; new","human"),
      ("Harmonized C. Macaque DRG","Cynomolgus macaque","snRNA-seq","macaque"),
      ("Harmonized R. Macaque DRG","Rhesus macaque","SMRT-seq / STRT-seq","macaque"),
      ("Harmonized Mouse DRG","Mouse","17 studies","mouse"),
      ("Harmonized Guinea pig DRG","Guinea pig","snRNA-seq","guinea pig"),
      ("Harmonized Rat DRG","Rat","GEXSCOPE","mouse")]
def figS1():
    C=pd.read_csv(find("atlas_calls.csv"),keep_default_na=False,na_values=[""]); E=pd.read_csv(find("atlas_enrichment.csv"),keep_default_na=False,na_values=["","nan","NaN"]); PS=rd("atlas_persample_nociceptor.csv")
    cc=C[C.level=="compartment"]
    # null genes used per dataset (same rule as atl-05: drop null genes detected in >10% of any compartment)
    used={ds:[g for g in NULLG if g in set(t.gene) and t[t.gene==g].raw.max()<=0.10] for ds,t in cc[cc.cls=="null"].groupby("dataset")}
    H=160; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H); nR=len(ROWS); yy=np.arange(nR)
    # ---------------- a composition
    letter(fig,"a",0,0,"Atlas neurons by dataset and compartment")
    ax=ax_mm(fig,33,9,30,58); CMP=[("nociceptor",RED),("other neuron",BLUE),("TRPM8 neuron",GOLD)]
    for i,(ds,lab,sub,_) in enumerate(ROWS):
        t=cc[(cc.dataset==ds)&(cc.gene=="GLP1R")].set_index("group").n; tot=t.sum(); x0=0
        for cmp,col in CMP:
            v=t.get(cmp,0)/tot*100; ax.barh(i,v,left=x0,height=0.62,color=col,alpha=0.85 if cmp=="nociceptor" else 0.6,lw=0); x0+=v
        ax.text(105,i,fmt(tot),va="center",ha="left",fontsize=5.0,color=INK2)
        if "spatial" in lab: ax.add_patch(Rectangle((-0.8,i-0.40),101.6,0.80,fill=False,ec=INK,lw=0.6,ls=(0,(2,1.2)),clip_on=False))
    ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(nR-0.5,-0.5); ax.set_xlim(0,100); ax.set_xticks([0,50,100]); ax.set_xlabel("Neurons (%)")
    for i,(ds,lab,sub,_) in enumerate(ROWS):
        ax.text(-3,i-0.13,lab,ha="right",va="center",fontsize=5.4,fontweight="bold" if i<3 else "normal",color=INK,transform=ax.transData,clip_on=False)
        ax.text(-3,i+0.25,sub,ha="right",va="center",fontsize=4.5,color=INK2,clip_on=False)
    ax.text(105,-0.8,"n",fontsize=5,color=INK2,ha="left",clip_on=False)
    ax.legend(handles=[Rectangle((0,0),1,1,fc=c,alpha=0.85 if k=="nociceptor" else 0.6) for k,c in CMP],labels=["Nociceptor","Other neuron","TRPM8 neuron"],
              loc="upper left",bbox_to_anchor=(-0.95,-0.13),ncol=3,handlelength=0.9,columnspacing=0.8,fontsize=5)
    ax.axhline(2.5,color=MUTED,lw=0.4,ls=":",xmin=-1.1,clip_on=False)
    # ---------------- b detection in nociceptors
    letter(fig,"b",74,0,"Detection in nociceptors against the off-target panel")
    W=24; gap=3.6
    for j,g in enumerate(T4):
        a2=ax_mm(fig,79+j*(W+gap),9,W,58)
        for i,(ds,lab,sub,_) in enumerate(ROWS):
            t=cc[(cc.dataset==ds)&(cc.group=="nociceptor")].set_index("gene")
            nv=100*t.loc[[x for x in used[ds] if x in t.index],"adj"].values
            a2.scatter(np.sqrt(nv),i+RNG.uniform(-0.22,0.22,len(nv)),s=1.6,c=GREY,lw=0,zorder=2)
            p95=100*t.null_p95.iloc[0]; a2.plot([np.sqrt(p95)]*2,[i-0.34,i+0.34],color=INK,lw=0.9,zorder=3)
            r=t.loc[g]; v=100*r.adj; call=bool(r.call)
            a2.scatter([np.sqrt(v)],[i],s=13,marker="o",fc=RC[g] if call else "white",ec=RC[g],lw=0.8,zorder=4)
            a2.text(0.985,1-(i+0.5)/nR,f"{int(r.det)}/{fmt(r.n)}",transform=a2.transAxes,fontsize=4.3,va="center",ha="right",color=RC[g] if call else INK2,bbox=dict(fc="white",ec="none",pad=0.4),zorder=6)
        tk=[0,0.5,2,5,10]; a2.set_xticks(np.sqrt(tk)); a2.set_xticklabels([f"{x:g}" for x in tk]); a2.set_xlim(0,np.sqrt(19))
        a2.set_ylim(nR-0.5,-0.5); a2.set_yticks(yy); a2.set_yticklabels([]); a2.axhline(2.5,color=MUTED,lw=0.4,ls=":")
        a2.grid(axis="x",color=GRID,lw=0.45); a2.set_axisbelow(True)
        a2.set_title(g,color=RC[g],fontstyle="italic",loc="center",fontsize=6.4)
        if j==1: a2.set_xlabel("Depth-adjusted detection (%, square-root scale)",x=1.07)
    hs_=[Line2D([],[],marker="o",ls="",mfc=INK2,mec=INK2,ms=3.5),Line2D([],[],marker="o",ls="",mfc="white",mec=INK2,ms=3.5),
         Line2D([],[],marker="|",ls="",color=INK,ms=5,mew=0.9),Line2D([],[],marker="o",ls="",color=GREY,ms=1.8)]
    fig.legend(handles=hs_,labels=["Called (above threshold and \u226510 detecting cells)","Not called","Threshold: 95th percentile of off-target genes","Off-target genes"],
               loc="upper left",bbox_to_anchor=(79*MM/fig.get_figwidth(),1-74*MM/fig.get_figheight()),ncol=2,handletextpad=0.3,columnspacing=1.2,fontsize=4.9)
    # ---------------- c enrichment
    letter(fig,"c",0,86,"Nociceptor enrichment versus other neurons")
    for j,g in enumerate(T4):
        a3=ax_mm(fig,33+j*(26+3.5),95,26,52)
        for i,(ds,lab,sub,_) in enumerate(ROWS):
            t=E[E.dataset==ds].set_index("gene"); nv=t.loc[[x for x in used[ds] if x in t.index],"OR"].dropna().values
            a3.scatter(np.log10(np.clip(nv,0.01,100)),i+RNG.uniform(-0.22,0.22,len(nv)),s=1.6,c=GREY,lw=0,zorder=2)
            p=t.null_or_p95.iloc[0]
            if np.isfinite(p): a3.plot([np.log10(p)]*2,[i-0.34,i+0.34],color=INK,lw=0.9,zorder=3)
            o=t.loc[g,"OR"]; en=bool(t.loc[g,"enriched"])
            if np.isfinite(o): a3.scatter([np.log10(np.clip(o,0.01,100))],[i],s=13,fc=RC[g] if en else "white",ec=RC[g],lw=0.8,zorder=4)
            else: a3.text(-1.9,i,"n.e.",fontsize=4.4,color=MUTED,va="center")
        a3.axvline(0,color=MUTED,lw=0.5,zorder=1); a3.set_xlim(-2,2); a3.set_xticks([-1,0,1]); a3.set_xticklabels(["0.1","1","10"]); a3.set_xticks([-2,2],minor=True)
        a3.set_ylim(nR-0.5,-0.5); a3.set_yticks(yy); a3.set_yticklabels([lab for _,lab,_,_ in ROWS] if j==0 else [],fontsize=5); a3.axhline(2.5,color=MUTED,lw=0.4,ls=":")
        a3.grid(axis="x",color=GRID,lw=0.45); a3.set_axisbelow(True); a3.set_title(g,color=RC[g],fontstyle="italic",loc="center",fontsize=6.4)
        if j==1: a3.set_xlabel("Odds ratio, nociceptor vs other neuron (depth-adjusted)",x=1.08)
    # ---------------- d per-sample GCGR / GLP1R, human
    letter(fig,"d",150,86,"Human samples")
    a4=ax_mm(fig,158,97,23,50)
    hs=[("Harmonized human Jung_2023","GSE201586"),("Harmonized human Nguyen_2021","GSE168243"),("Harmonized human Tavares-Ferreira_2022","Spatial")]
    k=0; yl=[]; ylab=[]
    for ds,nm in hs:
        t=PS[(PS.dataset==ds)]
        for smp,u in t.groupby("sample",sort=False):
            gc=u[u.gene=="GCGR"].iloc[0]; gl=u[u.gene=="GLP1R"].iloc[0]
            a4.plot([np.sqrt(100*gc.null_p95)]*2,[k-0.38,k+0.38],color=INK,lw=0.8,zorder=3)
            a4.scatter([np.sqrt(100*gl.adj)],[k],s=8,marker="D",fc="white" if not gl.above else RC["GLP1R"],ec=RC["GLP1R"],lw=0.6,zorder=4)
            a4.scatter([np.sqrt(100*gc.adj)],[k],s=9,fc=RC["GCGR"] if gc.above else "white",ec=RC["GCGR"],lw=0.7,zorder=5)
            ylab.append(f"{int(gc.n)}"); k+=1
        a4.axhline(k-0.5,color=MUTED,lw=0.4,ls=":"); yl.append((k,nm))
    st=0
    for kk,nm in yl: a4.text(np.sqrt(22),(st+kk-1)/2,nm,rotation=270,va="center",ha="center",fontsize=4.8,color=INK2,clip_on=False); st=kk
    a4.set_ylim(k-0.5,-0.5); a4.set_yticks(range(k)); a4.set_yticklabels(ylab,fontsize=4.3); a4.set_ylabel("Nociceptors per sample",fontsize=5.2,labelpad=1)
    tk=[0,1,5,15]; a4.set_xticks(np.sqrt(tk)); a4.set_xticklabels([f"{x:g}" for x in tk]); a4.set_xlim(0,np.sqrt(20)); a4.set_xlabel("Detection (%)")
    a4.grid(axis="x",color=GRID,lw=0.45); a4.set_axisbelow(True)
    a4.legend(handles=[Line2D([],[],marker="o",ls="",mfc=RC["GCGR"],mec=RC["GCGR"],ms=3.2),Line2D([],[],marker="D",ls="",mfc="white",mec=RC["GLP1R"],ms=2.8)],
              labels=["GCGR","GLP1R"],loc="lower center",bbox_to_anchor=(0.45,1.0),ncol=2,handletextpad=0.1,columnspacing=0.6,fontsize=5,prop={"style":"italic","size":5})
    save(fig,"FigS1")
figS1()
