# ATL-12: figures of the receptor paper (plot-only; reads the atl-11 export and atl-05 tables). 183 mm width, 5-7 pt.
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
M3=rd("f3_map.csv"); NN=M3[M3.gene=="GLP1R"].groupby("ds").n.sum().to_dict()
C4=rd("f4_controls.csv"); NC=C4[C4.level=="compartment"].groupby("dataset").n.sum().to_dict()
S4=rd("f4_species_targets.csv"); NJ=S4[(S4.gene=="GLP1R")&(S4["filter"]=="class-relative")].groupby("species").n.sum().to_dict()
