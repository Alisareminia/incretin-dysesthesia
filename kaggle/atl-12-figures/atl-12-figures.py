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

# ======================================================================= Figure 1: design (detailed schematic)
def draw_skin(a,x0,y0,w,h):
    ep=13.5
    derm=Rectangle((x0,y0+ep-2.0),w,h-ep+2.0,fc="#f6ebe1",ec="none",zorder=1); a.add_patch(derm)
    for _ in range(46):  # collagen bundles
        sx=RNG.uniform(x0-4,x0+w); sy=RNG.uniform(y0+ep+1,y0+h-1); L=RNG.uniform(5,11); ang=RNG.uniform(-0.5,0.5)
        p=bez((sx,sy),(sx+L*0.33,sy+RNG.uniform(-1.6,1.6)),(sx+L*0.66,sy+RNG.uniform(-1.6,1.6)),(sx+L*np.cos(ang),sy+L*np.sin(ang)),20)
        ln,=a.plot(p[:,0],p[:,1],color="#e2ccb6",lw=RNG.uniform(0.35,0.8),alpha=0.9,zorder=1.2); ln.set_clip_path(derm)
    for _ in range(7):  # fibroblasts
        fx,fy=RNG.uniform(x0+3,x0+w-3),RNG.uniform(y0+ep+5,y0+h-3)
        a.add_patch(Ellipse((fx,fy),3.2,0.75,angle=RNG.uniform(-25,25),fc="#d9b99c",ec="#b98f6e",lw=0.3,zorder=1.5))
    # capillary loop into a papilla
    cx=x0+0.89*w; loop=bez((cx-1.4,y0+h),(cx-1.6,y0+ep+2),(cx+1.6,y0+ep+2),(cx+1.4,y0+h),40)
    a.plot(loop[:,0],loop[:,1],color="#c9624f",lw=1.5,alpha=0.35,zorder=1.6,solid_capstyle="round"); a.plot(loop[:,0],loop[:,1],color="#c9624f",lw=0.35,zorder=1.7)
    # epidermis: basal column cells, spinous polygons, granular, corneum
    dej=lambda x: y0+ep-0.7+0.9*np.cos(2*np.pi*(x-x0-1.0)/6.0)
    xx_=np.linspace(x0,x0+w,160)
    epi=Polygon(np.r_[[[x0,y0],[x0+w,y0]],np.c_[xx_[::-1],dej(xx_[::-1])]],closed=True,fc="#f1dccb",ec="none",zorder=2); a.add_patch(epi)
    xs=np.arange(x0+0.8,x0+w,1.25)
    for i,x in enumerate(xs):
        if i%9==4: # melanocyte with dendrites
            yb=dej(x)-1.0; a.add_patch(Circle((x,yb),0.65,fc="#6e4a35",ec="none",zorder=3.2))
            for ang in (-60,-100,-130): a.plot([x,x+2.2*np.cos(np.radians(ang))],[yb,yb+2.2*np.sin(np.radians(ang))],color="#6e4a35",lw=0.4,zorder=3.1)
        else:
            yb=dej(x)-1.1; sl=np.degrees(np.arctan((dej(x+0.05)-dej(x-0.05))/0.1))
            a.add_patch(Ellipse((x,yb),1.05,2.1,angle=sl,fc="#e9c6ad",ec="#d5a88a",lw=0.25,zorder=3))
            a.add_patch(Ellipse((x,yb+0.15),0.45,0.8,angle=sl,fc="#b48a70",ec="none",alpha=0.6,zorder=3.05))
    for row,yy in enumerate(np.arange(y0+ep-3.4,y0+3.6,-1.85)):
        sh=0.9 if row%2 else 0
        for x in np.arange(x0+0.4+sh,x0+w,1.9):
            hw=0.95+0.06*row; hh=0.85-0.045*row
            pts=[(x+hw*np.cos(t)+RNG.uniform(-0.1,0.1),yy+hh*np.sin(t)+RNG.uniform(-0.08,0.08)) for t in np.linspace(0,2*np.pi,7)[:-1]]
            pg=Polygon(pts,closed=True,fc="#f3e0d0" if row<4 else "#efd7c6",ec="#d9b8a0",lw=0.25,zorder=3); a.add_patch(pg); pg.set_clip_path(epi)
            if row<4: a.add_patch(Circle((x,yy),0.23,fc="#b98f74",ec="none",zorder=3.1))
            elif row==4:
                for k in range(3): a.add_patch(Circle((x+RNG.uniform(-.5,.5),yy+RNG.uniform(-.3,.3)),0.09,fc="#8a6a55",ec="none",zorder=3.1))
    for k in range(6): a.plot([x0,x0+w],[y0+0.35+0.45*k]*2,color="#dcbfa8" if k%2 else "#e8d2c0",lw=0.5,zorder=3.3)
    a.plot(np.linspace(x0,x0+w,80),y0+0.1*np.sin(np.linspace(0,30,80)),color="#c9a589",lw=0.4,zorder=3.4)
    a.plot(xx_,dej(xx_),color="#cfa98c",lw=0.4,zorder=3.3)
    # hair follicle with sebaceous gland; lanceolate endings palisade the follicle below the gland
    fx,fy=x0+0.40*w,y0; bx,by=x0+0.28*w,y0+h-6.5; L=np.hypot(bx-fx,by-fy); u=np.array([bx-fx,by-fy])/L; nr=np.array([-u[1],u[0]])
    P=lambda s_,o: np.array([fx,fy])+u*s_+nr*o; ss=np.linspace(0,L-1.2,30)
    band=lambda o1,o2,**kw: a.add_patch(Polygon([P(t,o1) for t in ss]+[P(t,o2) for t in ss[::-1]],closed=True,**kw))
    band(-1.25,1.25,fc="#ecd0bb",ec="#cfa184",lw=0.3,zorder=3.45); band(-0.65,0.65,fc="#f5e5d4",ec="none",zorder=3.46)
    a.add_patch(Ellipse(P(L-0.6,0),2.9,2.5,angle=np.degrees(np.arctan2(u[1],u[0])),fc="#e0b496",ec="#b98668",lw=0.35,zorder=3.47))
    a.add_patch(Ellipse(P(L-0.2,0),1.1,0.9,fc="#f1cdbf",ec="#c58f7b",lw=0.25,zorder=3.48))
    a.add_patch(Polygon([P(-1.2,-0.3),P(L-1.2,-0.3),P(L-1.2,0.3),P(-1.2,0.3)],closed=True,fc="#5a3d2c",ec="none",zorder=3.49))
    q_=np.array([P(0.53*L,-1.3),P(0.53*L,-1.25)-nr*0.5]); a.plot(*np.array([P(0.54*L,-1.2),P(0.55*L,-1.9)]).T,color="#c9a96a",lw=1.0,zorder=3.43)
    sg=Ellipse(P(0.56*L,-2.3),2.6,1.8,angle=np.degrees(np.arctan2(u[1],u[0])),fc="#f4e6bd",ec="#c9a96a",lw=0.35,zorder=3.44); a.add_patch(sg)
    for _ in range(6): a.add_patch(Circle(P(0.56*L,-2.3)+RNG.uniform(-0.8,0.8,2),0.26,fc="#fffaf0",ec="#dcc58f",lw=0.18,zorder=3.445)).set_clip_path(sg)
    for t in np.linspace(0.68*L,0.82*L,4):
        for o in (-1.45,1.45): q=np.array([P(t-0.7,o),P(t+0.7,o)]); a.plot(q[:,0],q[:,1],color=BLUE,lw=0.5,zorder=3.6,solid_capstyle="round")
    a.add_patch(Rectangle((x0,y0),w,h,fill=False,ec="#c7b29d",lw=0.4,zorder=3.5))
    # free nerve endings (C fibres) and an encapsulated A-beta ending
    trunk=bez((x0+w*0.70,y0+h),(x0+w*0.67,y0+h-6),(x0+w*0.75,y0+ep+4),(x0+w*0.70,y0+ep+1),30)
    a.plot(trunk[:,0],trunk[:,1],color=RED,lw=0.75,zorder=4)
    tx,ty=trunk[-1]
    for dx,top in [(-3.6,y0+4.4),(-1.2,y0+3.7),(1.2,y0+4.6),(3.2,y0+4.0)]:
        br=bez((tx,ty),(tx+dx*0.3,ty-3),(tx+dx*0.8,top+3),(tx+dx,top),20); a.plot(br[:,0],br[:,1],color=RED,lw=0.45,zorder=4.1)
        for f in (0.55,0.78): a.add_patch(Circle(br[int(f*19)],0.15,fc=RED,ec="none",zorder=4.15))
        a.add_patch(Circle((tx+dx,top),0.26,fc=RED,ec="none",zorder=4.2))
    ab=bez((x0+w*0.46,y0+h),(x0+w*0.44,y0+h-6),P(0.86*L,2.6)+np.array([1.2,1.5]),P(0.84*L,1.5),30)
    myelin_fibre(a,ab,BLUE,lw=0.55,width=0.55)
    return trunk,ab,P(0.74*L,1.45)

def draw_drg(a,cx,cy,w,h):
    cap=Ellipse((cx,cy),w,h,fc="#efe4d0",ec="#8c7f68",lw=0.7,zorder=2); a.add_patch(cap)
    a.add_patch(Ellipse((cx,cy),w+1.3,h+1.3,fill=False,ec="#b9ab90",lw=0.35,ls=(0,(1.5,1)),zorder=2))
    stipple(a,cap,520,(cx-w/2,cx+w/2,cy-h/2,cy+h/2),"#d3c3a4",s=0.22)
    # fibre tract along the lower half
    for k,dy in enumerate(np.linspace(2.2,4.6,4)):
        p=bez((cx-w/2-1,cy+dy),(cx-w/4,cy+dy+0.6),(cx+w/4,cy+dy-0.4),(cx+w/2+1,cy+dy-0.8),30)
        a.plot(p[:,0],p[:,1],color="#cdbb98",lw=0.5,zorder=2.5)
    neur=[(-8.5,-2.2,1.55,RED),(-4.5,-4.6,1.35,RED),(-1.5,-1.0,2.6,BLUE),(3.6,-4.2,1.5,RED),(6.6,-1.0,1.4,RED),(9.3,-3.8,2.2,BLUE),
          (-6.4,1.6,1.25,RED),(0.6,-5.6,1.2,RED),(4.2,1.1,1.3,RED),(-10.2,1.4,1.9,BLUE)]
    for dx,dy,r,c in neur: soma(a,cx+dx,cy+dy,r,c)
    # T-junction of one nociceptor
    sx,sy=cx+3.6,cy-4.2+1.5; a.plot([sx,sx+0.3],[sy,cy+3.0],color=RED,lw=0.55,zorder=4.5)
    return cap

def butterfly(cx,cy,s=1.0):
    P=[(0,-1.0),(-1.0,-1.8),(-2.6,-4.6),(-3.6,-7.2),(-4.7,-7.7),(-4.5,-5.8),(-3.7,-3.0),(-4.3,-0.8),(-6.2,1.0),(-7.1,3.2),(-6.4,5.6),(-4.0,6.3),
       (-2.1,4.3),(-1.0,1.8),(0,1.6)]
    full=P+[(-x,y) for x,y in P[::-1]][1:]
    return [(cx+s*x,cy+s*y) for x,y in full]

def draw_cord(a,cx,cy):
    wm=Ellipse((cx,cy),31,24,fc="#f5f0e7",ec="#8c7f68",lw=0.7,zorder=2); a.add_patch(wm)
    stipple(a,wm,1400,(cx-16,cx+16,cy-12,cy+12),"#d9cfbd",s=0.18)
    a.add_patch(Ellipse((cx,cy),32.4,25.4,fill=False,ec="#cbb9a0",lw=0.35,zorder=2))
    g=Polygon(butterfly(cx,cy,1.25),closed=True,fc="#e4d6bd",ec="#a9977a",lw=0.45,zorder=3,joinstyle="round"); a.add_patch(g)
    stipple(a,g,300,(cx-10,cx+10,cy-10,cy+9),"#cbb994",s=0.3,z=3.1)
    for sx in (-1,1):
        lam=Ellipse((cx+sx*5.2,cy-9.4),5.0,4.4,angle=sx*-30,fc="#f0cf86",ec="none",alpha=0.85,zorder=3.2); a.add_patch(lam); lam.set_clip_path(g)
        for k in range(4): a.add_patch(Circle((cx+sx*(4.0+0.55*k)+RNG.uniform(-.3,.3),cy-7.6-0.3*k),0.5,fc=GOLD,ec="white",lw=0.25,zorder=3.4))
    for sx in (-1,1):
        for ww,hh in [(8.0,7.0),(10.6,9.4)]:
            ar=Ellipse((cx+sx*5.2,cy-9.2),ww,hh,angle=sx*-30,fill=False,ec="#b5a07a",lw=0.3,ls=(0,(1.6,1.2)),zorder=3.15); a.add_patch(ar); ar.set_clip_path(g)
        for dx,dy,r in [(6.6,4.4,0.8),(7.6,2.7,0.7),(5.4,5.8,0.7)]: soma(a,cx+sx*dx,cy+dy,r,BLUE,glia=False,z=3.4)
    a.plot([cx,cx],[cy-12,cy-1.6],color="#c2b398",lw=0.4,zorder=3)
    a.add_patch(Circle((cx,cy+0.1),0.55,fc="white",ec="#a9977a",lw=0.4,zorder=3.5))
    a.plot([cx,cx],[cy+8,cy+12],color="#c2b398",lw=0.5,zorder=3)  # ventral fissure
    return g

def draw_tg(a,cx,cy):
    th=np.linspace(np.pi*0.95,np.pi*2.05,60); outer=[(cx+13*np.cos(t),cy+6.5*np.sin(t)+2.5) for t in th]
    inner=[(cx+8.5*np.cos(t),cy+2.2*np.sin(t)+2.5) for t in th[::-1]]
    tg=Polygon(outer+inner,closed=True,fc="#efe4d0",ec="#8c7f68",lw=0.6,zorder=2); a.add_patch(tg)
    stipple(a,tg,260,(cx-14,cx+14,cy-6,cy+4),"#d3c3a4",s=0.22)
    for dx,dy,r,c in [(-9,-0.2,1.0,RED),(-5.5,-2.6,1.2,BLUE),(-1.5,-3.4,1.0,RED),(2.5,-3.3,1.25,RED),(6.2,-2.5,1.0,BLUE),(9.6,-0.6,1.0,RED)]:
        soma(a,cx+dx,cy+dy,r,c)
    for k,(ex,ey,lab) in enumerate([(-9.0,-0.5,"V1"),(-7.0,2.6,"V2"),(-3.2,4.4,"V3")]):
        x1,y1=cx-11.6+1.6*k,cy+2.2+0.9*k; br=bez((x1,y1),(x1-2,y1+0.5),(x1+ex*0.6,y1+ey*0.6),(x1+ex,y1+ey),20)
        a.plot(br[:,0],br[:,1],color="#cdbb98",lw=1.6,zorder=1.8,solid_capstyle="round"); a.plot(br[:,0],br[:,1],color=RED,lw=0.4,zorder=1.9)
        a.text(x1+ex-0.6,y1+ey+0.2,lab,fontsize=4.6,color=INK2,ha="right",va="center")
    return tg

def draw_hindbrain(a,x0,y0):
    # sagittal mouse hindbrain: cerebellum with folia over the brainstem; dorsal vagal complex at the obex
    cb=Ellipse((x0+12,y0+7),20,13,fc="#efe6d8",ec="#8c7f68",lw=0.6,zorder=2); a.add_patch(cb)
    for ang in np.linspace(196,344,16):  # folia along the rim
        t=np.radians(ang); a.add_patch(Circle((x0+12+8.6*np.cos(t),y0+7+5.6*np.sin(t)),1.15,fc="#efe6d8",ec="#b9a888",lw=0.35,zorder=1.95))
    for k in range(9): a.plot([x0+12,x0+12+8.6*np.cos(np.radians(195+18*k))],[y0+8,y0+8+5.9*np.sin(np.radians(195+18*k))],color="#d8c9ae",lw=0.45,zorder=2.1)
    bs=[(x0-2,y0+12),(x0+8,y0+12.2),(x0+16,y0+13.4),(x0+24,y0+16.2),(x0+28,y0+19),(x0+27,y0+23),(x0+18,y0+22.6),(x0+8,y0+21.5),(x0-2,y0+21)]
    bp=Polygon(bs,closed=True,fc="#f3ece1",ec="#8c7f68",lw=0.6,zorder=1.9,joinstyle="round"); a.add_patch(bp)
    stipple(a,bp,380,(x0-2,x0+28,y0+12,y0+23),"#d9cfbd",s=0.2,z=2)
    a.plot([x0+6,x0+14,x0+21],[y0+13.0,y0+13.6,y0+15.4],color="white",lw=1.3,zorder=2.3)  # fourth ventricle
    dvc=Ellipse((x0+22.5,y0+17.1),5.6,2.6,angle=24,fc="#9fd3c9",ec=TEAL,lw=0.5,zorder=3); a.add_patch(dvc)
    for k in range(5): a.add_patch(Circle((x0+20.6+0.9*k,y0+16.3+0.42*k+RNG.uniform(-.3,.3)),0.42,fc=TEAL,ec="white",lw=0.2,zorder=3.2))
    return dvc

def draw_medulla(a,cx,cy,W=12.0,Hh=9.0):
    """mouse caudal medulla, coronal, at the level of the area postrema (dorsal up)"""
    t=np.linspace(0,2*np.pi,200)
    ux=W*np.sign(np.cos(t))*np.abs(np.cos(t))**0.8; vy=Hh*np.sign(np.sin(t))*np.abs(np.sin(t))**0.9
    vy=vy+1.0*np.exp(-(ux/2.0)**2)*(np.sin(t)<0)
    med=Polygon(np.c_[cx+ux,cy+vy],closed=True,fc="#f5f0e7",ec="#8c7f68",lw=0.7,zorder=2,joinstyle="round"); a.add_patch(med)
    stipple(a,med,900,(cx-W,cx+W,cy-Hh,cy+Hh),"#d9cfbd",s=0.18)
    a.add_patch(Ellipse((cx,cy),2*W+1.3,2*Hh+1.3,fill=False,ec="#cbb9a0",lw=0.3,zorder=1.9))
    a.add_patch(Polygon([(cx-0.55,cy+Hh+0.2),(cx,cy+Hh-2.2),(cx+0.55,cy+Hh+0.2)],closed=True,fc="white",ec="#c2b398",lw=0.4,zorder=2.2))
    a.plot([cx,cx],[cy-Hh+3.0,cy+Hh-2.2],color="#d2c5ac",lw=0.35,zorder=2.1)
    for sx in (-1,1):
        a.add_patch(Ellipse((cx+sx*2.1,cy+6.6),3.4,2.4,fc="#efe8da",ec="#c4b394",lw=0.35,zorder=2.2))       # pyramid
        ox=np.linspace(0,3.4,50); a.plot(cx+sx*(1.5+ox),cy+3.6+0.4*np.sin(ox*6.5),color="#b5a07a",lw=0.5,zorder=2.25)   # inferior olive
        a.add_patch(Ellipse((cx+sx*8.6,cy-0.6),3.4,5.2,fc="#e9e0cf",ec="#c4b394",lw=0.3,zorder=2.2))       # spinal trigeminal nucleus
        g=Ellipse((cx+sx*3.7,cy-4.4),4.8,3.1,angle=sx*22,fc="#e4d6bd",ec="#a9977a",lw=0.45,zorder=2.4); a.add_patch(g)   # NTS
        stipple(a,g,40,(cx+sx*3.7-2.5,cx+sx*3.7+2.5,cy-6,cy-2.8),"#cbb994",s=0.25,z=2.41)
        a.add_patch(Circle((cx+sx*5.1,cy-4.0),0.62,fc="#efe8da",ec="#a9977a",lw=0.3,zorder=2.45))           # solitary tract
        a.add_patch(Ellipse((cx+sx*2.0,cy-1.9),2.7,1.3,angle=sx*-10,fc="#e0d2b8",ec="#a9977a",lw=0.4,zorder=2.4))   # DMV
        a.add_patch(Circle((cx+sx*1.4,cy+0.3),1.05,fc="#e4d6bd",ec="#a9977a",lw=0.4,zorder=2.4))           # XII
        for dx,dy in [(2.9,-4.7),(4.0,-4.9),(3.4,-3.8)]: soma(a,cx+sx*dx,cy+dy,0.4,TEAL,glia=False,z=2.6)
        for dx,dy in [(1.6,-1.9),(2.4,-2.0)]: soma(a,cx+sx*dx,cy+dy,0.38,"#9c8f76",glia=False,z=2.6)
        soma(a,cx+sx*1.4,cy+0.3,0.45,"#9c8f76",glia=False,z=2.6)
    ap=Ellipse((cx,cy-Hh+1.5),5.0,2.7,fc="#d5ebe6",ec=TEAL,lw=0.5,zorder=2.5); a.add_patch(ap)   # area postrema
    for dx,dy in [(-1.4,-0.2),(-0.4,0.4),(0.6,-0.4),(1.5,0.2)]: soma(a,cx+dx,cy-Hh+1.5+dy,0.4,TEAL,glia=False,z=2.6)
    a.add_patch(Circle((cx,cy-4.0),0.42,fc="white",ec="#a9977a",lw=0.35,zorder=2.5))   # central canal
    return dict(ap=(cx+2.5,cy-Hh+1.4),nts=(cx+6.0,cy-5.0),dmv=(cx+3.3,cy-1.9),xii=(cx+2.4,cy+0.4),edge=(cx-W+0.4,cy-2.0))

def draw_islet(a,cx,cy,R=7.5):
    box=FancyBboxPatch((cx-15,cy-10.5),30,21,boxstyle="round,pad=0,rounding_size=2.5",fc="#f5e6de",ec="#c98f7a",lw=0.5,zorder=1.5); a.add_patch(box)
    for _ in range(16):  # acinar rosettes
        ax_,ay=RNG.uniform(cx-14,cx+14),RNG.uniform(cy-9.5,cy+9.5)
        if np.hypot(ax_-cx,ay-cy)<R+2.2: continue
        for t in np.linspace(0,2*np.pi,7)[:-1]:
            w=Wedge((ax_,ay),1.9,np.degrees(t)+4,np.degrees(t)+56,width=1.35,fc="#ecd0c3",ec="#d6a994",lw=0.25,zorder=1.7); a.add_patch(w); w.set_clip_path(box)
            a.add_patch(Circle((ax_+1.25*np.cos(t+0.5),ay+1.25*np.sin(t+0.5)),0.18,fc="#a8705c",ec="none",zorder=1.8))
    isl=Circle((cx,cy),R,fc="#fbf3ee",ec="#b97a66",lw=0.55,zorder=2); a.add_patch(isl)
    cap=bez((cx-R,cy+2),(cx-2,cy-3),(cx+2,cy+4),(cx+R,cy-1.5),40); ln,=a.plot(cap[:,0],cap[:,1],color="#c9624f",lw=1.2,alpha=0.35,zorder=2.1); ln.set_clip_path(isl)
    pts=[]
    for _it in range(30000):
        if len(pts)>=44: break
        p=RNG.uniform(-R+0.9,R-0.9,2)
        if np.hypot(*p)<R-0.9 and all(np.hypot(*(p-q))>1.55 for q in pts): pts.append(p)
    for p in pts:
        rr_=RNG.random(); col=RED if rr_<0.55 else (GREY if rr_<0.9 else "#8e6fa8")   # human islet: beta ~55%, alpha ~35%, delta ~10%, intermingled
        a.add_patch(Circle((cx+p[0],cy+p[1]),0.72,fc=col,ec="white",lw=0.25,zorder=2.5))
        a.add_patch(Circle((cx+p[0],cy+p[1]),0.24,fc="white",alpha=0.3,ec="none",zorder=2.6))
    return isl

def mini_ax(fig,x,y,w,h):
    m=ax_mm(fig,x,y,w,h); m.set_xticks([]); m.set_yticks([]); [s.set_visible(False) for s in m.spines.values()]; m.patch.set_alpha(0); return m

def fig1():
    H=158; fig=plt.figure(figsize=(183*MM,H*MM)); a=canvas(fig,H)
    letter(fig,"a",0,0,"Tissues of the pain pathway, positive controls and datasets")
    # ---- skin
    trunk,ab,lanc=draw_skin(a,10,12,32,34)
    a.text(26,9.3,"Skin",ha="center",fontsize=6.8,fontweight="bold")
    for (yy,t) in [(13.0,"stratum\ncorneum"),(19.5,"keratino-\ncytes"),(25.0,"basal layer,\nmelanocyte"),(36,"dermis")]:
        a.text(9.2,yy,t,ha="right",va="center",fontsize=4.4,color=INK2,linespacing=0.95)
    leader(a,(trunk[-1][0]+3.2,16.0),(43.5,14.5),"free nerve endings\n(C fibres)",ha="left",col=RED)
    leader(a,lanc,(9.2,31.0),"lanceolate\nendings (Aβ),\nhair follicle",ha="right",col=BLUE,fs=4.4)
    # ---- peripheral nerve to DRG
    nerve_pts=bez((trunk[0][0],trunk[0][1]),(trunk[0][0]+2,57),(44,46),(64,36),60)
    a.plot(nerve_pts[:,0],nerve_pts[:,1],color="#e6dccb",lw=5.5,zorder=1,solid_capstyle="round")
    a.plot(nerve_pts[:,0],nerve_pts[:,1],color="#cfc2aa",lw=0.4,zorder=1.1)
    a.plot(nerve_pts[:,0],nerve_pts[:,1]-0.6,color=RED,lw=0.6,zorder=1.3)
    abp=bez((ab[0][0],ab[0][1]),(ab[0][0]+1,55),(46,46.5),(64,37.2),60); myelin_fibre(a,abp,BLUE,lw=0.5,width=0.5,z=1.4)
    a.text(47,52.2,"peripheral nerve",fontsize=4.6,color=INK2,rotation=-24,ha="center",va="center")
    # ---- DRG
    draw_drg(a,78,33,27,19)
    a.text(78,21.0,"Dorsal root ganglion",ha="center",fontsize=6.8,fontweight="bold")
    leader(a,(88.4,30.2),(95.5,22.6),"satellite glia",ha="left")
    # dorsal root into cord
    root=bez((91.5,31),(98,29.5),(104,25.5),(111.5,24.8),40); a.plot(root[:,0],root[:,1],color="#e6dccb",lw=3.5,zorder=1.5,solid_capstyle="round")
    a.plot(root[:,0],root[:,1],color=RED,lw=0.6,zorder=1.6); a.text(102.6,30.6,"dorsal root",fontsize=4.6,color=INK2,rotation=-15,ha="center",va="center")
    # ---- spinal cord
    draw_cord(a,124,34)
    a.text(124,19.0,"Spinal cord",ha="center",fontsize=6.8,fontweight="bold")
    leader(a,(119.0,25.2),(113.0,16.0),"laminae I–II",ha="right")
    leader(a,(136.5,38.5),(141.0,44.0),"white matter",ha="left")
    # ascending projection to hindbrain
    # ---- mouse caudal medulla: dorsal vagal complex
    V=draw_medulla(a,163.5,21.5)
    asc=bez((131,24.5),(137,15),(145,14),V["edge"],40); a.plot(asc[:,0],asc[:,1],color=MUTED,lw=0.6,ls=(0,(2.2,1.6)),zorder=1)
    a.text(163.5,5.2,"Hindbrain (mouse)",ha="center",fontsize=6.8,fontweight="bold")
    a.text(163.5,8.3,"dorsal vagal complex, coronal",ha="center",fontsize=4.6,color=INK2)
    for key,yy,t,c in [("ap",12.2,"AP",TEAL),("nts",16.4,"NTS",TEAL),("dmv",20.6,"DMV",INK2),("xii",24.8,"XII",INK2)]:
        leader(a,V[key],(177.6,yy),t,fs=4.8,col=c)
    # ---- trigeminal ganglion
    draw_tg(a,80,66)
    a.text(80,76.8,"Trigeminal ganglion",ha="center",fontsize=6.8,fontweight="bold")
    # ---- islet
    draw_islet(a,163,62)
    a.text(163,49.0,"Pancreatic islet",ha="center",fontsize=6.8,fontweight="bold")
    for (dx,dy,t,ha) in [(2.2,1.0,"β",None),(6.6,-4.2,"α",None)]:
        pass
    leader(a,(161.6,60.8),(146.5,57.0),"β cells",ha="right",col=RED); leader(a,(169.6,57.2),(178.5,49.8),"α",ha="center")
    leader(a,(152.2,69.5),(146.5,72.5),"acinar tissue",ha="right")
    # ---- dataset tags
    tag(a,26,48.5,[("Human skin",1),(f"GSE130973 · {fmt(NN['GSE130973'])} cells",0)])
    tag(a,78,45.0,[("Human DRG",1),(f"3 snRNA-seq · {fmt(NN['GSE168243']+NN['GSE201586']+NN['GSE310000'])} nuclei",0),(f"single-soma · {fmt(NN['GSE249746 (soma)'])} neurons",0),
                   ("Macaque · mouse · guinea pig",1),(f"one pipeline · {fmt(NJ['macaque']+NJ['mouse']+NJ['guinea pig'])} nuclei",0)])
    tag(a,124,52.5,[("Human spinal cord",1),(f"GSE190442 · {fmt(NN['GSE190442'])} nuclei",0)])
    tag(a,97,63.5,[("Human and mouse TG",1),(f"GSE197289 · {fmt(NN['GSE197289'])} + {fmt(NC['GSE197289 mouse TG'])}",0)],ha="left")
    tag(a,163.5,35.5,[("Positive control",1),(f"GSE168737 · {fmt(NC['GSE168737 mouse hindbrain'])} nuclei",0)])
    tag(a,163,76.0,[("Positive controls",1),(f"human GSE202491 · {fmt(NN['GSE202491'])}",0),(f"mouse GSE313095 · {fmt(NC['GSE313095 mouse islet'])}",0)])
    tag(a,32,62.0,[("Neuronal control (mouse)",1),(f"nodose GSE185173 · {fmt(NC['GSE185173 mouse nodose'])} cells",0)])
    # ---- key
    ky=88.5
    items=[("c",RED,"nociceptor / β cell"),("c",BLUE,"other sensory neuron"),("c",GOLD,"dorsal-horn neuron"),("c",TEAL,"Glp1r hindbrain neuron"),
           ("c",GREY,"α cell"),("c","#8e6fa8","δ cell"),("l",RED,"C fibre"),("m",BLUE,"myelinated Aβ fibre")]
    x=6
    for kind,c,t in items:
        if kind=="c": a.add_patch(Circle((x,ky),0.95,fc=c,ec="white",lw=0.3))
        elif kind=="l": a.plot([x-1.6,x+1.2],[ky,ky],color=c,lw=0.7)
        else: myelin_fibre(a,np.c_[np.linspace(x-2,x+1.6,20),np.full(20,ky)],c,lw=0.5,seg=1.0,gap=0.4,width=0.5)
        a.text(x+2.2,ky,t,va="center",fontsize=5.0,color=INK2); x+=2.6+len(t)*1.02+4.2
    a.plot([2,181],[92.5,92.5],color="#e3dfd6",lw=0.5)
    # ======================== b: decision rule with mini-graphics
    letter(fig,"b",0,95,"Prespecified decision rule, controls and robustness criteria")
    y0=102; h=50; bw=32.6; gap=4.0
    titles=["Detection","Background","Call","Controls","Robustness"]
    caps=["≥1 UMI per cell; rate fitted on\nsequencing depth and read at\nthe compartment's median",
          "50 genes restricted to other\norgans; their 95th percentile\nis the threshold",
          "receptor above threshold\nand ≥10 detecting cells;\nFirth odds ratio for enrichment",
          "16 DRG GPCRs (sensitivity);\nislet β cells thinned to DRG\ndepth; mouse hindbrain",
          "each call retested; robust\nonly if all six hold"]
    for i in range(5):
        x=2+i*(bw+gap)
        a.add_patch(FancyBboxPatch((x,y0),bw,h,boxstyle="round,pad=0,rounding_size=1.8",fc="#fbeee9" if i==2 else PAPER,ec="#b9b3a7",lw=0.5))
        a.add_patch(Circle((x+3.2,y0+3.4),1.9,fc=INK2 if i!=2 else RED,ec="none")); a.text(x+3.2,y0+3.45,str(i+1),color="white",fontsize=5.6,fontweight="bold",ha="center",va="center")
        a.text(x+6.2,y0+3.45,titles[i],fontsize=6.4,fontweight="bold",va="center")
        a.text(x+bw/2,y0+h-2.2,caps[i],ha="center",va="bottom",fontsize=4.9,color=INK2,linespacing=1.25)
        if i<4: a.add_patch(FancyArrowPatch((x+bw+0.3,y0+22),(x+bw+gap-0.3,y0+22),arrowstyle="-|>",mutation_scale=6,color=INK2,lw=0.6))
    # 1 detection: cells grid + logistic depth model
    x=2; m=mini_ax(fig,x+3,y0+7,bw-6,12); m.set_xlim(0,10); m.set_ylim(0,4.4)
    for r in range(4):
        for c in range(10):
            det=(r*10+c) in (3,17,22,31,38); m.add_patch(Circle((c+0.5,r+0.6),0.36,fc=RED if det else "#e5e0d6",ec="white" if det else "#cfc8ba",lw=0.3))
    m.text(10,4.25,"5 of 40 cells detect",ha="right",fontsize=4.4,color=INK2)
    m=ax_mm(fig,x+6.5,y0+22.5,bw-9,13); m.patch.set_alpha(0); xx=np.linspace(6,10,60); m.plot(xx,1/(1+np.exp(-(xx-8.6)*1.6)),color=RED,lw=0.8)
    m.axvline(8.0,color=INK2,lw=0.5,ls=(0,(2,1.5))); m.scatter([8.0],[1/(1+np.exp(-(8.0-8.6)*1.6))],s=10,color=RED,zorder=4,edgecolor="white",lw=0.4)
    m.set_xticks([]); m.set_yticks([]); m.set_xlabel("log depth",fontsize=4.4,labelpad=1); m.set_ylabel("P(detect)",fontsize=4.4,labelpad=1)
    m.text(8.05,0.93,"median",fontsize=4.2,color=INK2,ha="left",va="top")
    # 2 background: off-target density + percentile
    x=2+(bw+gap); m=ax_mm(fig,x+4,y0+9,bw-8,24); m.patch.set_alpha(0); g=np.linspace(-6,0,200); d=stats.norm.pdf(g,-3.6,0.9)
    m.fill_between(g,d,color="#d8d2c6",lw=0); m.plot(g,d,color=XC,lw=0.6)
    rug=RNG.normal(-3.6,0.9,50); m.scatter(rug,np.full(50,-0.03),marker="|",s=8,color=XC,lw=0.4,clip_on=False)
    p95=-3.6+1.645*0.9; m.axvline(p95,color=INK,lw=0.8); m.text(p95+0.12,0.40,"95th\npercentile",fontsize=4.4,va="top")
    m.set_yticks([]); m.set_xticks([]); m.set_xlabel("detection of 50 off-target genes",fontsize=4.4,labelpad=1.5); m.spines["left"].set_visible(False); m.set_ylim(-0.06,0.5)
    # 3 call: receptor vs threshold
    x=2+2*(bw+gap); m=ax_mm(fig,x+5,y0+8,bw-10,25); m.patch.set_alpha(0); m.set_xlim(-0.6,1.6); m.set_ylim(0,1)
    m.axhline(0.52,color=INK,lw=0.8); m.text(1.62,0.54,"threshold",fontsize=4.4,ha="right",va="bottom")
    m.bar([0,1],[0.82,0.22],width=0.55,color=[RED,"#e3ddd2"],edgecolor=[RED,XC],lw=0.4)
    m.text(0,0.86,"called",ha="center",fontsize=4.8,color=RED,fontweight="bold"); m.text(1,0.26,"not called",ha="center",fontsize=4.8,color=INK2)
    m.set_xticks([]); m.set_yticks([]); m.set_ylabel("depth-adjusted detection",fontsize=4.4,labelpad=1)
    # 4 controls: 7TM receptor glyph, thinning glyph
    x=2+3*(bw+gap); m=mini_ax(fig,x+2,y0+7,bw-4,27); m.set_xlim(0,30); m.set_ylim(27,0)
    m.add_patch(Rectangle((1,4.5),12,3.2,fc="#efe1c9",ec="none"));
    zz=[];
    for k in range(7): zz+= [(1.9+1.6*k,3.2),(1.9+1.6*k,9.0)] if k%2==0 else [(1.9+1.6*k,9.0),(1.9+1.6*k,3.2)]
    zz=np.array(zz); m.plot(zz[:,0],zz[:,1],color=BLUE,lw=0.9,solid_joinstyle="round")
    m.text(15,6.1,"16 known\nDRG GPCRs",fontsize=4.7,va="center",color=INK2)
    for k,(al,lab) in enumerate([(1.0,"native"),(0.45,"thinned")]):
        for j in range(9):
            m.add_patch(Circle((2+1.35*(j%3)+k*7,13.5+1.35*(j//3)),0.5,fc=RED,alpha=al if j%3!=1 or k==0 else 0.12,ec="none"))
        m.text(3.3+k*7,18.6,lab,fontsize=4.2,ha="center",color=INK2)
    m.annotate("",xy=(8.4,14.8),xytext=(6.4,14.8),arrowprops=dict(arrowstyle="-|>",lw=0.5,color=INK2,mutation_scale=5))
    m.text(15,15.2,"islet β cells\nat DRG depth",fontsize=4.7,va="center",color=INK2)
    m.add_patch(Ellipse((4.5,23.5),6.5,3.6,fc="#efe6d8",ec="#8c7f68",lw=0.4)); m.add_patch(Circle((6.4,24.2),0.65,fc=TEAL,ec="none"))
    m.text(15,23.6,"mouse hindbrain\nand islets",fontsize=4.7,va="center",color=INK2)
    # 5 robustness checklist
    x=2+4*(bw+gap); m=mini_ax(fig,x+2.5,y0+7,bw-5,27); m.set_xlim(0,30); m.set_ylim(27,0)
    crit=[("a","≥2 UMI per cell"),("b","99th percentile"),("c","each organ left out"),("d","≥half of samples"),("e","ambient RNA"),("f","3 cluster resolutions")]
    for k,(l,t) in enumerate(crit):
        yy=2.2+4.3*k; m.add_patch(FancyBboxPatch((0.6,yy-1.25),2.5,2.5,boxstyle="round,pad=0,rounding_size=0.5",fc="white",ec=TEAL,lw=0.6))
        m.text(1.85,yy+0.05,l,ha="center",va="center",fontsize=4.6,color=TEAL,fontweight="bold"); m.text(4.3,yy,t,va="center",fontsize=4.8,color=INK2)
    save(fig,"Fig1")

# ======================================================================= Figure 2: human nociceptors
NEG=["ALB","SFTPC","MYH6","TG","PRL"]
GPCR=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
def fig2():
    D=rd("f2_panel.csv"); T=rd("f2_islet_thinned.csv"); Hd=rd("f2_hidden.csv").set_index("dataset"); SC=rd("f5_subtype_calls.csv")
    SETS=[("GSE168243","GSE168243","snRNA-seq","nociceptors"),("GSE201586","GSE201586","snRNA-seq","nociceptors"),("GSE310000","GSE310000","snRNA-seq","nociceptors"),
          ("GSE249746 deep single-soma","GSE249746","single-soma","SCN10A/PRDM12-positive neurons")]
    FLOOR=0.01; H=146
    fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    # ---------------- a
    letter(fig,"a",0,0,"Nociceptor detection against off-target background and known receptors")
    ax=ax_mm(fig,24,8,86,50)
    for i,(ds,lab,kind,grp) in enumerate(SETS):
        y=len(SETS)-1-i; t=D[(D.dataset==ds)&(D.group==grp)].set_index("gene")
        neg=100*t.loc[[g for g in NEG if g in t.index],"frac1"]; pos=100*t.loc[[g for g in GPCR if g in t.index],"frac1"]
        ax.axhspan(y-0.48,y+0.48,color=PAPER if i%2==0 else "white",zorder=0,lw=0)
        nz=neg[neg>0]; ax.fill_betweenx([y-0.40,y+0.40],nz.min(),nz.max(),color="#e3ded3",lw=0,zorder=1)
        ax.plot([nz.min()]*2,[y-0.40,y+0.40],color="#cfc8ba",lw=0.4,zorder=1.1); ax.plot([nz.max()]*2,[y-0.40,y+0.40],color="#cfc8ba",lw=0.4,zorder=1.1)
        jy=np.linspace(-0.3,0.3,len(neg)); ax.scatter(np.where(neg.values>0,neg.values,FLOOR),y+jy,s=11,marker="x",color=XC,lw=0.65,zorder=2)
        jp=np.linspace(-0.22,0.22,len(pos)); RNG.shuffle(jp)
        ax.scatter(np.where(pos.values>0,pos.values,FLOOR),y+jp,s=8,color=BLUE,alpha=0.85,edgecolor="white",lw=0.3,zorder=3)
        if i==0:
            for g,dy in [("OPRD1",-0.62),("CNR1",-0.62),("MRGPRX1",-0.62)]:
                v=100*t.loc[g,"frac1"]; yy=y+jp[list(pos.index).index(g)]
                ax.annotate(g,xy=(v,yy),xytext=(v,y+0.78 if g!="CNR1" else y+0.62),fontsize=4.6,style="italic",color=BLUE,ha="center",
                            arrowprops=dict(arrowstyle="-",lw=0.3,color=BLUE,shrinkA=0,shrinkB=1.2))
        for g,c,dy,mk in [("GIPR",GOLD,-0.27,"D"),("GCGR",TEAL,0.27,"D")]:
            v=max(100*t.loc[g,"frac1"],FLOOR); ax.scatter([v],[y+dy],s=14,marker=mk,color=c,edgecolor="white",lw=0.5,zorder=5)
        v=100*t.loc["GLP1R","frac1"]; lo,hi=100*t.loc["GLP1R","lo1"],100*t.loc["GLP1R","hi1"]
        ax.plot([max(lo,FLOOR),hi],[y,y],color=RED,lw=1.3,solid_capstyle="round",zorder=5.5,alpha=0.55)
        ax.scatter([max(v,FLOOR)],[y],s=34,color=RED,edgecolor="white",lw=0.7,zorder=6)
        unit=("neurons","reads") if "soma" in ds else ("nuclei","UMI")
        tr=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData)
        ax.text(1.02,y+0.24,f"GLP1R {v:.2f}%",transform=tr,fontsize=5.0,color=RED,va="center",fontweight="bold")
        ax.text(1.02,y-0.02,f"{int(t['n'].iloc[0]):,} {unit[0]}",transform=tr,fontsize=4.8,color=INK,va="center")
        ax.text(1.02,y-0.26,f"{int(t['median_umi'].iloc[0]):,} {unit[1]}/cell",transform=tr,fontsize=4.6,color=INK2,va="center")
        ax.text(-0.02,y+0.12,lab,transform=tr,fontsize=5.8,ha="right",va="center",fontweight="bold"); ax.text(-0.02,y-0.18,kind,transform=tr,fontsize=5.0,ha="right",va="center",color=INK2)
    ax.set_yticks([]); ax.set_ylim(-0.55,len(SETS)-0.42)
    ax.set_xscale("log"); ax.set_xlim(0.007,120); ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0","0.1","1","10","100"])
    ax.set_xlabel("Nociceptors with ≥1 transcript (%, log scale)"); ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True); ax.spines["left"].set_visible(False)
    ax.axvline(0.0135,color="white",lw=2.5,zorder=0.5)
    ax.legend(handles=[Line2D([],[],marker="o",ls="-",color=RED,ms=4,mec="white",lw=1.1,alpha=1,label="GLP1R (95% CI)"),Line2D([],[],marker="D",ls="",color=GOLD,ms=3,label="GIPR"),
                       Line2D([],[],marker="D",ls="",color=TEAL,ms=3,label="GCGR"),Line2D([],[],marker="o",ls="",color=BLUE,ms=2.8,label="16 known DRG GPCRs"),
                       Line2D([],[],marker="x",ls="",color=XC,ms=3.6,label="off-target genes"),Rectangle((0,0),1,1,fc="#e3ded3",label="off-target range")],
              loc="upper center",bbox_to_anchor=(0.45,-0.16),ncol=6,fontsize=5.0,handletextpad=0.3,columnspacing=0.9)
    # ---------------- b islet positive control
    letter(fig,"b",124,0,"Positive control at DRG depth")
    ax=ax_mm(fig,138,9,42,38)
    depths=[("native","native"),("GSE168243","3,923"),("GSE201586","3,491"),("GSE310000","2,063")]; x=np.arange(len(depths))
    for ct,c,mk,lab in [("SC_beta","#F08A73","s","stem cell-derived β"),("beta",RED,"o","adult β"),("alpha",GREY,"^","adult α")]:
        q=T[(T.cell_type==ct)&(T.gene=="GLP1R")].set_index("depth_of")
        v=np.array([100*q.loc[d,"mean"] for d,_ in depths]); lo=np.array([100*q.loc[d,"min"] for d,_ in depths]); hi=np.array([100*q.loc[d,"max"] for d,_ in depths])
        ax.fill_between(x,lo,hi,color=c,alpha=0.22,lw=0); ax.plot(x,v,marker=mk,color=c,lw=1.0,ms=3.4,mec="white",mew=0.5,label=lab)
    dr=[100*D[(D.dataset==d)&(D.group=="nociceptors")&(D.gene=="GLP1R")]["frac1"].iloc[0] for d,_ in depths[1:]]
    al=[100*T[(T.cell_type=="beta")&(T.depth_of==d)&(T.gene=="ALB")]["mean"].iloc[0] for d,_ in depths[1:]]
    ax.scatter(x[1:],al,marker="x",s=12,color=XC,lw=0.6,zorder=4,label="ALB in thinned β cells")
    ax.scatter(x[1:],dr,marker="*",s=42,color=INK,edgecolor="white",lw=0.3,zorder=5,label="GLP1R in DRG nociceptors")
    for xi,b,d in zip(x[1:],[3.45,3.14,2.22],dr):
        ax.plot([xi-0.09]*2,[b*0.82,d*1.25],color=INK2,lw=0.4,ls=(0,(1.2,1.0)))
        ax.text(xi-0.13,np.sqrt(b*d),f"×{b/d:.0f}",fontsize=4.8,color=INK2,ha="right",va="center")
    ax.set_yscale("log"); ax.set_ylim(0.05,200); ax.set_yticks([0.1,1,10,100]); ax.set_yticklabels(["0.1","1","10","100"])
    ax.set_xticks(x); ax.set_xticklabels([l for _,l in depths],fontsize=5.4); ax.set_xlabel("Islet nuclei thinned to DRG depth (UMI per nucleus)",fontsize=5.4)
    ax.set_ylabel("GLP1R detected (%)"); clean(ax)
    ax.legend(loc="upper center",bbox_to_anchor=(0.45,-0.22),ncol=2,fontsize=4.8,handlelength=1.4,labelspacing=0.3,columnspacing=0.8)
    # ---------------- c depth-explained excess
    letter(fig,"c",0,78,"Nociceptor excess against depth")
    ax=ax_mm(fig,20,88,46,48)
    t=D[D.dataset=="GSE201586"].pivot_table(index="gene",columns="group",values="frac1")
    genes=["GCGR","GIPR","GLP1R","SFTPC","ALB","MYH6","PRL","TG"]; genes=[g for g in genes if g in t.index and t.loc[g,"other neurons"]>0 and t.loc[g,"nociceptors"]>0]
    r=(t.loc[genes,"nociceptors"]/t.loc[genes,"other neurons"]).values; yy=np.arange(len(genes))[::-1]
    off=[g for g in genes if g not in T4]; ro=r[[genes.index(g) for g in off]]
    ax.axvspan(ro.min(),ro.max(),color="#e3ded3",lw=0); ax.axvline(1,color=MUTED,lw=0.5,ls=(0,(2,2)))
    for yi,g,v in zip(yy,genes,r):
        c=RC.get(g,XC); ax.plot([1,v],[yi,yi],color=c,lw=1.0,alpha=0.7); ax.scatter([v],[yi],s=24 if g in T4 else 14,color=c,marker="o" if g in T4 else "x",lw=0.8 if g not in T4 else 0.5,edgecolor="white" if g in T4 else None,zorder=4)
        ax.text(v+0.8,yi,f"{v:.1f}",va="center",fontsize=4.9,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(genes,style="italic",fontsize=5.6); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xlim(0,27); ax.set_xlabel("Nociceptor / other-neuron detection ratio\n(GSE201586)",fontsize=5.6); clean(ax,left=False)
    ax.text((ro.min()+ro.max())/2,yy[0]+0.9,f"off-target\n{ro.min():.1f}–{ro.max():.1f}",ha="center",fontsize=4.6,color=XC,va="bottom")
    ax.set_ylim(-0.6,len(genes)+0.6)
    # ---------------- d largest undetected fraction
    letter(fig,"d",72,78,"How many nociceptors could hide GLP1R?")
    ax=ax_mm(fig,92,96,38,40)
    order=["GSE168243","GSE201586","GSE310000","pooled"]; yy=np.arange(len(order))[::-1]
    v=100*Hd.loc[order,"max_hidden"].values; q=100*Hd.loc[order,"capture_q"].values; u=v*q/100
    ax.barh(yy,100,color="#f1eee8",height=0.62,lw=0)
    ax.barh(yy,v,color=[RED if o!="pooled" else INK for o in order],height=0.62,alpha=0.9)
    for yi,vi,ui,qi in zip(yy,v,u,q):
        ax.text(vi+1.5,yi+0.08,f"{vi:.1f}%",va="center",fontsize=5.4,color=INK,fontweight="bold")
        ax.text(vi+1.5,yi-0.22,f"{ui:.2f} / {qi:.2f}",va="center",fontsize=4.5,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(order,fontsize=5.6); ax.set_xlim(0,100); ax.set_xticks([0,25,50,75,100])
    ax.set_xlabel("Largest fraction of nociceptors with β-cell-level\nGLP1R that could escape detection (%)",fontsize=5.4); clean(ax,left=False)
    ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    bg.text(80,85.5,r"$f_{\max} = u\,/\,q$",fontsize=7.5,ha="left",va="center",color=INK)
    bg.text(100,84.2,"u  upper 95% bound of nociceptor detection",fontsize=4.7,color=INK2,va="center")
    bg.text(100,87.4,"q  detection in β cells at the same depth",fontsize=4.7,color=INK2,va="center")
    bg.text(130.5,91.8,"u / q (%)",fontsize=4.5,color=INK2,ha="right")
    # ---------------- e neuronal subclusters
    letter(fig,"e",136,78,"Every neuronal subcluster")
    ax=ax_mm(fig,158,88,22,48)
    sets=[("GSE168243 human DRG","GSE168243"),("GSE201586 Jung human DRG","GSE201586"),("GSE310000 human DRG","GSE310000")]
    tot={};
    for i,(ds,lab) in enumerate(sets):
        for j,g in enumerate(["GLP1R","GIPR","GCGR"]):
            s=SC[(SC.dataset==ds)&(SC.gene==g)]; y=(len(sets)-1-i)*3.6+(2-j)*1.0
            r=np.clip(np.log2((s.adj+2e-4)/(s.null_p95+2e-4)),-6,3); jit=RNG.uniform(-0.28,0.28,len(s))
            ax.scatter(r,y+jit,s=np.sqrt(s.n)*0.55,color=RC[g],alpha=0.75,edgecolor=np.where(s.call,INK,"white"),lw=np.where(s.call,0.6,0.25),zorder=3)
            tot[g]=tot.get(g,[0,0]); tot[g][0]+=int(s.call.sum()); tot[g][1]+=len(s)
        ax.axhspan((len(sets)-1-i)*3.6-0.6,(len(sets)-1-i)*3.6+2.6,color=PAPER if i%2==0 else "white",lw=0,zorder=0)
        ax.text(-7.6,(len(sets)-1-i)*3.6+1.0,lab,fontsize=5.0,fontweight="bold",va="center",ha="right")
    ax.axvline(0,color=INK,lw=0.7); ax.text(0.15,10.6,"threshold",fontsize=4.5,va="bottom")
    ax.set_xlim(-6.6,3.2); ax.set_ylim(-0.9,10.6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("log$_2$(detection / threshold)",fontsize=5.4); ax.set_xticks([-6,-3,0,2]); ax.set_xticklabels(["≤−6","−3","0","2"])
    hl=[Line2D([],[],marker="o",ls="",color=RC[g],ms=3.4,label=f"{g}: {tot[g][0]} of {tot[g][1]} called") for g in ["GLP1R","GIPR","GCGR"]]
    ax.legend(handles=hl,loc="upper center",bbox_to_anchor=(0.1,-0.2),fontsize=4.8,handletextpad=0.2,labelspacing=0.3)
    save(fig,"Fig2")

# ======================================================================= Figure 3: human pathway map
def glyph(a,kind,x,y):
    if kind=="skin":
        a.add_patch(Rectangle((x-4,y-3),8,6,fc="#f6ebe1",ec="#c7b29d",lw=0.35)); a.add_patch(Rectangle((x-4,y-3),8,2.2,fc="#f1dccb",ec="none"))
        for k in range(4): a.add_patch(Ellipse((x-3+2*k,y-0.8),1.3,0.6,fc="#e9c6ad",ec="none"))
        a.plot([x-1,x-0.6,x+0.2],[y+3,y+0.5,y-2.4],color=RED,lw=0.4)
    elif kind=="drg":
        a.add_patch(Ellipse((x,y),8,5.4,fc="#efe4d0",ec="#8c7f68",lw=0.4))
        for dx,dy,r,c in [(-2,-0.6,0.8,RED),(0.6,0.9,1.1,BLUE),(2.2,-0.9,0.7,RED),(-0.3,-1.6,0.6,RED)]: a.add_patch(Circle((x+dx,y+dy),r,fc=c,ec="white",lw=0.2))
    elif kind=="soma":
        a.add_patch(Circle((x,y),2.1,fc=RED,ec="white",lw=0.3)); a.plot([x+2,x+4],[y,y],color=RED,lw=0.5)
        a.add_patch(Circle((x-0.1,y-0.1),0.7,fc="white",alpha=0.4,ec="none")); a.text(x,y+3.6,"picked",fontsize=3.8,ha="center",color=INK2)
    elif kind=="tg":
        th=np.linspace(np.pi*0.95,np.pi*2.05,30); o=[(x+4.3*np.cos(t),y+2.6*np.sin(t)+1.2) for t in th]; i=[(x+2.8*np.cos(t),y+0.8*np.sin(t)+1.2) for t in th[::-1]]
        a.add_patch(Polygon(o+i,closed=True,fc="#efe4d0",ec="#8c7f68",lw=0.4))
        for dx in (-2.4,0,2.4): a.add_patch(Circle((x+dx,y-0.4+abs(dx)*0.3),0.55,fc=RED,ec="white",lw=0.2))
    elif kind=="cord":
        a.add_patch(Ellipse((x,y),8.2,6.4,fc="#f5f0e7",ec="#8c7f68",lw=0.4))
        a.add_patch(Polygon(butterfly(x,y,0.36),closed=True,fc="#e4d6bd",ec="#a9977a",lw=0.3))
        for sx in (-1,1): a.add_patch(Circle((x+sx*1.4,y-2.4),0.35,fc=GOLD,ec="none"))
    elif kind=="islet":
        a.add_patch(Circle((x,y),3.2,fc="#fbf3ee",ec="#b97a66",lw=0.4))
        for ang in np.linspace(0,2*np.pi,9)[:-1]: a.add_patch(Circle((x+2.2*np.cos(ang),y+2.2*np.sin(ang)),0.5,fc=GREY,ec="none"))
        for dx,dy in [(0,0),(-1,0.6),(1,-0.5),(0.4,1.1),(-0.6,-1.0)]: a.add_patch(Circle((x+dx,y+dy),0.5,fc=RED,ec="none"))

def fig3():
    m=rd("f3_map.csv"); AC=rd("atlas_calls.csv"); AM=rd("atlas_amylin.csv"); R=rd("f5_criteria.csv")
    ROWS=[("skin","Skin","GSE130973",["keratinocyte","fibroblast","smooth muscle/pericyte","melanocyte"]),
          ("drg","DRG","GSE168243",["nociceptor","other neuron","non-neuronal"]),("drg","DRG","GSE201586",["nociceptor","other neuron","non-neuronal"]),
          ("drg","DRG","GSE310000",["nociceptor","other neuron","non-neuronal"]),("soma","DRG single-soma","GSE249746 (soma)",["nociceptor","other neuron"]),
          ("tg","Trigeminal ganglion","GSE197289",["nociceptor","TRPM8 neuron","other neuron","non-neuronal"]),
          ("cord","Spinal cord","GSE190442",["dorsal-horn neuron","other neuron","non-neuronal"]),("islet","Islet (control)","GSE202491",["beta","alpha","delta","gamma"])]
    full={d:f for f,d in m[["dataset","ds"]].drop_duplicates().values}
    rows=[]; y=0; groups=[]
    for kind,t,d,gs in ROWS:
        y0=y
        for g in gs: rows.append((kind,t,d,g,y)); y+=1
        groups.append((kind,t,d,y0,y-1)); y+=0.55
    ymax=y-0.55
    H=150; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    letter(fig,"a",0,0,"Receptor detection along the human pain pathway")
    top,hh=17,112; ax=ax_mm(fig,62,top,54,hh)
    cols=list(range(4))+[4.6,5.85]
    cmap=mpl.colors.LinearSegmentedColormap.from_list("bg2",["#ffffff","#efece4","#f2c9b8","#D6492F","#6e1a0d"]); norm=mpl.colors.TwoSlopeNorm(vmin=-6,vcenter=0,vmax=4)
    for j in range(4): ax.axvspan(j-0.5,j+0.5,color=PAPER if j%2==0 else "white",lw=0,zorder=0)
    ax.axvspan(4.0,6.35,color="#f4f2ec",lw=0,zorder=0)
    for kind,t,d,g,yy in rows:
        for j,gene in enumerate(T4):
            r=m[(m.ds==d)&(m.group==g)&(m.gene==gene)]
            if not len(r): continue
            r=r.iloc[0]; z=r.log2_ratio if r.adj>0 else -6; pct=100*r.adj
            s=3+40*np.sqrt(min(pct,16)/16)
            ax.scatter([j],[yy],s=s,color=cmap(norm(np.clip(z,-6,4))),edgecolor="#cfc8ba" if z<-1 else "none",lw=0.3,zorder=3)
            if bool(r.call):
                rob=r.robust_a_to_e; solid=(rob==rob and bool(rob)); ctl=rob!=rob
                ax.add_patch(Rectangle((j-0.40,yy-0.38),0.80,0.76,fill=False,ec=INK2 if ctl else INK,lw=0.9 if solid else 0.6,ls="-" if (solid or ctl) else (0,(2,1.1)),zorder=4))
        # amylin co-detection and reference GPCRs
        am=AM[(AM.dataset==full[d])&(AM.group==g)]
        if len(am): ax.text(4.6,yy,f"{100*am.frac_calcr_ramp.iloc[0]:.2f}",ha="center",va="center",fontsize=4.8,color=INK2)
        sc=AC[(AC.dataset==full[d])&(AC.group==g)&(AC.level=="compartment")&(AC.cls=="sensitivity")]
        if len(sc):
            k,n=int(sc.call.sum()),len(sc); ax.add_patch(Rectangle((5.2,yy-0.2),1.1,0.4,fc="white",ec="#cfc8ba",lw=0.3,zorder=2))
            ax.add_patch(Rectangle((5.2,yy-0.2),1.1*k/n,0.4,fc=BLUE,ec="none",alpha=0.8,zorder=3)); ax.text(6.36,yy,f"{k}/{n}",fontsize=4.3,va="center",ha="left",color=INK2)
    ax.set_xlim(-0.55,6.4); ax.set_ylim(ymax+0.6,-0.6); ax.axis("off")
    for j,gene in enumerate(T4): ax.text(j,-1.0,gene,ha="center",va="bottom",fontsize=6.0,style="italic",fontweight="bold",color=RC[gene])
    ax.text(4.6,-1.0,"CALCR+\nRAMP, %",ha="center",va="bottom",fontsize=4.8,color=INK2,linespacing=1.0)
    ax.text(5.95,-1.0,"GPCRs\ncalled",ha="center",va="bottom",fontsize=4.8,color=INK2,linespacing=1.0)
    ymm=lambda yy: top+(yy+0.6)/(ymax+1.2)*hh
    for kind,t,d,g,yy in rows: bg.text(60.5,ymm(yy),g,ha="right",va="center",fontsize=5.3,color=INK)
    for kind,t,d,y0,y1 in groups:
        c=(ymm(y0)+ymm(y1))/2; glyph(bg,kind,7,c)
        bg.text(13,c-1.3,t,fontsize=5.5,fontweight="bold",va="center"); bg.text(13,c+1.4,d.replace(" (soma)",""),fontsize=5.0,color=INK2,va="center")
        bg.plot([38.5,38.5],[ymm(y0)-1.1,ymm(y1)+1.1],color="#b9b3a7",lw=0.5)
        if kind!="skin": bg.plot([2,118],[ymm(y0)-1.95]*2,color="#e6e2d9",lw=0.4,zorder=-1)
    # legends: colour and size
    cax=ax_mm(fig,64,134.5,34,2.2); cb=fig.colorbar(mpl.cm.ScalarMappable(norm,cmap),cax=cax,orientation="horizontal"); cb.set_ticks([-6,-3,0,2,4]); cb.ax.tick_params(labelsize=4.8,length=1.4,pad=1)
    cb.set_label("log$_2$(detection / background threshold)",fontsize=5.0,labelpad=1.5); cb.outline.set_linewidth(0.35)
    for k,p in enumerate([0.1,1,5,15]):
        bg.scatter([105+k*4.4],[135.6],s=3+40*np.sqrt(min(p,16)/16),color="#d8d2c6",lw=0); bg.text(105+k*4.4,139.2,f"{p:g}",fontsize=4.6,ha="center",color=INK2)
    bg.text(111.5,142.4,"% of cells detecting",fontsize=4.8,ha="center",color=INK2)
    bg.add_patch(Rectangle((64,144.2),2.6,2.6,fill=False,ec=INK,lw=0.9)); bg.text(67.6,145.5,"call, robust",fontsize=4.8,va="center",color=INK2)
    bg.add_patch(Rectangle((84,144.2),2.6,2.6,fill=False,ec=INK,lw=0.6,ls=(0,(2,1.1)))); bg.text(87.6,145.5,"call, not robust",fontsize=4.8,va="center",color=INK2)
    bg.add_patch(Rectangle((107,144.2),2.6,2.6,fill=False,ec=INK2,lw=0.6)); bg.text(110.6,145.5,"control tissue",fontsize=4.8,va="center",color=INK2)
    # ---------------- b robustness of human calls
    letter(fig,"b",122,0,"Robustness of every human call")
    K=R[R.dataset.str.contains("human")&~R.dataset.str.contains("no depth")].copy()
    cr=[("a_2umi","a"),("b_p99","b"),("c_leave_organ_out","c"),("d_ok","d"),("e_ambient_ok","e")]
    K["npass"]=K[[c for c,_ in cr]].fillna(False).astype(bool).sum(1)
    K["fres"]=np.where(K.f_res_n==K.f_res_n,(K.f_res_called==K.f_res_n),np.nan)
    K=K.sort_values(["npass","gene"],ascending=[False,True]).reset_index(drop=True)
    short={"GSE130973 human skin":"skin","GSE197289 human TG":"TG","GSE190442 human spinal cord":"cord","GSE201586 Jung human DRG":"DRG 201586",
           "GSE168243 human DRG":"DRG 168243","GSE310000 human DRG":"DRG 310000","GSE249746 human DRG single-soma":"DRG soma"}
    bx=ax_mm(fig,152,17,29,96); n=len(K)
    for i,r in K.iterrows():
        for j,(c,l) in enumerate(cr+[("fres","f")]):
            v=r[c]; ok=None if v!=v else bool(v)
            if ok is None: bx.text(j,i,"·",ha="center",va="center",fontsize=6,color=MUTED)
            else: bx.scatter([j],[i],s=26,color=TEAL if ok else "white",edgecolor=TEAL if ok else "#bdb6a8",lw=0.6,zorder=3)
        allok=bool(r.robust_a_to_e)
        bx.text(6.3,i,"robust" if allok else "–",fontsize=4.8,va="center",color=TEAL if allok else MUTED,fontweight="bold" if allok else "normal")
        if i%2==0: bx.axhspan(i-0.5,i+0.5,xmin=0,xmax=1,color=PAPER,lw=0,zorder=0)
        bg.text(150.5,17+(i+0.5)/n*96,f"{r.gene} · {short[r.dataset]} · {r.compartment}",ha="right",va="center",fontsize=4.8,color=INK)
    bx.set_xlim(-0.6,7.6); bx.set_ylim(n-0.5,-0.5); bx.axis("off")
    for j,l in enumerate([l for _,l in cr]+["f"]): bx.text(j,-0.9,l,ha="center",va="bottom",fontsize=6,fontweight="bold",color=TEAL)
    leg=[("a","call with ≥2 UMI per cell"),("b","above the 99th percentile"),("c","call with each organ group left out"),("d","above threshold in ≥half of samples"),
         ("e","more cells than ambient RNA predicts"),("f","call at 3 cluster resolutions (DRG)")]
    for k,(l,t) in enumerate(leg):
        bg.text(126,118+4.0*k,l,fontsize=5.4,fontweight="bold",color=TEAL,va="center"); bg.text(129,118+4.0*k,t,fontsize=5.0,color=INK2,va="center")
    bg.scatter([127],[142.5],s=22,color=TEAL,lw=0); bg.text(129,142.5,"pass",fontsize=5.0,va="center",color=INK2)
    bg.scatter([139],[142.5],s=22,color="white",edgecolor="#bdb6a8",lw=0.6); bg.text(141,142.5,"fail",fontsize=5.0,va="center",color=INK2)
    bg.text(149,142.5,"·  not applicable",fontsize=5.0,va="center",color=INK2)
    save(fig,"Fig3")

# ======================================================================= Figure 4: species and positive controls
def fig4():
    S=rd("f4_species_targets.csv"); SE=rd("f4_species_sens.csv"); C=rd("f4_controls.csv"); MH=rd("f4_hidden.csv"); P=rd("f3_map.csv")
    SP=["human","macaque","mouse","guinea pig"]; DSN={"human":"GSE201586 Jung human DRG","macaque":"GSE201585 Jung macaque DRG","mouse":"GSE201653 Jung mouse DRG","guinea pig":"GSE201546 Jung guinea pig DRG"}
    H=140; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    letter(fig,"a",0,0,"GLP1R in DRG nociceptors of four species, one pipeline")
    top,hh=13,40; yc=lambda i: top+(i+0.5)*hh/4
    # phylogeny ((human, macaque), (mouse, guinea pig))
    x0,x1,x2=2,8.5,12
    for a_,b_ in [(0,1),(2,3)]:
        bg.plot([x1,x1],[yc(a_),yc(b_)],color=INK2,lw=0.6); bg.plot([x1,x2],[yc(a_)]*2,color=INK2,lw=0.6); bg.plot([x1,x2],[yc(b_)]*2,color=INK2,lw=0.6)
    bg.plot([x0,x0],[(yc(0)+yc(1))/2,(yc(2)+yc(3))/2],color=INK2,lw=0.6)
    for a_,b_ in [(0,1),(2,3)]: bg.plot([x0,x1],[(yc(a_)+yc(b_))/2]*2,color=INK2,lw=0.6)
    bg.text(5.0,(yc(0)+yc(1))/2-1.0,"primates",fontsize=4.4,color=INK2,ha="center",va="bottom")
    bg.text(5.0,(yc(2)+yc(3))/2-1.0,"rodents",fontsize=4.4,color=INK2,ha="center",va="bottom")
    for i,sp in enumerate(SP):
        bg.add_patch(Circle((x2+1.4,yc(i)),1.1,fc=SPC[sp],ec="white",lw=0.3)); bg.text(x2+3.3,yc(i),sp,fontsize=6.0,fontweight="bold",va="center")
        if i%2==0: bg.add_patch(Rectangle((2,yc(i)-hh/8),179,hh/4,fc=PAPER,ec="none",zorder=-6))
    # a: detection vs threshold
    ax=ax_mm(fig,40,top,62,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for flt,dy,mk,fc in [("class-relative",0.14,"o",RED),("none",-0.14,"s","white")]:
            r=S[(S.species==sp)&(S["filter"]==flt)&(S.group=="nociceptor")&(S.gene=="GLP1R")]
            if not len(r): continue
            r=r.iloc[0]; thr=100*r.null_p95; v=max(100*r.adj,0.002)
            ax.plot([v,thr],[y+dy]*2,color="#e2d9cd",lw=2.6,solid_capstyle="round",zorder=1)
            ax.plot([thr]*2,[y+dy-0.11,y+dy+0.11],color=INK,lw=1.0,zorder=3)
            ax.scatter([v],[y+dy],marker=mk,s=20,facecolor=fc,edgecolor=RED,lw=0.8,zorder=4)
            ax.text(40,y+dy,f"{int(r.det)}/{int(r.n):,}",fontsize=4.7,va="center",ha="right",color=INK2)
    ax.set_xscale("log"); ax.set_xlim(0.0015,45); ax.set_ylim(-0.5,3.5); ax.set_yticks([])
    ax.set_xticks([0.002,0.01,0.1,1,10]); ax.set_xticklabels(["0","0.01","0.1","1","10"]); ax.set_xlabel("Depth-adjusted GLP1R detection (%, log)")
    ax.spines["left"].set_visible(False); ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True)
    ax.text(40,3.58,"detecting/nuclei",fontsize=4.5,ha="right",va="bottom",color=INK2)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=RED,mec=RED,ms=3.8,label="primary (depth filter)"),Line2D([],[],marker="s",ls="",mfc="white",mec=RED,ms=3.6,label="no depth filter"),
                       Line2D([],[],marker="|",ls="",color=INK,ms=6,mew=1.0,label="background threshold")],loc="upper center",bbox_to_anchor=(0.45,-0.2),ncol=3,fontsize=5.0,columnspacing=1.0,handletextpad=0.3)
    # b: reference GPCRs called
    letter(fig,"b",104,0,"Sensitivity"); ax=ax_mm(fig,110,top,24,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for flt,dy,al in [("class-relative",0.14,0.95),("none",-0.14,0.45)]:
            g=SE[(SE.species==sp)&(SE["filter"]==flt)]
            if not len(g): continue
            k,n=int(g.call.sum()),len(g)
            ax.barh(y+dy,n,height=0.24,color="white",edgecolor="#cfc8ba",lw=0.4); ax.barh(y+dy,k,height=0.24,color=SPC[sp],alpha=al,lw=0)
            ax.text(n+0.6,y+dy,f"{k}/{n}",va="center",fontsize=4.7,color=INK2)
    ax.set_xlim(0,21); ax.set_ylim(-0.5,3.5); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Known DRG GPCRs called\nin nociceptors",fontsize=5.6); ax.set_xticks([0,8,16])
    # c: largest undetected fraction
    letter(fig,"c",140,0,"Upper bound"); ax=ax_mm(fig,146,top,34,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for suf,dy,mk,fc in [("",0.14,"o",SPC[sp]),(" no depth filter",-0.14,"s","white")]:
            r=MH[(MH.dataset==DSN[sp]+suf)&(MH.compartment=="nociceptor")]
            if not len(r): continue
            v=100*r.max_hidden_fraction.iloc[0]
            ax.plot([0.03,v],[y+dy]*2,color=SPC[sp],lw=1.0,alpha=0.6); ax.scatter([v],[y+dy],marker=mk,s=20,facecolor=fc,edgecolor=SPC[sp],lw=0.8,zorder=3)
            ax.text(v*1.8,y+dy,f"{v:.2g}%",va="center",fontsize=4.8,color=INK2)
    ax.set_xscale("log"); ax.set_xlim(0.03,200); ax.set_ylim(-0.5,3.5); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([0.1,1,10,100]); ax.set_xticklabels(["0.1","1","10","100"]); ax.set_xlabel("Nociceptors that could hide\nβ-cell-level GLP1R (%, log)",fontsize=5.6)
    ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True)
    # d: mouse hindbrain clusters
    letter(fig,"d",0,72,"Positive control: Glp1r in mouse hindbrain clusters")
    ax=ax_mm(fig,14,82,100,40)
    hb=C[(C.dataset=="GSE168737 mouse hindbrain")&(C.level=="subtype")].copy(); hb=hb.sort_values("adj",ascending=False).reset_index(drop=True)
    xs=np.arange(len(hb))
    for x,r in hb.iterrows():
        c=RED if r.call else "#cfc8ba"
        ax.plot([x,x],[0,100*r.adj],color=c,lw=1.2,zorder=2); ax.scatter([x],[100*r.adj],s=6+np.sqrt(r.n)*1.2,color=c,edgecolor="white",lw=0.4,zorder=3)
        ax.plot([x-0.35,x+0.35],[100*r.null_p95]*2,color=INK,lw=0.9,zorder=4)
    ax.set_xticks(xs); ax.set_xticklabels([g.replace("cl","") for g in hb.group],fontsize=4.6); ax.set_xlabel("Hindbrain cluster (ordered by detection)",fontsize=5.6)
    ax.set_ylabel("Glp1r detected (%)"); ax.set_xlim(-0.8,len(hb)-0.2); clean(ax)
    top_=hb.iloc[0]; ax.annotate(f"{100*top_.adj:.1f}% of {int(top_.n)} nuclei\nthreshold {100*top_.null_p95:.2f}%",xy=(0.3,100*top_.adj),xytext=(2.2,100*top_.adj-1.2),fontsize=5.0,va="top",
                                arrowprops=dict(arrowstyle="-",lw=0.4,color=INK2))
    ax.text(len(hb)-1,100*hb.adj.max()*0.98,f"{int(hb.call.sum())} of {len(hb)} clusters called",fontsize=5.2,ha="right",va="top",color=RED,fontweight="bold")
    ax.legend(handles=[Line2D([],[],marker="o",ls="",color=RED,ms=3.5,label="called"),Line2D([],[],marker="o",ls="",color="#cfc8ba",ms=3.5,label="not called"),
                       Line2D([],[],marker="_",ls="",color=INK,ms=6,mew=1,label="threshold"),Line2D([],[],marker="o",ls="",color="#cfc8ba",ms=2,label="size: nuclei")],
              loc="center right",bbox_to_anchor=(1.0,0.55),fontsize=5.0)
    # e: control ladder
    letter(fig,"e",122,72,"Controls and ganglia, same rule"); ax=ax_mm(fig,146,82,34,40)
    items=[("human islet β","GSE202491 human islet","beta",True),("human islet δ","GSE202491 human islet","delta",True),("mouse islet","GSE313095 mouse islet","all cells",True),
           ("mouse hindbrain cl25","GSE168737 mouse hindbrain","cl25",True),("mouse nodose","GSE185173 mouse nodose","vagal sensory neuron",False),
           ("mouse TG noc.","GSE197289 mouse TG","nociceptor",False),("human TG noc.","GSE197289 human TG","nociceptor",False)]
    yy=np.arange(len(items))[::-1]
    for y,(lab,ds,grp,ctl) in zip(yy,items):
        r=C[(C.dataset==ds)&(C.group==grp)]
        if not len(r): r=P[(P.dataset==ds)&(P.group==grp)&(P.gene=="GLP1R")]
        r=r.iloc[0]; v=max(100*r.adj,0.003); t=100*r.null_p95; c=RED if bool(r.call) else "#cfc8ba"
        ax.plot([0.003,v],[y,y],color=c,lw=2.4,solid_capstyle="butt"); ax.plot([t,t],[y-0.32,y+0.32],color=INK,lw=0.9)
        ax.text(max(v,t)*1.6,y,f"{100*r.adj:.2f}%",va="center",fontsize=4.8,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels([i[0] for i in items],fontsize=5.3); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xscale("log"); ax.set_xlim(0.003,400); ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0.01","0.1","1","10","100"]); ax.set_xlabel("GLP1R detected (%, log)",fontsize=5.6)
    ax.axhline(2.5,color="#cfc8ba",lw=0.5,ls=(0,(2,1.5))); ax.text(0.0035,2.40,"positive controls ↑",fontsize=4.5,ha="left",va="top",color=INK2)
    save(fig,"Fig4")

# ======================================================================= Figure 5: robustness of positive calls
from scipy.cluster.hierarchy import linkage, leaves_list
def fig5():
    P=rd("f5_persample.csv"); PS=rd("f5_persample_subclusters.csv"); R=rd("f5_criteria.csv"); MK=rd("f5_subtype_markers.csv"); SC=rd("f5_subtype_calls.csv")
    H=150; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    # ---------------- a per-sample
    letter(fig,"a",0,0,"Per-sample detection of the strongest calls")
    ax=ax_mm(fig,14,9,74,36)
    calls=[("GIPR","GSE190442 human spinal cord","non-neuronal","GIPR\ncord\nnon-neuronal"),("GIPR","GSE190442 human spinal cord","dorsal-horn neuron","GIPR\ncord\ndorsal horn"),
           ("GCGR","GSE201585 Jung macaque DRG","nociceptor","GCGR\nmacaque DRG\nnociceptor"),("GCGR","GSE310000 human DRG","nociceptor","GCGR\nDRG 310000\nnociceptor"),
           ("GCGR","GSE168243 human DRG","nociceptor","GCGR\nDRG 168243\nnociceptor")]
    lab=[]
    for i,(g,ds,cp,l) in enumerate(calls):
        t=P[(P.gene==g)&(P.dataset==ds)&(P.compartment==cp)].reset_index(drop=True)
        ax.axvspan(i-0.45,i+0.45,color=PAPER,lw=0,zorder=0)
        xs=i+(np.linspace(-0.3,0.3,len(t)) if len(t)>1 else np.zeros(1))
        for x,r in zip(xs,t.itertuples()):
            ax.plot([x-0.05,x+0.05],[100*r.p95]*2,color=INK2,lw=0.8,zorder=2); ax.plot([x,x],[100*r.p95,100*r.adj],color=RC[g],lw=0.5,alpha=0.5,zorder=2)
            ax.scatter([x],[100*r.adj],s=5+np.sqrt(r.n)*0.35,facecolor=RC[g] if r.above else "white",edgecolor=RC[g],lw=0.7,zorder=3)
        lab.append(l+f"\n{int(t.above.sum())}/{len(t)} above")
    ax.set_xticks(range(len(calls))); ax.set_xticklabels(lab,fontsize=4.8,linespacing=1.05); ax.tick_params(axis="x",length=0)
    ax.set_ylabel("Detected per sample (%)"); ax.set_ylim(-1,34); ax.set_xlim(-0.55,len(calls)-0.45); ax.grid(axis="y",color=GRID,lw=0.45); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=INK2,mec=INK2,ms=3.3,label="above its own threshold"),Line2D([],[],marker="o",ls="",mfc="white",mec=INK2,ms=3.3,label="below"),
                       Line2D([],[],marker="_",ls="",color=INK2,ms=5,mew=0.8,label="sample threshold")],loc="upper right",fontsize=4.8,handletextpad=0.3)
    # ---------------- macaque subclusters: shared column order for b and c
    mk=MK[MK.dataset=="GSE201585 Jung macaque DRG"].set_index("ncl")
    MARK=["SCN10A","PRDM12","TRPV1","TRPA1","CALCA","TAC1","NTRK1","SST","OSMR","NPPB","TRPM8","PIEZO2","NTRK2","NTRK3","PVALB","NEFH","TH","P2RX3"]
    MARK=[g for g in MARK if g in mk.columns and mk[g].notna().all()]
    Z=mk[MARK].fillna(0).values; order=[mk.index[i] for i in leaves_list(linkage(Z,"average",metric="correlation"))]
    nc=len(order); X0,W=100,80
    letter(fig,"b",92,0,"Macaque GCGR by library and neuronal subcluster")
    mq=PS[(PS.dataset.str.contains("macaque"))&(PS.gene=="GCGR")]
    libs=sorted(mq["sample"].unique()); hb=ax_mm(fig,X0,12,W,30)
    M=np.full((len(libs),nc),np.nan)
    for i,lb in enumerate(libs):
        for j,c in enumerate(order):
            r=mq[(mq["sample"]==lb)&(mq.ncl==c)]
            if len(r) and r.n.sum()>=8: M[i,j]=100*r.det.sum()/r.n.sum()
    cm=mpl.colors.LinearSegmentedColormap.from_list("tl",["#ffffff","#cfe9e4","#5fb8aa",TEAL,"#00473f"])
    hb.add_patch(Rectangle((-0.5,-0.5),nc,len(libs),fc="#f1eee8",hatch="////",ec="#ddd7cb",lw=0,zorder=-1))
    im=hb.imshow(np.ma.masked_invalid(M),cmap=cm,vmin=0,vmax=100,aspect="auto",interpolation="nearest",zorder=1)
    for i in range(len(libs)+1): hb.axhline(i-0.5,color="white",lw=0.6)
    for j in range(nc+1): hb.axvline(j-0.5,color="white",lw=0.6)
    hb.set_yticks(range(len(libs))); hb.set_yticklabels([l.replace("GSM6068","…") for l in libs],fontsize=4.8); hb.set_xticks([]); hb.tick_params(length=0)
    for s in hb.spines.values(): s.set_visible(False)
    allp=mq.groupby("sample").agg(n=("n","sum"),det=("det","sum"))
    for i,lb in enumerate(libs):
        v=100*allp.det[lb]/allp.n[lb]; hb.text(nc-0.2,i,f"{v:.1f}%",fontsize=4.7,va="center",ha="left",color=TEAL if v>5 else INK2,fontweight="bold" if v>5 else "normal")
    hb.text(nc-0.2,-0.9,"all neurons",fontsize=4.5,ha="left",va="bottom",color=INK2); hb.set_xlim(-0.5,nc-0.5)
    hb.set_ylabel("Library (GSM6068…)",fontsize=5.2)
    j7=order.index("n7") if "n7" in order else None
    cax=ax_mm(fig,X0,4.5,22,1.8); cb=fig.colorbar(im,cax=cax,orientation="horizontal"); cb.set_ticks([0,50,100]); cb.ax.tick_params(labelsize=4.5,length=1.2,pad=0.8)
    cb.outline.set_linewidth(0.3); bg.text(X0+23.5,5.4,"% of neurons with GCGR   (hatched: <8 neurons of that subcluster in the library)",fontsize=4.5,va="center",color=INK2)
    # ---------------- c subtype identity (same columns)
    letter(fig,"c",92,48,"Identity of macaque neuronal subclusters")
    dp=ax_mm(fig,X0,57,W,74)
    rows=MARK+["","GLP1R","GIPR","GCGR"]; ny=len(rows)
    for j,c in enumerate(order):
        for i,g in enumerate(rows):
            if g=="": continue
            if g in T4:
                r=SC[(SC.dataset=="GSE201585 Jung macaque DRG")&(SC.group==c)&(SC.gene==g)]
                if not len(r): continue
                r=r.iloc[0]; v=r.adj; col=RC[g]; s=4+90*np.sqrt(min(v,0.6)/0.6)
                dp.scatter([j],[i],s=s,color=col,alpha=0.9,edgecolor=INK if r.call else "none",lw=0.6,zorder=3)
            else:
                v=mk.loc[c,g]; dp.scatter([j],[i],s=2+38*v,color=mpl.cm.Greys(0.25+0.65*v),lw=0,zorder=3)
    dp.set_xlim(-0.5,nc-0.5); dp.set_ylim(ny-0.5,-0.5)
    dp.set_yticks([i for i,g in enumerate(rows) if g]); dp.set_yticklabels([g for g in rows if g],fontsize=4.8,style="italic"); dp.tick_params(length=0)
    dp.set_xticks(range(nc)); dp.set_xticklabels([f"{c}\n{int(mk.loc[c,'n'])}" for c in order],fontsize=4.2,linespacing=1.0)
    for s in dp.spines.values(): s.set_visible(False)
    dp.axhline(len(MARK),color="#cfc8ba",lw=0.5)
    for j in range(nc):
        if j%2==0: dp.axvspan(j-0.5,j+0.5,color=PAPER,lw=0,zorder=0)
    if j7 is not None:
        for a_ in (hb,dp): a_.add_patch(Rectangle((j7-0.5,-0.5),1,(len(libs) if a_ is hb else ny),fill=False,ec=RED,lw=0.9,zorder=6))
        bg.text(X0+(j7+0.5)/nc*W+1.2,54.2,f"{order[j7]}: SST+ OSMR+ TRPA1+ itch-type subcluster; GCGR in 165 of 311 neurons",fontsize=4.8,color=RED,va="center",ha="left" if j7<nc/2 else "right")
    bg.text(X0+W/2,H-9.5,"Subcluster and number of neurons",fontsize=5.2,ha="center",color=INK2)
    bg.text(X0+W+0.8,57+(len(MARK)+2.5)/ny*74,"detection\n(outline:\ncalled)",fontsize=4.4,color=INK2,va="center")
    bg.text(X0+W+0.8,57+(len(MARK)/2)/ny*74,"fraction\nexpressing\nmarker",fontsize=4.4,color=INK2,va="center")
    # ---------------- d ambient RNA
    letter(fig,"d",0,58,"Observed against ambient RNA (empty droplets)")
    ax=ax_mm(fig,40,68,46,24)
    rr=R.dropna(subset=["e2_exp"]); rr=rr[~rr.dataset.str.contains("no depth")].reset_index(drop=True)
    labs=[f"{r.gene} · {'macaque' if 'macaque' in r.dataset else 'DRG '+r.dataset.split(' ')[0][3:]} · {r.compartment}" for r in rr.itertuples()]
    yy=np.arange(len(rr))[::-1]
    for y,r in zip(yy,rr.itertuples()):
        ax.plot([r.e2_exp,r.e2_obs],[y,y],color="#d8d2c6",lw=2.2,solid_capstyle="round",zorder=1)
        ax.scatter([r.e2_exp],[y],s=22,color="white",edgecolor=XC,lw=0.8,zorder=2); ax.scatter([r.e2_obs],[y],s=24,color=RC[r.gene],edgecolor="white",lw=0.5,zorder=3)
        ax.text(max(r.e2_obs,r.e2_exp)*1.25,y,f"×{r.e2_obs/r.e2_exp:.2f}",fontsize=4.9,va="center",color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(labs,fontsize=4.9); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xscale("log"); ax.set_xlim(20,4000); ax.set_xticks([30,100,300,1000,3000]); ax.set_xticklabels(["30","100","300","1,000","3,000"]); ax.set_xlabel("Detecting cells",fontsize=5.4)
    ax.set_ylim(-0.6,len(rr)-0.4); clean(ax,left=False)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=INK2,mec="white",ms=3.6,label="observed"),Line2D([],[],marker="o",ls="",mfc="white",mec=XC,ms=3.4,label="expected from ambient RNA, worst case")],
              loc="lower left",bbox_to_anchor=(-0.75,1.0),ncol=2,fontsize=4.8,handletextpad=0.2)
    # ---------------- e clustering resolution
    letter(fig,"e",0,102,"Calls at three clustering resolutions")
    ax=ax_mm(fig,46,111,24,34)
    DC=rdall("deep_calls.csv"); DC=DC[~DC.dataset.str.contains("no depth")]; DC["res"]=DC.tag.str.replace("res","")
    hit=DC[DC.call&DC.gene.isin(["GIPR","GCGR","CALCR"])][["dataset","group","gene"]].drop_duplicates()
    hit=hit.sort_values(["gene","dataset","group"]).reset_index(drop=True)
    labs=[f"{r.gene} · {'macaque' if 'macaque' in r.dataset else 'DRG '+r.dataset.split(' ')[0][3:]} · {r.group}" for r in hit.itertuples()]
    yy=np.arange(len(hit))[::-1]; RES=["0.5","1.0","2.0"]
    for y,r in zip(yy,hit.itertuples()):
        k_=0
        for k,res in enumerate(RES):
            q=DC[(DC.dataset==r.dataset)&(DC.group==r.group)&(DC.gene==r.gene)&(DC.res==res)]
            if not len(q): ax.text(k,y,"·",ha="center",va="center",color=MUTED,fontsize=6); continue
            ok=bool(q.call.iloc[0]); k_+=ok
            ax.scatter([k],[y],s=22,color=RC[r.gene] if ok else "white",edgecolor=RC[r.gene] if ok else "#bdb6a8",lw=0.6,zorder=3)
    g=DC[DC.gene=="GLP1R"]; ax.text(-0.5,len(hit)+0.1,f"GLP1R: called in {int(g.call.sum())} of {len(g)} compartment × resolution tests",fontsize=4.9,color=RED,fontweight="bold",va="bottom")
    ax.set_yticks(yy); ax.set_yticklabels(labs,fontsize=4.7); ax.tick_params(length=0); ax.set_xticks([0,1,2]); ax.set_xticklabels(RES)
    ax.set_xlim(-0.5,2.5); ax.set_ylim(-0.6,len(hit)+0.9); ax.set_xlabel("Leiden resolution",fontsize=5.4)
    for s_ in ax.spines.values(): s_.set_visible(False)
    for j in range(3): ax.axvspan(j-0.4,j+0.4,color=PAPER,lw=0,zorder=0)
    save(fig,"Fig5")

if __name__=="__main__":
    which=[a for a in sys.argv[1:] if a in "12345"] or ["1","2","3","4","5"]
    for w in which: {"1":fig1,"2":fig2,"3":fig3,"4":fig4,"5":fig5}[w]()
