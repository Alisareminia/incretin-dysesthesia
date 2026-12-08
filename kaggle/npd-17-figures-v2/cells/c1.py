# --- setup, style, drawing primitives ---
import glob, json, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Ellipse, Rectangle, Polygon, PathPatch, Wedge
from matplotlib.path import Path
from matplotlib.lines import Line2D
IN=sorted(glob.glob("/kaggle/input/**/fig_text.json",recursive=True))[0].rsplit("/",1)[0]
rd=lambda n: pd.read_csv(f"{IN}/{n}"); TXT=json.load(open(f"{IN}/fig_text.json"))
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","Arial","DejaVu Sans"],"font.size":7,"axes.labelsize":7,
 "xtick.labelsize":6.3,"ytick.labelsize":6.3,"axes.linewidth":0.55,"xtick.major.width":0.55,"ytick.major.width":0.55,"xtick.major.size":2.4,"ytick.major.size":2.4,
 "xtick.minor.size":1.4,"ytick.minor.size":1.4,"axes.spines.top":False,"axes.spines.right":False,"legend.fontsize":6.2,"legend.frameon":False,
 "pdf.fonttype":42,"savefig.dpi":300,"figure.dpi":170,"axes.titlesize":7,"axes.titleweight":"bold","axes.titlelocation":"left"})
MM=1/25.4; INK,INK2,MUTED,GRID,PAPER="#1a1a1a","#55534e","#9b9993","#e7e6e1","#f6f5f1"
C={"semaglutide":"#3C5488","tirzepatide":"#00897B","retatrutide":"#D6492F","orforglipron":"#B8860B","mazdutide":"#7E6148",
   "liraglutide":"#8491B4","dulaglutide":"#91D1C2","exenatide":"#B09C85","placebo":"#BDBDB8","other":"#9b9993"}
OK,BAD,NOM="#2E7D32","#B23B2B","#6d6b66"
MK={"semaglutide":"o","tirzepatide":"D","retatrutide":"^","orforglipron":"s","mazdutide":"v","dulaglutide":"P","liraglutide":"X"}
SYM=dict(fontfamily="DejaVu Sans")
def letter(ax,s,x=-0.14,y=1.03): ax.text(x,y,s,transform=ax.transAxes,fontsize=9.5,fontweight="bold",va="bottom",ha="left")
def title(ax,s,x=0.0,y=1.03,**k): ax.text(x,y,s,transform=ax.transAxes,fontsize=6.8,fontweight="bold",va="bottom",ha="left",color=INK,**k)
def pfmt(p): return "P < 0.001" if p<0.001 else f"P = {p:.3f}" if p<0.01 else f"P = {p:.2f}"
def rail(ax): return mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData)
def save(fig,name):
    for ext in ["png","pdf"]: fig.savefig(f"{name}.{ext}",bbox_inches="tight")
    fig.savefig(f"{name}.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"})
def zebra(ax,n,every=2,color="#f3f2ee"):
    for y in range(n):
        if y%every==0: ax.axhspan(y-0.5,y+0.5,color=color,zorder=0,lw=0)
def logax(ax,lo,hi,label,ticks=None):
    ax.set_xscale("log"); ax.set_xlim(lo,hi); ax.set_xlabel(label)
    ticks=ticks or [t for t in [0.01,0.1,1,10,100] if lo<=t<=hi]; ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
# ---- schematic glyphs (data units of a schematic axis) ----
def person(ax,x,y,s=1.0,c="#8a877f"):
    ax.add_patch(Circle((x,y+1.55*s),0.55*s,color=c,lw=0)); ax.add_patch(FancyBboxPatch((x-0.75*s,y-0.4*s),1.5*s,1.45*s,boxstyle=f"round,pad=0,rounding_size={0.6*s}",color=c,lw=0))
def pen(ax,x,y,L=7,c=INK2,band="#3C5488"):
    ax.add_patch(FancyBboxPatch((x,y-0.55),L,1.1,boxstyle="round,pad=0,rounding_size=0.5",fc="white",ec=c,lw=0.6))
    ax.add_patch(Rectangle((x+L*0.62,y-0.55),L*0.16,1.1,fc=band,ec="none")); ax.plot([x-1.4,x],[y,y],color=c,lw=0.6)
    ax.add_patch(Rectangle((x+L,y-0.35),0.8,0.7,fc=c,ec="none"))
def docs(ax,x,y,w=6,h=7.5,n=4,c="#b9b7b0"):
    for k in range(n)[::-1]:
        xx,yy=x+k*0.9,y+k*0.9; ax.add_patch(Rectangle((xx,yy),w,h,fc="white",ec=c,lw=0.6))
        if k==0:
            for j in range(5): ax.plot([xx+0.9,xx+w-0.9-(j==4)*1.8],[yy+h-1.5-j*1.15]*2,color=c,lw=0.6)
def check(ax,x,y,r=1.9,ok=True,nominal=False):
    col=NOM if nominal else (OK if ok else BAD)
    ax.add_patch(Circle((x,y),r,fc=col,ec="none"))
    ax.text(x,y-0.05,"○" if nominal else ("✓" if ok else "✕"),ha="center",va="center",color="white",fontsize=6.5,fontweight="bold",**SYM)
print("inputs:",IN)
# ---- shared texture helpers + label QA (used by all figures) ----
from matplotlib.colors import LinearSegmentedColormap, to_rgb
def grad(ax,patch,c1,c2,vertical=True,alpha=1.0,z=1):
    ax.add_patch(patch); patch.set_facecolor("none"); patch.set_zorder(z+0.1)
    x0,y0,w,h=patch.get_extents().transformed(ax.transData.inverted()).bounds
    g=np.linspace(0,1,64).reshape(-1,1) if vertical else np.linspace(0,1,64).reshape(1,-1)
    im=ax.imshow(g,extent=[x0,x0+w,y0,y0+h],origin="lower",cmap=LinearSegmentedColormap.from_list("g",[c1,c2]),aspect="auto",alpha=alpha,zorder=z,interpolation="bicubic"); im.set_clip_path(patch); return patch
def stipple(ax,cx,cy,rx,ry,n,c,s=0.6,seed=0,z=3):
    r=np.random.default_rng(seed); t=r.uniform(0,2*np.pi,n); rr=np.sqrt(r.uniform(0,1,n)); ax.scatter(cx+rx*rr*np.cos(t),cy+ry*rr*np.sin(t),s=s,color=c,lw=0,zorder=z)
def person3(ax,x,y,s,c):
    lt=tuple(min(1,v*1.25) for v in to_rgb(c))
    grad(ax,Circle((x,y+2.05*s),0.66*s,ec="white",lw=0.3),c,lt,z=4)
    grad(ax,FancyBboxPatch((x-1.25*s,y-0.55*s),2.5*s,1.9*s,boxstyle=f"round,pad=0,rounding_size={1.1*s}",ec="white",lw=0.3),c,lt,z=4)
def panelbg(ax,c1="#fbfaf7",c2="#f3f1ea"):
    p=FancyBboxPatch((0,0),1,1,boxstyle="round,pad=0,rounding_size=0.02",transform=ax.transAxes,fc="none",ec="none")
    ax.add_patch(p); im=ax.imshow(np.linspace(0,1,64).reshape(-1,1),extent=[0,1,0,1],transform=ax.transAxes,cmap=LinearSegmentedColormap.from_list("bg",[c2,c1]),aspect="auto",zorder=-5,origin="lower"); im.set_clip_path(p)
def icon(fig,ax,kind,x=0.0,y=1.02,size=4.2):
    """small drawn icon whose LEFT edge sits at the axes-fraction anchor x"""
    bb=ax.get_position(); W,H=fig.get_size_inches()
    w=size*MM/W; h=size*MM/H; ia=fig.add_axes([bb.x0+x*bb.width,bb.y0+y*bb.height-0.12*h,w,h]); ia.set_xlim(0,10); ia.set_ylim(0,10); ia.axis("off")
    c=C["semaglutide"]
    if kind=="form":
        ia.add_patch(Rectangle((2,0.5),6.5,9,fc="white",ec=INK2,lw=0.6)); ia.add_patch(Rectangle((2,8),6.5,1.5,fc=c,ec="none"))
        for k in range(4): ia.plot([3,7.5],[6.5-k*1.5]*2,color=MUTED,lw=0.6)
    elif kind=="filter":
        ia.add_patch(Polygon([(0.5,9),(9.5,9),(6,4.5),(6,0.8),(4,1.8),(4,4.5)],closed=True,fc="#c3cce2",ec=INK2,lw=0.6))
    elif kind=="clock":
        ia.add_patch(Circle((5,4.6),4.2,fc="white",ec=INK2,lw=0.7)); ia.plot([5,5],[4.6,7.6],color=INK,lw=0.8); ia.plot([5,7.2],[4.6,4.6],color=INK,lw=0.8); ia.add_patch(Rectangle((4.2,8.9),1.6,1.0,fc=INK2,ec="none"))
    elif kind=="pen":
        ia.add_patch(FancyBboxPatch((1.2,4),6.6,2.2,boxstyle="round,pad=0,rounding_size=1",fc="white",ec=INK2,lw=0.6)); ia.add_patch(Rectangle((5,4),1,2.2,fc=c,ec="none")); ia.plot([0,1.2],[5.1,5.1],color=INK2,lw=0.6); ia.add_patch(FancyBboxPatch((7.8,4.2),1.8,1.8,boxstyle="round,pad=0,rounding_size=0.6",fc=c,ec=INK2,lw=0.5))
    elif kind=="calendar":
        ia.add_patch(Rectangle((1,1),8,7.5,fc="white",ec=INK2,lw=0.6)); ia.add_patch(Rectangle((1,7),8,1.5,fc=BAD,ec="none"))
        for i_ in range(3):
            for j_ in range(3): ia.add_patch(Rectangle((2+i_*2.3,1.8+j_*1.6),1.3,0.9,fc="#d9d6ce",ec="none"))
    elif kind=="db":
        for k in range(3):
            y0=1+k*2.8; ia.add_patch(Rectangle((2,y0),6,2.2,fc=["#dfe4ef","#c3cce2","#97a6cb"][k],ec=INK2,lw=0.5)); ia.add_patch(Ellipse((5,y0+2.2),6,1.4,fc=["#dfe4ef","#c3cce2","#97a6cb"][k],ec=INK2,lw=0.5))
    elif kind=="cell":
        ia.add_patch(Circle((5,5),4.2,fc="#dfe6f4",ec=c,lw=0.7)); ia.add_patch(Circle((5,5),1.6,fc=c,ec="none"))
    elif kind=="rct":
        ia.add_patch(Circle((3,5),2.2,fc="white",ec=INK,lw=0.7)); ia.text(3,5,"R",ha="center",va="center",fontsize=4,fontweight="bold")
        for yy in (8,5,2): ia.plot([5.2,9.5],[5,yy],color=INK,lw=0.6)
    elif kind=="restart":
        ia.add_patch(Rectangle((1,2),2,6,fc=INK2,ec="none")); ia.add_patch(Rectangle((4,2),2,6,fc=INK2,ec="none")); ia.add_patch(Polygon([(7,2),(7,8),(10,5)],fc=C["semaglutide"],ec="none"))
    return ia
def title_icon(fig,ax,s,kind,x,y,size=4.2):
    icon(fig,ax,kind,x=x,y=y,size=size); bb=ax.get_position(); W,_=fig.get_size_inches()
    title(ax,s,x=x+(size*MM/W*1.3)/bb.width,y=y)
def qa(fig,name):
    fig.canvas.draw(); r=fig.canvas.get_renderer(); W,H=fig.bbox.width,fig.bbox.height
    T_=[t for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text().strip() and (t.get_alpha() is None or t.get_alpha()>0)]
    B_=[(t,mpl.text.Text.get_window_extent(t,r)) for t in T_]; n_=0
    B_=[(t,b) for t,b in B_ if b.x1>0 and b.y1>0 and b.x0<W and b.y0<H or not isinstance(t.axes,type(None))]
    for i_ in range(len(B_)):
        t1,b1=B_[i_]
        for t2,b2 in B_[i_+1:]:
            if (t1.get_rotation()%180!=0 and t2.get_rotation()%180!=0): continue
            ox=min(b1.x1,b2.x1)-max(b1.x0,b2.x0); oy=min(b1.y1,b2.y1)-max(b1.y0,b2.y0)
            if ox>1.5 and oy>1.5: print(f"[{name}] OVERLAP: {t1.get_text()!r} <-> {t2.get_text()!r}"); n_+=1
    print(f"[{name}] text QA issues: {n_}")
