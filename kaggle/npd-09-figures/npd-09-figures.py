# NPD-09: figures (plot-only; reads saved outputs of npd-03/04/06/07/08)
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","colorspacious"],check=False)
import glob, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from scipy.special import expit
from statsmodels.stats.proportion import proportion_confint
def f(name): return glob.glob(f"/kaggle/input/**/{name}",recursive=True)[0]
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Liberation Sans","DejaVu Sans"],"font.size":7,"axes.labelsize":7,
 "axes.titlesize":7,"xtick.labelsize":6.5,"ytick.labelsize":6.5,"axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,
 "xtick.major.size":2.5,"ytick.major.size":2.5,"axes.spines.top":False,"axes.spines.right":False,"legend.fontsize":6.5,"legend.frameon":False,
 "pdf.fonttype":42,"savefig.dpi":300})
MM=1/25.4
INK,INK2,MUTED,GRID="#0b0b0b","#52514e","#9a9a9a","#e6e6e3"
C={"semaglutide":"#3C5488","tirzepatide":"#00897B","retatrutide":"#D6492F","orforglipron":"#B8860B","mazdutide":"#7E6148",
   "liraglutide":"#8491B4","dulaglutide":"#91D1C2","exenatide":"#B09C85","placebo":"#C8C8C8","other":"#9a9a9a"}
# --- palette check: CVD-simulated deltaE between the 5 key hues (OKLab-like via CAM02-UCS) ---
try:
    from colorspacious import cspace_convert, deltaE
    keys=["semaglutide","tirzepatide","retatrutide","orforglipron","mazdutide"]
    rgb={k:np.array(mpl.colors.to_rgb(C[k])) for k in keys}
    print("pair, deltaE normal / deuteranomaly / protanomaly (CAM02-UCS)")
    for i,a in enumerate(keys):
        for b in keys[i+1:]:
            row=[deltaE(rgb[a],rgb[b],input_space="sRGB1")]
            for t in ["deuteranomaly","protanomaly"]:
                sim={"name":"sRGB1+CVD","cvd_type":t,"severity":100}
                row.append(deltaE(cspace_convert(rgb[a],sim,"sRGB1").clip(0,1),cspace_convert(rgb[b],sim,"sRGB1").clip(0,1),input_space="sRGB1"))
            print(f"  {a}-{b}: "+" / ".join(f"{x:.1f}" for x in row))
except Exception as e: print("palette check skipped",e)
def letter(ax,s,x=-0.16,y=1.04): ax.text(x,y,s,transform=ax.transAxes,fontsize=9,fontweight="bold",va="bottom",ha="left")
def pfmt(p): return "P < 0.001" if p<0.001 else f"P = {p:.3f}" if p<0.01 else f"P = {p:.2f}"
def save(fig,name):
    for ext in ["png","pdf"]: fig.savefig(f"{name}.{ext}",bbox_inches="tight")
    fig.savefig(f"{name}.tiff",dpi=600,bbox_inches="tight",pil_kwargs={"compression":"tiff_lzw"}); plt.close(fig)
A=pd.read_csv(f("arms.csv")); M=pd.read_csv(f("model_results.csv"),index_col=0); H2=pd.read_csv(f("h2_arms.csv"))
def mod(label): return M[M.model==label]
# ================= FIGURE 1: trials =================
fig=plt.figure(figsize=(183*MM,150*MM))
gs=fig.add_gridspec(2,2,left=0.07,right=0.98,top=0.95,bottom=0.07,wspace=0.62,hspace=0.48)
# a: schematic
ax=fig.add_subplot(gs[0,0]); ax.set_xlim(-2,104); ax.set_ylim(0,100); ax.axis("off"); letter(ax,"a",-0.05)
def box(x,y,w,h,txt,fc,ec,fs=6.3,bold=False):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.6,rounding_size=2.2",fc=fc,ec=ec,lw=0.7))
    ax.text(x+w/2,y+h/2,txt,ha="center",va="center",fontsize=fs,color=INK,fontweight="bold" if bold else "normal",linespacing=1.25)
src=[(80,"ClinicalTrials.gov results\n509 incretin trials, 1,741 arms\n26 trials list a sensory term"),
     (48,"FAERS 2018Q1–2026Q3\n12.67 million deduplicated reports\n179,561 single-incretin reports"),
     (16,"Human DRG snRNA-seq (3 GEO sets)\n158,541 nuclei\nGLP1R, GIPR, GCGR")]
for y,t in src: box(-1,y-8,46,16,t,"#f4f4f2","#b9b8b2",fs=5.5)
hyp=[(90,"H1 semaglutide dose–response","supported","#2e7d32"),(75,"H2 class beyond weight loss","not supported","#b23b2b"),
     (60,"H3 tirzepatide < semaglutide (trials)","nominal","#52514e"),(40,"H4 same contrast in FAERS","nominal","#52514e"),
     (12,"H5 GLP1R in DRG neurons","not supported","#b23b2b")]
for y,t,s,c in hyp:
    box(53,y-5.5,48,11,"",  "#ffffff","#b9b8b2")
    ax.text(54.5,y+1.6,t,fontsize=5.8,va="center",color=INK); ax.text(54.5,y-2.6,s,fontsize=5.8,va="center",color=c,fontweight="bold")
for (ys,yh) in [(80,90),(80,75),(80,60),(48,40),(16,12)]:
    ax.add_patch(FancyArrowPatch((46.5,ys),(52.3,yh),arrowstyle="-|>",mutation_scale=6,lw=0.6,color=MUTED,connectionstyle="arc3,rad=0"))
ax.text(50,-2,"Pre-registered 2026-11-25; fixed-sequence testing H1→H4",ha="center",fontsize=6,color=INK2,style="italic")
# b: semaglutide dose-response
ax=fig.add_subplot(gs[0,1]); letter(ax,"b")
def tier(r):
    if r.molecule=="placebo": return 0
    d=r.dose_mg
    if np.isnan(d): return np.nan
    if r.oral: return 1 if d<=3 else 2 if d<=7 else 3 if d<=14 else 4 if d<=25 else 5
    return 1 if d<=0.5 else 2 if d<=1.0 else 3 if d<=2.4 else 4 if d<=8 else 5
st=A[(A.molecule=="semaglutide")&(~A.combo)].nct.unique()
s=A[A.nct.isin(st)&A.molecule.isin(["semaglutide","placebo"])&(~A.combo)&A.listed_dys&(A.N>0)].copy(); s["tier"]=s.apply(tier,axis=1); s=s.dropna(subset=["tier"])
s["inc"]=100*s.dys_max/s.N
for o,dx,mk,lab in [(False,-0.12,"o","subcutaneous"),(True,0.12,"s","oral")]:
    d=s[s.oral==o]; col=np.where(d.molecule=="placebo",C["placebo"],C["semaglutide"])
    ax.scatter(d.tier+dx,d.inc,s=6+np.sqrt(d.N)*1.6,c=col,marker=mk,edgecolor="white",lw=0.5,zorder=3,label=lab)
m=mod("H1 primary (listing trials)")
for o,dx,ls,lab in [(False,-0.12,"-","pooled s.c. (Wilson 95% CI)"),(True,0.12,(0,(3,2)),"pooled oral")]:
    g=s[s.oral==o].groupby("tier").agg(e=("dys_max","sum"),n=("N","sum")).reset_index()
    ci=np.array([proportion_confint(e,n,method="wilson") for e,n in zip(g.e,g.n)])
    ax.plot(g.tier+dx,100*g.e/g.n,color=INK2,lw=0.8,ls=ls,label=lab,zorder=2)
    ax.vlines(g.tier+dx,100*ci[:,0],100*ci[:,1],color=INK2,lw=0.6,zorder=2)
ax.set_xticks(range(6)); ax.set_xticklabels(["placebo","0.5 / 3","1 / 7","2–2.4 / 14","7.2–8 / 25","16 / 50"],rotation=0)
ax.set_xlabel("Semaglutide dose tier (s.c. mg / oral mg)"); ax.set_ylabel("Arms with dysesthesia-cluster event (%)")
ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
ax.text(0.02,0.985,f"OR per tier {m.loc['tier','OR']:.2f} (95% CI {m.loc['tier','lo']:.2f}–{m.loc['tier','hi']:.2f}), {pfmt(m.loc['tier','p'])}\n"
        f"7 trials, 20 arms; marker area ~ arm size",transform=ax.transAxes,va="top",fontsize=6.2,color=INK)
mn=mod("H1 negative control: nausea (censored)")
ax.text(0.02,0.86,f"Negative control (nausea): OR per tier {mn.loc['tier','OR']:.2f} ({mn.loc['tier','lo']:.2f}–{mn.loc['tier','hi']:.2f})",transform=ax.transAxes,va="top",fontsize=6.2,color=INK2)
ax.legend(loc="upper left",bbox_to_anchor=(0.0,0.80),handlelength=1.8,markerscale=0.6)
ax.set_ylim(-0.4,14)
# c: incidence vs weight loss across molecules
ax=fig.add_subplot(gs[1,0]); letter(ax,"c")
h=H2[H2.listed_dys].copy(); h["wl_pct"]=5*h.wl; h["inc"]=100*h.dys_max/h.N
MK={"semaglutide":"o","tirzepatide":"D","retatrutide":"^","orforglipron":"s","mazdutide":"v","dulaglutide":"P","liraglutide":"X"}
for mol,d in h.groupby("molecule"):
    ax.scatter(d.wl_pct,d.inc,s=8+np.sqrt(d.N)*1.4,color=C.get(mol,C["other"]),marker=MK.get(mol,"o"),edgecolor="white",lw=0.5,zorder=3,label=mol)
e=mod("EXPL tirz+reta separate (listing)"); x=np.linspace(0,22,50)
base=e.loc["const","coef"]+e.loc["T2D","coef"]*0.5
ax.plot(x,100*expit(base+e.loc["wl","coef"]*x/5),color=C["semaglutide"],lw=1.1,label="model: GLP-1 mono-agonists")
ax.plot(x,100*expit(base+e.loc["wl","coef"]*x/5+e.loc["tirz","coef"]),color=C["tirzepatide"],lw=1.1,label="model: tirzepatide")
ax.set_xlabel("Weight loss in arm (%; placebo-adjusted where available)"); ax.set_ylabel("Arms with dysesthesia-cluster event (%)")
ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True); ax.set_xlim(0,23)
tz=h[h.molecule=="tirzepatide"].sort_values("wl_pct")
ax.text(3.2,-2.05,"tirzepatide:",fontsize=5.4,color=C["tirzepatide"],ha="center",va="center")
for k,(_,r) in enumerate(tz.iterrows()):
    tx=[9.0,14.4,19.6][k%3]
    ax.annotate(f"{r.dose_mg:g} mg, {int(r.dys_max)}/{int(r.N):,}",(r.wl_pct,r.inc),xytext=(tx,-2.05),fontsize=5.4,color=C["tirzepatide"],
                arrowprops=dict(arrowstyle="-",lw=0.4,color=C["tirzepatide"]),ha="center",va="center")
ax.set_ylim(-2.8,11); ax.set_yticks(range(0,11,2)); ax.axhline(0,color=GRID,lw=0.5)
ax.legend(loc="upper left",ncol=2,columnspacing=0.8,handlelength=1.4,markerscale=0.6,fontsize=5.8)
# d: forest of model estimates
ax=fig.add_subplot(gs[1,1]); letter(ax,"d",-0.62)
rows=[("H1","Dose tier (listing trials, primary)","H1 primary (listing trials)","tier",True),
      ("H1","Dose tier (all trials, censored)","H1 sens: censored all trials","tier",True),
      ("H1","Dose tier (summed terms)","H1 sens: dys_sum","tier",True),
      ("ctrl","Nausea per dose tier (control)","H1 negative control: nausea (censored)","tier",True),
      ("H2","GIP-containing class","H2 primary (listing trials)","GIP",True),
      ("H2","Weight loss, per 5 points","H2 primary (listing trials)","wl",True),
      ("H3","Tirzepatide vs semaglutide ≥2.4 mg","H3 primary (listing trials)","tirz",True),
      ("H3","  same, censored","H3 sens: censored all trials","tirz",True),
      ("EX","Tirzepatide at equal weight loss","EXPL tirz+reta separate (censored)","tirz",False),
      ("EX","Retatrutide at equal weight loss","EXPL tirz+reta separate (censored)","reta",False),
      ("EX","Semaglutide: dose tier | weight","EXPL semaglutide: tier + weight (censored)","tier",False),
      ("EX","Semaglutide: weight | dose tier","EXPL semaglutide: tier + weight (censored)","wl",False)]
for i,(g,lab,mdl,term,pre) in enumerate(rows):
    r=M[(M.model==mdl)].loc[term]; y=len(rows)-1-i
    ax.plot([r.lo,r.hi],[y,y],color=INK,lw=0.8); ax.scatter([r.OR],[y],s=16,marker="s" if pre else "D",color=INK if pre else "white",edgecolor=INK,lw=0.8,zorder=3)
    ax.text(0.0105,y,lab,ha="right",va="center",fontsize=6.2,transform=ax.get_yaxis_transform()) if False else None
    ax.text(-0.04,y,lab,ha="right",va="center",fontsize=6.2,transform=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData))
    ax.text(1.02,y,f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})",ha="left",va="center",fontsize=5.8,color=INK2,transform=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData))
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_xscale("log"); ax.set_xlim(0.01,40); ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_ylim(-0.7,len(rows)-0.3); ax.set_xlabel("Odds ratio (log scale)")
for yb,txt in [(11.5-3.5,""),]: pass
for ysep in [7.5,5.5,3.5]: ax.axhline(ysep,color=GRID,lw=0.6)
ax.legend(handles=[Line2D([],[],marker="s",ls="",color=INK,ms=4,label="pre-registered"),Line2D([],[],marker="D",ls="",mfc="white",mec=INK,ms=4,label="exploratory")],
          loc="lower left",bbox_to_anchor=(0.0,1.0),ncol=2)
save(fig,"Figure1_trials")
# ================= FIGURE 2: FAERS =================
R=pd.read_csv(f("faers_ror.csv")); SENS=pd.read_csv(f("faers_sensitivity.csv")); TT=pd.read_csv(f("tto_core.csv")); DOSE=pd.read_csv(f("sema_dose_core.csv"))
fig=plt.figure(figsize=(183*MM,215*MM))
gs=fig.add_gridspec(3,2,left=0.15,right=0.93,top=0.965,bottom=0.09,wspace=1.05,hspace=0.72)
ax=fig.add_subplot(gs[0,0]); letter(ax,"a",-0.42)
order=["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide","SGLT2i","DPP4i","phentermine","naltrexone_bupropion","orlistat"]
nice={"naltrexone_bupropion":"naltrexone–bupropion","SGLT2i":"SGLT2 inhibitors","DPP4i":"DPP-4 inhibitors"}
for i,dname in enumerate(order):
    y=len(order)-1-i
    for o,dy,mk,col in [("dys",0.17,"o",C.get(dname,INK)),("nau",-0.17,"o","white")]:
        r=R[(R.role=="PS")&(R.drug==dname)&(R.outcome==o)]
        if not len(r) or np.isnan(r.ROR.iloc[0]): continue
        r=r.iloc[0]; ax.plot([r.lo,r.hi],[y+dy,y+dy],color=INK if o=="dys" else MUTED,lw=0.7)
        ax.scatter([r.ROR],[y+dy],s=14,color=col if o=="dys" else "white",edgecolor=INK if o=="dys" else MUTED,lw=0.7,zorder=3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels([f"{nice.get(x,x)} (n={R[(R.role=='PS')&(R.drug==x)&(R.outcome=='dys')].a.iloc[0]:,})" for x in order[::-1]],fontsize=6)
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_xscale("log"); ax.set_xlabel("Reporting odds ratio vs all FAERS reports (log)")
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=INK,ms=4,label="dysesthesia cluster"),Line2D([],[],marker="o",ls="",mfc="white",mec=MUTED,ms=4,label="nausea (control)")],loc="lower left",bbox_to_anchor=(0,1.0),ncol=2)
ax=fig.add_subplot(gs[0,1]); letter(ax,"b",-0.75)
m3=mod("H3 primary (listing trials)").loc["tirz"]; me=mod("EXPL tirz+reta separate (censored)").loc["tirz"]
short={"Primary (all 7 terms)":"Primary, 7 terms","Exclude generic 'burning sensation'":"No generic 'burning sensation'","Core 5 terms (no burning terms)":"Core 5 terms",
 "Core, no injection-site co-report":"Core, no injection-site report","Core, health-professional reporters":"Core, health professionals","Core, obesity indication":"Core, obesity indication",
 "Core, diabetes indication":"Core, diabetes indication","Core, reports from 2022Q3 on":"Core, 2022Q3 onward","Core, US reports":"Core, US reports"}
rows=[(short.get(r.analysis,r.analysis),r.OR,r.lo,r.hi,f"{r.events_sema}/{r.n_sema:,} vs {r.events_tirz}/{r.n_tirz:,}","faers") for r in SENS.itertuples()]
rows+=[("Trials: semaglutide ≥2.4 mg (H3)",m3.OR,m3.lo,m3.hi,"10 trials","trial"),("Trials: equal weight loss (expl.)",me.OR,me.lo,me.hi,"87 trials","trial")]
for i,(lab,o,lo,hi,ev,kind) in enumerate(rows):
    y=len(rows)-1-i; col=C["tirzepatide"] if kind=="faers" else INK
    ax.plot([lo,hi],[y,y],color=col,lw=0.8); ax.scatter([o],[y],s=14,marker="o" if kind=="faers" else "s",color=col,zorder=3)
    tr=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData)
    ax.text(-0.04,y,lab,ha="right",va="center",fontsize=6.0,transform=tr); ax.text(1.02,y,f"{o:.2f} ({lo:.2f}–{hi:.2f})",fontsize=5.6,color=INK2,va="center",transform=tr)
ax.axhline(1.5,color=GRID,lw=0.6); ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_xscale("log"); ax.set_xlim(0.01,2)
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.7,len(rows)-0.3)
ax.set_xlabel("Odds ratio, tirzepatide vs semaglutide (log)")
ax=fig.add_subplot(gs[1,0]); letter(ax,"c",-0.2)
for dname in ["semaglutide","tirzepatide"]:
    v=np.sort(TT[TT.drug==dname].tto.values); 
    if not len(v): continue
    ax.step(v+1,np.arange(1,len(v)+1)/len(v),where="post",color=C[dname],lw=1.1,label=f"{dname} (n={len(v)}, median {np.median(v):.0f} d)")
ax.set_xscale("log"); ax.set_xlabel("Days from treatment start to event + 1 (log)"); ax.set_ylabel("Cumulative proportion of reports")
ax.axvline(91,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.text(86,0.55,"90 days",fontsize=5.8,color=INK2,ha="right")
ax.grid(color=GRID,lw=0.5); ax.set_axisbelow(True); ax.legend(loc="lower right",fontsize=6)
ax=fig.add_subplot(gs[1,1]); letter(ax,"d",-0.2)
DOSE=DOSE[DOSE.tier.isin(["0.25","0.5","1","1.7","2.4",">2.4","oral 3","oral 7","oral 14","oral >14"])].set_index("tier")
lev=[x for x in ["0.25","0.5","1","1.7","2.4",">2.4","oral 3","oral 7","oral 14","oral >14"] if x in DOSE.index]
for i,t in enumerate(lev):
    e,n=DOSE.loc[t,"events"],DOSE.loc[t,"n"]; lo,hi=proportion_confint(e,n,method="wilson"); p=e/n
    oral=t.startswith("oral"); xi=i+0.6*oral
    ax.plot([xi,xi],[100*lo,100*hi],color=INK,lw=0.8); ax.scatter([xi],[100*p],s=16,marker="s" if oral else "o",color=C["semaglutide"],edgecolor="white" if not oral else C["semaglutide"],zorder=3)
    ax.text(xi,100*hi*1.15,f"{int(e)}/{int(n):,}",ha="center",fontsize=5.0,color=INK2,rotation=90,va="bottom")
ax.set_xticks([i+0.6*t.startswith("oral") for i,t in enumerate(lev)]); ax.set_xticklabels([t.replace("oral ","") for t in lev])
ax.set_xlabel("Reported semaglutide dose (mg): subcutaneous ○   oral ■"); ax.set_ylabel("Reports with core dysesthesia term (%)")
ax.set_yscale("log"); ax.set_ylim(0.1,150); ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
# e: notoriety check by year (H8)
Y=pd.read_csv(f("h8_by_year.csv"))
ax=fig.add_subplot(gs[2,0]); letter(ax,"e",-0.2)
ax.plot(Y.year,Y.OR,color=C["tirzepatide"],lw=0.8,zorder=2)
for r in Y.itertuples():
    ax.plot([r.year,r.year],[r.lo,r.hi],color=C["tirzepatide"],lw=0.8); ax.scatter([r.year],[r.OR],s=16,color=C["tirzepatide"],zorder=3)
    tr=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes)
    ax.text(r.year,-0.30,f"{100*r.sema_rate:.1f}%",ha="center",fontsize=5.4,color=INK2,transform=tr)
    ax.text(r.year,-0.38,f"{100*r.ev_tirz/r.n_tirz:.1f}%",ha="center",fontsize=5.4,color=INK2,transform=tr)
ax.axhline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_yscale("log"); ax.set_ylim(0.03,3); ax.set_xticks(Y.year)
ax.set_xlabel("Year FAERS received the report"); ax.set_ylabel("OR, tirzepatide vs semaglutide (log)")
ax.text(Y.year.min()-0.6,-0.30,"semaglutide",ha="right",fontsize=5.4,color=C["semaglutide"],transform=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes))
ax.text(Y.year.min()-0.6,-0.38,"tirzepatide",ha="right",fontsize=5.4,color=C["tirzepatide"],transform=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes))
ax.text(Y.year.min()-0.6,-0.22,"reports with term:",ha="right",fontsize=5.4,color=INK2,transform=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes))
ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
# f: cross-database forest
ax=fig.add_subplot(gs[2,1]); letter(ax,"f",-0.75)
rows=[]
s0=SENS.set_index("analysis")
for lab,key in [("FAERS, primary 7 terms","Primary (all 7 terms)"),("FAERS, core terms, no injection site","Core, no injection-site co-report")]:
    r=s0.loc[key]; rows.append((lab,r.OR,r.lo,r.hi,f"{r.events_sema}/{r.n_sema:,} vs {r.events_tirz}/{r.n_tirz:,}","pv"))
try:
    RP=pd.concat([pd.read_csv(x) for x in glob.glob("/kaggle/input/**/replication.csv",recursive=True)])
    RP=RP[RP.outcome=="dys"].dropna(subset=["OR"])
    for r in RP.itertuples(): rows.append((r.db,r.OR,r.lo,r.hi,f"{int(r.ev_sema)}/{int(r.n_sema):,} vs {int(r.ev_tirz)}/{int(r.n_tirz):,}","pv"))
except Exception as e: print("no replication file",e)
rows+=[("Trials, semaglutide ≥2.4 mg arms",m3.OR,m3.lo,m3.hi,"10 trials","trial"),("Trials, equal weight loss (exploratory)",me.OR,me.lo,me.hi,"87 trials","trial")]
for i,(lab,o,lo,hi,ev,kind) in enumerate(rows):
    y=len(rows)-1-i; col=C["tirzepatide"] if kind=="pv" else INK; tr=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData)
    ax.plot([lo,hi],[y,y],color=col,lw=0.8); ax.scatter([o],[y],s=14,marker="o" if kind=="pv" else "s",color=col,zorder=3)
    ax.text(-0.04,y,lab,ha="right",va="center",fontsize=6.0,transform=tr); ax.text(1.02,y,f"{o:.2f} ({lo:.2f}–{hi:.2f})",fontsize=5.6,color=INK2,va="center",transform=tr)
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_xscale("log"); ax.set_xlim(0.01,60); ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_ylim(-0.7,len(rows)-0.3); ax.set_xlabel("Odds ratio, tirzepatide vs semaglutide (log)")
save(fig,"Figure2_faers")
# ================= FIGURE 3: DRG =================
E=pd.read_csv(f("h5_receptor_expression.csv"))
genes=["GLP1R","GIPR","GCGR","SCN10A","CALCA","INS"]; sets=["GSE168243","GSE201586","GSE310000"]
setlab={"GSE168243":"GSE168243\n(NeuN+ nuclei, n=1,837)","GSE201586":"GSE201586\n(all cells, n=145,035)","GSE310000":"GSE310000\n(all cells, n=11,669)"}
comp=[]
for g_ in sets:
    F=pd.read_csv(f(f"{g_}_cluster_fractions.csv"))
    F["comp"]=np.where(F.nociceptor,"nociceptor",np.where(F.neuronal,"other neuron","non-neuronal"))
    for c_,d in F.groupby("comp"):
        for gene in genes:
            if gene in d: k=(d[gene]*d.n).sum(); n=d.n.sum(); comp.append(dict(gse=g_,comp=c_,gene=gene,k=round(k),n=n,frac=k/n))
Q=pd.DataFrame(comp); Q.to_csv("drg_compartment_fractions.csv",index=False)
fig=plt.figure(figsize=(183*MM,92*MM)); gs=fig.add_gridspec(1,2,width_ratios=[1.35,1],left=0.08,right=0.98,top=0.88,bottom=0.16,wspace=0.32)
ax=fig.add_subplot(gs[0,0]); letter(ax,"a",-0.1,1.08)
cols=[(g_,c_) for g_ in sets for c_ in ["nociceptor","other neuron","non-neuronal"]]
for j,(g_,c_) in enumerate(cols):
    for i,gene in enumerate(genes):
        r=Q[(Q.gse==g_)&(Q.comp==c_)&(Q.gene==gene)]
        if not len(r): continue
        v=100*r.frac.iloc[0]; y=len(genes)-1-i
        ax.scatter([j],[y],s=2+np.sqrt(v)*28,color=C["semaglutide"] if gene in["GLP1R","GIPR","GCGR"] else "#7f7f7f",alpha=0.9,edgecolor="white",lw=0.4)
        ax.text(j,y-0.36,f"{v:.1f}" if v>=1 else f"{v:.2f}",ha="center",va="top",fontsize=5.2,color=INK2)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c_ for _,c_ in cols],rotation=40,ha="right")
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes[::-1],fontstyle="italic"); ax.set_xlim(-0.6,len(cols)-0.4); ax.set_ylim(-0.8,len(genes)-0.4)
for k_ in [2.5,5.5]: ax.axvline(k_,color=GRID,lw=0.6)
for k_,g_ in enumerate(sets): ax.text(3*k_+1,len(genes)-0.1,setlab[g_],ha="center",va="bottom",fontsize=6,color=INK,linespacing=1.15)
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False); ax.tick_params(length=0)
ax.text(1.0,-0.33,"marker area ~ % of nuclei with ≥1 UMI; value printed below (%)",transform=ax.transAxes,ha="right",fontsize=5.8,color=INK2)
ax=fig.add_subplot(gs[0,1]); letter(ax,"b",-0.22,1.08)
mk={"GSE168243":"o","GSE201586":"s","GSE310000":"^"}
for i,gene in enumerate(["GLP1R","GIPR","GCGR","SCN10A"]):
    for j,c_ in enumerate(["nociceptor","other neuron","non-neuronal"]):
        for k_,g_ in enumerate(sets):
            r=Q[(Q.gse==g_)&(Q.comp==c_)&(Q.gene==gene)].iloc[0]; lo,hi=proportion_confint(r.k,r.n,method="wilson")
            x=i*4+j+(k_-1)*0.22; p=max(100*r.frac,0.005)
            col={"nociceptor":C["semaglutide"],"other neuron":"#8491B4","non-neuronal":"#b9b8b2"}[c_]
            ax.plot([x,x],[max(100*lo,0.005),max(100*hi,0.005)],color=col,lw=0.6); ax.scatter([x],[p],marker=mk[g_],s=10,color=col,zorder=3,edgecolor="white",lw=0.3)
ax.set_yscale("log"); ax.set_ylim(0.004,120); ax.set_ylabel("Nuclei with ≥1 UMI (%; Wilson 95% CI)")
ax.set_xticks([1,5,9,13]); ax.set_xticklabels(["GLP1R","GIPR","GCGR","SCN10A\n(positive control)"],fontstyle="italic")
for k_ in [3,7,11]: ax.axvline(k_,color=GRID,lw=0.6)
ax.grid(axis="y",color=GRID,lw=0.4); ax.set_axisbelow(True)
h_=[Line2D([],[],marker="o",ls="",color=c,ms=4,label=l) for l,c in [("nociceptor",C["semaglutide"]),("other neuron","#8491B4"),("non-neuronal","#b9b8b2")]]
h_+=[Line2D([],[],marker=mk[g_],ls="",color=INK2,ms=4,label=g_) for g_ in sets]
ax.legend(handles=h_,loc="upper left",ncol=2,fontsize=5.8,columnspacing=0.6,handletextpad=0.2)
save(fig,"Figure3_drg")
print("done")
