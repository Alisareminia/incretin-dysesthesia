# NPD-15: figure-data export. ALL computation for figures happens here; npd-16 only draws.
# Output: one plot-ready CSV per panel (fig*_*.csv) + fig_text.json (numbers printed on figures).
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","colorspacious"],check=False)
import glob, json, numpy as np, pandas as pd, matplotlib as mpl
from scipy.special import expit
from statsmodels.stats.proportion import proportion_confint
def f(name, src=None):
    g=[p for p in glob.glob(f"/kaggle/input/**/{name}",recursive=True) if (src is None or src in p)]
    return sorted(g)[0]
def wil(e,n): lo,hi=proportion_confint(e,n,method="wilson") if n else (np.nan,np.nan); return 100*lo,100*hi
TXT={}
A=pd.read_csv(f("arms.csv")); M=pd.read_csv(f("model_results.csv"),index_col=0); H2=pd.read_csv(f("h2_arms.csv"))
mod=lambda lab:M[M.model==lab]
# ---------- Figure 1b: semaglutide arms + pooled rates ----------
def tier(r):
    if r.molecule=="placebo": return 0
    d=r.dose_mg
    if np.isnan(d): return np.nan
    if r.oral: return 1 if d<=3 else 2 if d<=7 else 3 if d<=14 else 4 if d<=25 else 5
    return 1 if d<=0.5 else 2 if d<=1.0 else 3 if d<=2.4 else 4 if d<=8 else 5
st=A[(A.molecule=="semaglutide")&(~A.combo)].nct.unique()
s=A[A.nct.isin(st)&A.molecule.isin(["semaglutide","placebo"])&(~A.combo)&A.listed_dys&(A.N>0)].copy()
s["tier"]=s.apply(tier,axis=1); s=s.dropna(subset=["tier"]); s["inc"]=100*s.dys_max/s.N
s[["nct","molecule","oral","dose_mg","tier","N","dys_max","inc"]].to_csv("fig1b_arms.csv",index=False)
g=s.groupby(["oral","tier"]).agg(e=("dys_max","sum"),n=("N","sum")).reset_index(); g["rate"]=100*g.e/g.n
g[["lo","hi"]]=[wil(e,n) for e,n in zip(g.e,g.n)]; g.to_csv("fig1b_pooled.csv",index=False)
m=mod("H1 primary (listing trials)").loc["tier"]; mn=mod("H1 negative control: nausea (censored)").loc["tier"]
TXT["h1"]=dict(OR=m.OR,lo=m.lo,hi=m.hi,p=m.p,trials=int(s.nct.nunique()),arms=int(len(s)))
TXT["h1_nausea"]=dict(OR=mn.OR,lo=mn.lo,hi=mn.hi)
# ---------- Figure 1c: arms vs weight loss + model lines ----------
h=H2[H2.listed_dys].copy(); h["wl_pct"]=5*h.wl; h["inc"]=100*h.dys_max/h.N
h[["nct","molecule","dose_mg","N","dys_max","wl_pct","inc"]].to_csv("fig1c_points.csv",index=False)
e=mod("EXPL tirz+reta separate (listing)"); x=np.linspace(0,22,60); base=e.loc["const","coef"]+e.loc["T2D","coef"]*0.5
pd.DataFrame({"wl_pct":x,"glp1":100*expit(base+e.loc["wl","coef"]*x/5),"tirz":100*expit(base+e.loc["wl","coef"]*x/5+e.loc["tirz","coef"])}).to_csv("fig1c_curves.csv",index=False)
# ---------- Figure 1d: forest of model estimates ----------
rows=[("Dose tier (listing trials, primary)","H1 primary (listing trials)","tier",1),("Dose tier (all trials, censored)","H1 sens: censored all trials","tier",1),
("Dose tier (summed terms)","H1 sens: dys_sum","tier",1),("Nausea per dose tier (control)","H1 negative control: nausea (censored)","tier",1),
("GIP-containing class","H2 primary (listing trials)","GIP",1),("Weight loss, per 5 points","H2 primary (listing trials)","wl",1),
("Tirzepatide vs semaglutide ≥2.4 mg","H3 primary (listing trials)","tirz",1),("  same, censored","H3 sens: censored all trials","tirz",1),
("Tirzepatide at equal weight loss","EXPL tirz+reta separate (censored)","tirz",0),("Retatrutide at equal weight loss","EXPL tirz+reta separate (censored)","reta",0),
("Semaglutide: dose tier | weight","EXPL semaglutide: tier + weight (censored)","tier",0),("Semaglutide: weight | dose tier","EXPL semaglutide: tier + weight (censored)","wl",0)]
pd.DataFrame([dict(label=l,OR=M[M.model==md].loc[t,"OR"],lo=M[M.model==md].loc[t,"lo"],hi=M[M.model==md].loc[t,"hi"],p=M[M.model==md].loc[t,"p"],prereg=pr,group=i//4 if i<8 else 2+ (i>=8)) for i,(l,md,t,pr) in enumerate(rows)]).to_csv("fig1d_forest.csv",index=False)
# ---------- Figure 2 ----------
R=pd.read_csv(f("faers_ror.csv","npd-04")); R[R.role=="PS"].to_csv("fig2a_ror.csv",index=False)
SENS=pd.read_csv(f("faers_sensitivity.csv"))
short={"Primary (all 7 terms)":"Primary, 7 terms","Exclude generic 'burning sensation'":"No generic 'burning sensation'","Core 5 terms (no burning terms)":"Core 5 terms",
 "Core, no injection-site co-report":"Core, no injection-site report","Core, health-professional reporters":"Core, health professionals","Core, obesity indication":"Core, obesity indication",
 "Core, diabetes indication":"Core, diabetes indication","Core, reports from 2022Q3 on":"Core, 2022Q3 onward","Core, US reports":"Core, US reports"}
m3=mod("H3 primary (listing trials)").loc["tirz"]; me=mod("EXPL tirz+reta separate (censored)").loc["tirz"]
b=[dict(label=short[r.analysis],OR=r.OR,lo=r.lo,hi=r.hi,kind="faers",counts=f"{r.events_sema}/{r.n_sema:,} vs {r.events_tirz}/{r.n_tirz:,}") for r in SENS.itertuples()]
b+=[dict(label="Trials: semaglutide ≥2.4 mg (H3)",OR=m3.OR,lo=m3.lo,hi=m3.hi,kind="trial",counts="10 trials"),dict(label="Trials: equal weight loss (expl.)",OR=me.OR,lo=me.lo,hi=me.hi,kind="trial",counts="87 trials")]
pd.DataFrame(b).to_csv("fig2b_sens.csv",index=False)
T=pd.read_csv(f("tto_core.csv")); ec=[]
for dname in ["semaglutide","tirzepatide"]:
    v=np.sort(T[T.drug==dname].tto.values); ec.append(pd.DataFrame({"drug":dname,"days_plus1":v+1,"cum":np.arange(1,len(v)+1)/len(v)}))
    TXT[f"tto_{dname}"]=dict(n=int(len(v)),median=float(np.median(v)))
pd.concat(ec).to_csv("fig2c_ecdf.csv",index=False)
D=pd.read_csv(f("sema_dose_core.csv")); lev=["0.25","0.5","1","1.7","2.4",">2.4","oral 3","oral 7","oral 14","oral >14"]
D=D[D.tier.isin(lev)].set_index("tier").loc[lev].reset_index(); D["oral"]=D.tier.str.startswith("oral"); D["label"]=D.tier.str.replace("oral ","")
D["rate"]=100*D.events/D.n; D[["lo","hi"]]=[wil(e,n) for e,n in zip(D.events,D.n)]; D.to_csv("fig2d_dose.csv",index=False)
pd.read_csv(f("h8_by_year.csv")).assign(tirz_rate=lambda y:y.ev_tirz/y.n_tirz).to_csv("fig2e_year.csv",index=False)
xd=[dict(label="FAERS, primary 7 terms",**{k:SENS.set_index("analysis").loc["Primary (all 7 terms)",k] for k in ["OR","lo","hi"]},kind="pv",note=""),
    dict(label="FAERS, core terms, no injection site",**{k:SENS.set_index("analysis").loc["Core, no injection-site co-report",k] for k in ["OR","lo","hi"]},kind="pv",note="")]
RP=pd.read_csv(f("replication.csv")); RP=RP[RP.outcome=="dys"]
for r in RP.itertuples():
    est=np.isfinite(r.hi) and r.hi<1e6
    xd.append(dict(label=r.db,OR=r.OR if est else np.nan,lo=r.lo if est else np.nan,hi=r.hi if est else np.nan,kind="pv",
                   note="" if est else f"not estimable ({int(r.ev_sema)}/{int(r.n_sema):,} vs {int(r.ev_tirz)}/{int(r.n_tirz):,})"))
xd+=[dict(label="Trials, semaglutide ≥2.4 mg arms",OR=m3.OR,lo=m3.lo,hi=m3.hi,kind="trial",note=""),dict(label="Trials, equal weight loss (exploratory)",OR=me.OR,lo=me.lo,hi=me.hi,kind="trial",note="")]
pd.DataFrame(xd).to_csv("fig2f_xdb.csv",index=False)
# ---------- Figure 3: DRG compartments ----------
genes=["GLP1R","GIPR","GCGR","SCN10A","CALCA","INS"]; Q=[]
for g_ in ["GSE168243","GSE201586","GSE310000"]:
    F=pd.read_csv(f(f"{g_}_cluster_fractions.csv")); F["comp"]=np.where(F.nociceptor,"nociceptor",np.where(F.neuronal,"other neuron","non-neuronal"))
    for c_,d in F.groupby("comp"):
        for gene in genes:
            k=(d[gene]*d.n).sum(); n=d.n.sum(); lo,hi=wil(round(k),n)
            Q.append(dict(gse=g_,comp=c_,gene=gene,k=round(k),n=int(n),pct=100*k/n,lo=lo,hi=hi))
pd.DataFrame(Q).to_csv("fig3_drg.csv",index=False)
TXT["drg_n"]={g_:int(pd.DataFrame(Q).query("gse==@g_ and gene=='GLP1R'").n.sum()) for g_ in ["GSE168243","GSE201586","GSE310000"]}
# ---------- Figure 4: randomized dose contrasts (B1) + dechallenge (B2) ----------
TC=pd.read_csv(f("b1_trial_contrasts.csv")); B1=pd.read_csv(f("b1_dose_contrasts.csv"))
TC["RR"]=np.exp(TC.logRR); TC["lo"]=np.exp(TC.logRR-1.96*TC.se); TC["hi"]=np.exp(TC.logRR+1.96*TC.se); TC["row"]="trial"
P=B1[B1.analysis.str.contains(":")].copy(); P["mol"]=P.analysis.str.split(":").str[0]; P["contrast"]=np.where(P.analysis.str.contains("placebo"),"any dose vs placebo","dose")
P["row"]="pooled"; TC["contrast"]=np.where(TC.contrast.str.contains("placebo"),"any dose vs placebo",TC.contrast)
out=[]
for mol in ["semaglutide","tirzepatide"]:
    for kind in ["dose","any dose vs placebo"]:
        t=TC[(TC.mol==mol)&((TC.contrast=="any dose vs placebo")==(kind!="dose"))]
        for r in t.itertuples(): out.append(dict(mol=mol,kind=kind,row="trial",label=f"{r.nct}  {r.contrast if kind=='dose' else 'vs placebo'}",RR=r.RR,lo=r.lo,hi=r.hi,counts=f"{r.e_hi}/{r.n_hi:,} vs {r.e_lo}/{r.n_lo:,}"))
        p=P[(P.mol==mol)&(P.contrast==kind)]
        for r in p.itertuples(): out.append(dict(mol=mol,kind=kind,row="pooled",label=f"Pooled ({int(r.k)} trials, I²={r.I2:.0f}%)",RR=r.RR,lo=r.lo,hi=r.hi,counts=f"P = {r.p:.3f}"))
pd.DataFrame(out).to_csv("fig4a_contrasts.csv",index=False)
nn=B1[B1.analysis.str.startswith("NNH")].iloc[0]; TXT["nnh"]=dict(NNH=nn.NNH,lo=nn.NNH_lo,hi=nn.NNH_hi,RD=100*nn.RD,RD_lo=100*nn.RD_lo,RD_hi=100*nn.RD_hi)
B2=pd.read_csv(f("b2_dechal.csv")); B2[B2.drug.isin(["semaglutide","tirzepatide"])].to_csv("fig4b_dechal.csv",index=False)
json.dump(TXT,open("fig_text.json","w"),indent=1,default=float)
# ---------- palette check (once, here) ----------
C={"semaglutide":"#3C5488","tirzepatide":"#00897B","retatrutide":"#D6492F","orforglipron":"#B8860B","mazdutide":"#7E6148"}
try:
    from colorspacious import cspace_convert, deltaE
    k=list(C); rgb={x:np.array(mpl.colors.to_rgb(C[x])) for x in k}
    for i,a in enumerate(k):
        for b_ in k[i+1:]:
            r=[deltaE(rgb[a],rgb[b_],input_space="sRGB1")]+[deltaE(cspace_convert(rgb[a],{"name":"sRGB1+CVD","cvd_type":t,"severity":100},"sRGB1").clip(0,1),
               cspace_convert(rgb[b_],{"name":"sRGB1+CVD","cvd_type":t,"severity":100},"sRGB1").clip(0,1),input_space="sRGB1") for t in ["deuteranomaly","protanomaly"]]
            print(f"{a}-{b_}: "+" / ".join(f"{v:.1f}" for v in r))
except Exception as ex: print("palette check skipped",ex)
import os; print(sorted(x for x in os.listdir(".") if x.startswith("fig")))
