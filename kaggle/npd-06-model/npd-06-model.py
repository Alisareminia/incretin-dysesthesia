# NPD-06: H1-H3 (PROTOCOL.md). Binomial GLMM, trial random intercept (Gauss-Hermite), optional left-censoring.
import glob, numpy as np, pandas as pd
from scipy import stats, optimize, special
from statsmodels.tools.numdiff import approx_hess
pd.set_option("display.width",250); pd.set_option("display.max_rows",300)
A=pd.read_csv(glob.glob("/kaggle/input/**/arms.csv",recursive=True)[0])
A=A[(A.N>0)&(~A.combo)].copy()
A["thr"]=A.thr.fillna(5.0)
inc=A[A.cls.isin(["GLP1","GIP_GLP1","GIP_GLP1_GCG","GLP1_GCG"])].nct.unique()
A=A[A.nct.isin(inc)&A.cls.isin(["GLP1","GIP_GLP1","GIP_GLP1_GCG","GLP1_GCG","placebo"])].copy()
print("arms:",len(A),"trials:",A.nct.nunique(),"listing trials:",A[A.listed_dys].nct.nunique())
def setup(df,ycol,listcol):
    d=df.copy()
    d["obs"]=d[listcol] | (d.thr<=0)
    d["y"]=np.where(d[listcol],d[ycol],0).astype(int)
    d["c"]=np.maximum(np.ceil(d.thr/100*d.N)-1,0).astype(int)   # censored: y <= c
    return d
GH_x,GH_w=special.roots_hermite(30)
def fit(d,X,label):
    Xm=d[X].to_numpy(float); Xm=np.column_stack([np.ones(len(d)),Xm]); names=["const"]+X
    tr=pd.factorize(d.nct)[0]; y=d.y.to_numpy(); N=d.N.to_numpy(); c=d.c.to_numpy(); obs=d.obs.to_numpy()
    def nll(th):
        b=th[:-1]; s=np.exp(th[-1]); eta=Xm@b
        a=np.sqrt(2)*s*GH_x                                          # nodes
        P=special.expit(eta[:,None]+a[None,:])
        L=np.where(obs[:,None],stats.binom.logpmf(y[:,None],N[:,None],P),stats.binom.logcdf(c[:,None],N[:,None],P))
        T=np.zeros((tr.max()+1,len(GH_x))); np.add.at(T,tr,L)
        return -np.sum(special.logsumexp(T+np.log(GH_w/np.sqrt(np.pi))[None,:],axis=1))
    th0=np.r_[np.full(Xm.shape[1],0.0),0.0]; th0[0]=-4
    r=optimize.minimize(nll,th0,method="BFGS",options={"maxiter":5000})
    r=optimize.minimize(nll,r.x,method="Nelder-Mead",options={"maxiter":20000,"xatol":1e-6,"fatol":1e-8})
    H=approx_hess(r.x,nll); V=np.linalg.pinv(H); se=np.sqrt(np.diag(V))[:-1]
    out=pd.DataFrame({"coef":r.x[:-1],"se":se},index=names); out["OR"]=np.exp(out.coef)
    out["lo"]=np.exp(out.coef-1.96*out.se); out["hi"]=np.exp(out.coef+1.96*out.se); out["p"]=2*stats.norm.sf(abs(out.coef/out.se))
    print(f"\n### {label}: arms={len(d)}, trials={d.nct.nunique()}, events={d.y[d.obs].sum()}, censored arms={(~d.obs).sum()}, sigma={np.exp(r.x[-1]):.2f}, conv={r.success}")
    print(out.round(4).to_string()); out["model"]=label; return out
R=[]
# ---- H1: semaglutide dose tiers ----
def tier(r):
    if r.molecule=="placebo": return 0
    d=r.dose_mg
    if np.isnan(d): return np.nan
    if r.oral: return 1 if d<=3 else 2 if d<=7 else 3 if d<=14 else 4 if d<=25 else 5
    return 1 if d<=0.5 else 2 if d<=1.0 else 3 if d<=2.4 else 4 if d<=8 else 5
st=A[A.molecule=="semaglutide"].nct.unique()
h1=A[A.nct.isin(st)&A.molecule.isin(["semaglutide","placebo"])].copy(); h1["tier"]=h1.apply(tier,axis=1); h1=h1.dropna(subset=["tier"])
h1["oral"]=h1.oral.astype(int)
print(h1.groupby(["oral","tier"]).agg(arms=("N","size"),N=("N","sum"),dys=("dys_max","sum"),listed=("listed_dys","sum")).to_string())
for lab,dd in [("H1 primary (listing trials)",h1[h1.listed_dys]),("H1 sens: censored all trials",h1)]:
    R.append(fit(setup(dd,"dys_max","listed_dys"),["tier","oral"],lab))
R.append(fit(setup(h1[h1.listed_dys],"dys_sum","listed_dys").assign(y=lambda x:np.minimum(x.y,x.N)),["tier","oral"],"H1 sens: dys_sum"))
# negative control: nausea (other AE; listed if non-missing)
h1n=h1.copy(); h1n["nl"]=h1n.groupby("nct").nausea.transform(lambda s:s.notna().any()); h1n["nausea"]=h1n.nausea.fillna(0)
R.append(fit(setup(h1n,"nausea","nl"),["tier","oral"],"H1 negative control: nausea (censored)"))
# ---- H2: class vs weight loss, active arms ----
h2=A[A.cls!="placebo"].copy()
h2["wl"]=-np.where(h2.wt_pl_adj.notna(),h2.wt_pl_adj,h2.wt_pct)/5         # weight loss per 5 percentage points
h2["abs_wt"]=h2.wt_pl_adj.isna().astype(int)
h2=h2.dropna(subset=["wl"])
h2["GIP"]=h2.cls.isin(["GIP_GLP1","GIP_GLP1_GCG"]).astype(int); h2["GCG_noGIP"]=(h2.cls=="GLP1_GCG").astype(int)
h2["T2D"]=(h2["pop"]=="T2D").astype(int)
print("\nH2 arms by class:"); print(h2.groupby(["cls","molecule"]).agg(arms=("N","size"),N=("N","sum"),dys=("dys_max","sum"),wl_mean=("wl",lambda s:5*s.mean()),listed=("listed_dys","sum")).round(1).to_string())
h2.to_csv("h2_arms.csv",index=False)
for lab,dd in [("H2 primary (listing trials)",h2[h2.listed_dys]),("H2 sens: censored all trials",h2)]:
    try: R.append(fit(setup(dd,"dys_max","listed_dys"),["GIP","GCG_noGIP","wl","abs_wt","T2D"],lab))
    except Exception as e: print(lab,"FAILED",e)
    try: R.append(fit(setup(dd,"dys_max","listed_dys"),["wl","abs_wt","T2D"],lab+" | weight only"))
    except Exception as e: print(lab,"FAILED",e)
# ---- EXPLORATORY (added after H2 result; see DEVIATIONS.md #4): molecule-specific terms ----
h2["tirz"]=(h2.molecule=="tirzepatide").astype(int); h2["reta"]=(h2.molecule=="retatrutide").astype(int)
for lab,dd in [("EXPL tirz+reta separate (listing)",h2[h2.listed_dys]),("EXPL tirz+reta separate (censored)",h2)]:
    try: R.append(fit(setup(dd,"dys_max","listed_dys"),["tirz","reta","GCG_noGIP","wl","abs_wt","T2D"],lab))
    except Exception as e: print(lab,"FAILED",e)
# within-semaglutide: dose tier vs weight loss head-to-head (both in model)
hs=h2[h2.molecule=="semaglutide"].copy(); hs["tier"]=hs.apply(tier,axis=1); hs=hs.dropna(subset=["tier"])
for lab,dd in [("EXPL semaglutide: tier + weight (censored)",hs)]:
    try: R.append(fit(setup(dd,"dys_max","listed_dys"),["tier","wl","oral","abs_wt"],lab))
    except Exception as e: print(lab,"FAILED",e)
# ---- H3: tirzepatide vs semaglutide >=2.4 mg sc / >=25 mg oral ----
h3=A[(A.molecule=="tirzepatide")|((A.molecule=="semaglutide")&(((~A.oral)&(A.dose_mg>=2.4))|((A.oral)&(A.dose_mg>=25))))].copy()
h3["tirz"]=(h3.molecule=="tirzepatide").astype(int)
print("\nH3 arms:"); print(h3.groupby(["molecule","listed_dys"]).agg(arms=("N","size"),N=("N","sum"),dys=("dys_max","sum")).to_string())
for lab,dd in [("H3 primary (listing trials)",h3[h3.listed_dys]),("H3 sens: censored all trials",h3)]:
    try: R.append(fit(setup(dd,"dys_max","listed_dys"),["tirz"],lab))
    except Exception as e: print(lab,"FAILED",e)
pd.concat(R).to_csv("model_results.csv")
