# NPD-21: clinical robustness addendum (DEVIATIONS.md item 11). Same arms.csv, same GLMM and contrast code as npd-06/npd-13.
import glob, os, numpy as np, pandas as pd
from scipy import stats, optimize, special
from statsmodels.tools.numdiff import approx_hess
from joblib import Parallel, delayed
pd.set_option("display.width",250); pd.set_option("display.max_rows",300)
f=sorted(glob.glob("/kaggle/input/**/arms.csv",recursive=True)) or [os.environ.get("ARMS","arms.csv")]
A0=pd.read_csv(f[0]); A0=A0[(A0.N>0)&(~A0.combo)].copy(); A0["thr"]=A0.thr.fillna(5.0)
# ---------------- H1 (identical to npd-06)
inc=A0[A0.cls.isin(["GLP1","GIP_GLP1","GIP_GLP1_GCG","GLP1_GCG"])].nct.unique()
A=A0[A0.nct.isin(inc)&A0.cls.isin(["GLP1","GIP_GLP1","GIP_GLP1_GCG","GLP1_GCG","placebo"])].copy()
def setup(df,ycol,listcol):
    d=df.copy(); d["obs"]=d[listcol]|(d.thr<=0); d["y"]=np.where(d[listcol],d[ycol],0).astype(int)
    d["c"]=np.maximum(np.ceil(d.thr/100*d.N)-1,0).astype(int); return d
GH_x,GH_w=special.roots_hermite(30)
def fit(d,X,se=True):
    Xm=np.column_stack([np.ones(len(d)),d[X].to_numpy(float)])
    tr=pd.factorize(d.nct)[0]; y=d.y.to_numpy(); N=d.N.to_numpy(); c=d.c.to_numpy(); obs=d.obs.to_numpy()
    def nll(th):
        b=th[:-1]; s=np.exp(th[-1]); eta=Xm@b; a=np.sqrt(2)*s*GH_x; P=special.expit(eta[:,None]+a[None,:])
        L=np.where(obs[:,None],stats.binom.logpmf(y[:,None],N[:,None],P),stats.binom.logcdf(c[:,None],N[:,None],P))
        T=np.zeros((tr.max()+1,len(GH_x))); np.add.at(T,tr,L)
        return -np.sum(special.logsumexp(T+np.log(GH_w/np.sqrt(np.pi))[None,:],axis=1))
    th0=np.r_[np.zeros(Xm.shape[1]),0.0]; th0[0]=-4
    r=optimize.minimize(nll,th0,method="BFGS",options={"maxiter":5000})
    r=optimize.minimize(nll,r.x,method="Nelder-Mead",options={"maxiter":20000,"xatol":1e-6,"fatol":1e-8})
    b=r.x[1]
    if not se: return b
    V=np.linalg.pinv(approx_hess(r.x,nll)); s=np.sqrt(np.diag(V))[1]
    return b,s
def tier(r):
    if r.molecule=="placebo": return 0
    d=r.dose_mg
    if np.isnan(d): return np.nan
    if r.oral: return 1 if d<=3 else 2 if d<=7 else 3 if d<=14 else 4 if d<=25 else 5
    return 1 if d<=0.5 else 2 if d<=1.0 else 3 if d<=2.4 else 4 if d<=8 else 5
st=A[A.molecule=="semaglutide"].nct.unique()
h1=A[A.nct.isin(st)&A.molecule.isin(["semaglutide","placebo"])].copy(); h1["tier"]=h1.apply(tier,axis=1); h1=h1.dropna(subset=["tier"]); h1["oral"]=h1.oral.astype(int)
P=h1[h1.listed_dys].copy(); R=[]
def row(label,d,X=("tier","oral")):
    X=[x for x in X if d[x].nunique()>1]
    try:
        b,s=fit(setup(d,"dys_max","listed_dys"),X)
        R.append(dict(analysis=label,trials=d.nct.nunique(),arms=len(d),OR=np.exp(b),lo=np.exp(b-1.96*s),hi=np.exp(b+1.96*s),p=2*stats.norm.sf(abs(b/s))))
    except Exception as e: R.append(dict(analysis=label,trials=d.nct.nunique(),arms=len(d),error=repr(e)[:200]))
    print(R[-1],flush=True)
row("H1 primary (reproduction)",P)
for t in sorted(P.nct.unique()): row(f"H1 LOO drop {t}",P[P.nct!=t])
pl=P[P.molecule=="placebo"]
sc_=P[(P.molecule=="placebo")|(P.oral==0)]; sc_=sc_[sc_.nct.isin(sc_[sc_.molecule=="semaglutide"].nct)]; row("H1 subcutaneous only",sc_)
or_=P[(P.molecule=="placebo")|(P.oral==1)]; or_=or_[or_.nct.isin(P[(P.molecule=="semaglutide")&(P.oral==1)].nct)]; row("H1 oral only",or_)
for pop in ["T2D","obesity"]: row(f"H1 population {pop}",P[P["pop"]==pop])
# trial-cluster bootstrap
trials=P.nct.unique(); rng=np.random.default_rng(20261207); B=int(os.environ.get("NB",1000))
def boot(seed):
    r=np.random.default_rng(seed); pick=r.choice(trials,len(trials),replace=True)
    d=pd.concat([P[P.nct==t].assign(nct=f"{t}_{i}") for i,t in enumerate(pick)])
    if d.tier.nunique()<2: return np.nan
    try: return float(fit(setup(d,"dys_max","listed_dys"),["tier","oral"] if d.oral.nunique()>1 else ["tier"],se=False))
    except Exception: return np.nan
bs=np.array(Parallel(n_jobs=-1)(delayed(boot)(s) for s in rng.integers(0,2**31,B))); bs=bs[np.isfinite(bs)]
R.append(dict(analysis=f"H1 trial-cluster bootstrap ({len(bs)} of {B} fits)",trials=len(trials),OR=float(np.exp(np.median(bs))),lo=float(np.exp(np.percentile(bs,2.5))),hi=float(np.exp(np.percentile(bs,97.5))),p=float(np.mean(bs<=0))))
print(R[-1])
H1=pd.DataFrame(R); H1.to_csv("h1_robustness.csv",index=False)
# ---------------- B1 (identical contrast construction to npd-13)
S=A0[A0.molecule.isin(["semaglutide","tirzepatide","placebo"])].copy()
def contrasts(mol):
    D=[]
    for nct,t in S.groupby("nct"):
        if not t.listed_dys.any(): continue
        act=t[t.molecule==mol].dropna(subset=["dose_mg"])
        if act.dose_mg.nunique()>=2:
            hi=act[act.dose_mg==act.dose_mg.max()]; lo=act[act.dose_mg==act.dose_mg.min()]
            D.append(dict(nct=nct,a=int(hi.dys_max.sum()),n1=int(hi.N.sum()),c=int(lo.dys_max.sum()),n2=int(lo.N.sum())))
    return pd.DataFrame(D)
def logrr(a,n1,c,n2,cc="half"):
    if a==0 and c==0: return None
    if a==0 or c==0:
        if cc=="half": a,c,n1,n2=a+0.5,c+0.5,n1+1,n2+1
        else:   # treatment-arm continuity correction (Sweeting 2004): k/(arm ratio)
            R_=n2/n1; ka=1/(R_+1); kc=R_/(R_+1); a,c,n1,n2=a+ka,c+kc,n1+2*ka,n2+2*kc
    return np.log((a/n1)/(c/n2)),np.sqrt(1/a-1/n1+1/c-1/n2)
def pool(T,hksj=False,cc="half"):
    L=[];V=[]
    for _,r in T.iterrows():
        x=logrr(r.a,r.n1,r.c,r.n2,cc)
        if x: L.append(x[0]); V.append(x[1]**2)
    L=np.array(L); V=np.array(V); w=1/V; k=len(L); fe=np.sum(w*L)/np.sum(w); Q=np.sum(w*(L-fe)**2)
    tau2=max(0,(Q-(k-1))/(np.sum(w)-np.sum(w**2)/np.sum(w))) if k>1 else 0; ws=1/(V+tau2); m=np.sum(ws*L)/np.sum(ws)
    if hksj and k>1:
        q=np.sum(ws*(L-m)**2)/(k-1); se=np.sqrt(max(q,1e-12)/np.sum(ws)); crit=stats.t.ppf(0.975,k-1); p=2*stats.t.sf(abs(m/se),k-1)
    else: se=np.sqrt(1/np.sum(ws)); crit=1.96; p=2*stats.norm.sf(abs(m/se))
    return dict(k=k,RR=np.exp(m),lo=np.exp(m-crit*se),hi=np.exp(m+crit*se),p=p)
def mh(T):
    T=T[(T.a+T.c)>0]; N=T.n1+T.n2
    R_=np.sum(T.a*T.n2/N)/np.sum(T.c*T.n1/N)
    P_=np.sum((T.n1*T.n2*(T.a+T.c)-T.a*T.c*N)/N**2); v=P_/(np.sum(T.a*T.n2/N)*np.sum(T.c*T.n1/N))
    s=np.sqrt(v); return dict(k=len(T),RR=R_,lo=np.exp(np.log(R_)-1.96*s),hi=np.exp(np.log(R_)+1.96*s),p=2*stats.norm.sf(abs(np.log(R_)/s)))
O=[]
for mol in ["semaglutide","tirzepatide"]:
    T=contrasts(mol); print(mol,"\n",T.to_string()); T.to_csv(f"b1_{mol}_trials.csv",index=False)
    O.append(dict(mol=mol,analysis="DL random effects (reproduction)",**pool(T)))
    O.append(dict(mol=mol,analysis="HKSJ",**pool(T,hksj=True)))
    O.append(dict(mol=mol,analysis="Mantel-Haenszel fixed (no correction)",**mh(T)))
    O.append(dict(mol=mol,analysis="DL, treatment-arm continuity correction",**pool(T,cc="tac")))
    for t in T.nct: O.append(dict(mol=mol,analysis=f"LOO drop {t}",**pool(T[T.nct!=t])))
B1=pd.DataFrame(O); B1.to_csv("b1_robustness.csv",index=False); print(B1.round(3).to_string())
# ---------------- verdicts (DEVIATIONS.md item 11)
loo=H1[H1.analysis.str.startswith("H1 LOO")]; bt=H1[H1.analysis.str.contains("bootstrap")].iloc[0]
print("\nH1 robust:",bool((loo.OR>1).all() and bt.lo>1),"| LOO OR range",round(loo.OR.min(),2),"-",round(loo.OR.max(),2),"| LOO with CI excluding 1:",int((loo.lo>1).sum()),"of",len(loo),"| bootstrap",round(bt.OR,2),round(bt.lo,2),round(bt.hi,2))
s=B1[B1.mol=="semaglutide"]; sl=s[s.analysis.str.startswith("LOO")]; hk=s[s.analysis=="HKSJ"].iloc[0]
print("B1 robust:",bool((sl.RR>1).all() and hk.lo>1),"| LOO RR range",round(sl.RR.min(),2),"-",round(sl.RR.max(),2),"| HKSJ",round(hk.RR,2),round(hk.lo,2),round(hk.hi,2))
