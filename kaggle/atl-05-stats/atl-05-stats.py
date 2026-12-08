# ATL-05: the PROTOCOL_ATLAS.md decision rule, applied identically to every panel file from atl-01..04.
#  adjusted detection: logistic detection ~ log(total counts) within the group, evaluated at the group's median depth
#  background: 95th percentile of the null panel (null genes detected in >10% of cells in any compartment of the dataset
#              are dropped as genuinely expressed there; DEVIATIONS_ATLAS item 4); call = adj > p95 AND >= 10 detecting cells
#  enrichment: among neurons, OR of nociceptor vs other neuron, adjusted for log depth, vs the null OR 95th percentile
import glob, warnings, numpy as np, pandas as pd, statsmodels.api as sm
warnings.filterwarnings("ignore")
TARGETS=["GLP1R","GIPR","GCGR","CALCR","RAMP1","RAMP2","RAMP3"]
NULL="ALB APOA1 APOC3 FGA FGB SERPINC1 CYP2E1 HP AHSG SFTPC SFTPB SFTPA1 SFTPA2 MYH6 MYH7 NPPA NPPB MYL7 ACTA1 MYH1 MYH2 CKM MYLPF INS GCG PRSS1 CPA1 CELA3A CTRB1 PNLIP TG TPO PRL GH1 LHB UMOD SLC34A1 NPHS1 NPHS2 GKN1 GKN2 LIPF PGA3 PRM1 PRM2 STATH HTN3 CSN2 LALBA KLK3 ".split()
SENS=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
def expit(z): return 1/(1+np.exp(-z))
def adj_det(y,lx,at):
    k=int(y.sum()); n=len(y)
    if k==0: return 0.0,k
    if k==n: return 1.0,k
    try:
        r=sm.GLM(y,sm.add_constant(lx),family=sm.families.Binomial()).fit()
        return float(expit(r.params[0]+r.params[1]*at)),k
    except Exception: return k/n,k
def firth(X,y,it=60,tol=1e-8):
    """Firth-penalized logistic regression (Jeffreys prior); finite estimates under separation. Returns coefficients."""
    b=np.zeros(X.shape[1])
    for _ in range(it):
        p=1/(1+np.exp(-X@b)); w=p*(1-p); I=X.T@(X*w[:,None])
        try: Ii=np.linalg.inv(I)
        except np.linalg.LinAlgError: Ii=np.linalg.pinv(I)
        h=w*np.einsum("ij,jk,ik->i",X,Ii,X); U=X.T@(y-p+h*(0.5-p)); step=Ii@U
        mx=np.abs(step).max()
        if mx>5: step=step*5/mx
        b=b+step
        if np.abs(step).max()<tol: break
    return b
def noc_or(y,lx,isn):
    """depth-adjusted nociceptor vs other-neuron odds ratio, Firth-penalized (DEVIATIONS_ATLAS item 5)."""
    if y.sum()<5 or y.sum()==len(y): return np.nan
    X=np.column_stack([np.ones(len(y)),lx-lx.mean(),isn.astype(float)])
    return float(np.exp(firth(X,y)[2]))
calls=[]; enr=[]; amy=[]; persample=[]
for f in sorted(glob.glob("/kaggle/input/**/panel_*.csv.gz",recursive=True)):
    D=pd.read_csv(f,index_col=0); ds=D.dataset.iloc[0]; genes=[g for g in TARGETS+NULL+SENS if g in D.columns]
    D=D[D.total>0]; lx_all=np.log(D.total.values)
    fr=D.groupby("compartment")[[g for g in NULL if g in D.columns]].apply(lambda t:(t>0).mean())
    null_ok=[g for g in fr.columns if fr[g].max()<=0.10]; dropped=[g for g in fr.columns if g not in null_ok]
    print(f"== {ds}: {len(D)} cells; null genes used {len(null_ok)} (dropped as expressed: {dropped})")
    groups=[("compartment",c,D.compartment==c) for c in D.compartment.unique()]
    groups+=[("subtype",s,D.subtype==s) for s,nn in D.subtype.value_counts().items() if nn>=50 and D.subtype.nunique()>1]
    for level,grp,mask in groups:
        T=D[mask.values]; lx=np.log(T.total.values); at=np.log(np.median(T.total.values)); res={}
        for g in genes:
            a,k=adj_det((T[g].values>0).astype(float),lx,at); res[g]=(a,k)
        nullv=np.array([res[g][0] for g in null_ok]); p95=float(np.percentile(nullv,95)) if len(nullv) else np.nan
        for g in genes:
            a,k=res[g]; cls="target" if g in TARGETS else ("null" if g in NULL else "sensitivity")
            calls.append(dict(dataset=ds,level=level,group=grp,gene=g,cls=cls,n=len(T),det=k,raw=k/len(T),adj=a,null_p95=p95,null_max=float(nullv.max()) if len(nullv) else np.nan,
                              null_n=len(nullv),median_total=float(np.median(T.total)),call=bool(a>p95 and k>=10)))
        if level=="compartment":
            c1=(T.get("CALCR",pd.Series(0,index=T.index))>0); cr=pd.Series(False,index=T.index)
            for r in ["RAMP1","RAMP2","RAMP3"]:
                if r in T: cr|=(T[r]>0)
            amy.append(dict(dataset=ds,group=grp,n=len(T),calcr=int(c1.sum()),calcr_ramp=int((c1&cr).sum()),frac_calcr_ramp=float((c1&cr).mean())))
    N=D[D.compartment.isin(["nociceptor","other neuron"])]
    if N.compartment.nunique()==2 and len(N)>200:
        isn=(N.compartment=="nociceptor").values; lx=np.log(N.total.values)
        ors={g:noc_or((N[g].values>0).astype(float),lx,isn) for g in genes}
        nullor=np.array([ors[g] for g in null_ok if np.isfinite(ors[g])]); p95=float(np.percentile(nullor,95)) if len(nullor)>=5 else np.nan
        for g in genes:
            enr.append(dict(dataset=ds,gene=g,cls="target" if g in TARGETS else ("null" if g in NULL else "sensitivity"),OR=ors[g],null_or_p95=p95,null_or_n=len(nullor),
                            det_noc=int((N.loc[isn,g]>0).sum()),enriched=bool(np.isfinite(ors[g]) and np.isfinite(p95) and ors[g]>p95 and (N.loc[isn,g]>0).sum()>=10)))
    if "nociceptor" in set(D.compartment):
        T=D[D.compartment=="nociceptor"]
        for smp,Ts in T.groupby("sample"):
            if len(Ts)<30: continue
            lx=np.log(Ts.total.values); at=np.log(np.median(Ts.total.values))
            nullv=np.array([adj_det((Ts[g].values>0).astype(float),lx,at)[0] for g in null_ok]); p95=float(np.percentile(nullv,95)) if len(nullv) else np.nan
            for g in [x for x in TARGETS if x in Ts.columns]:
                a,k=adj_det((Ts[g].values>0).astype(float),lx,at)
                persample.append(dict(dataset=ds,sample=smp,gene=g,n=len(Ts),det=k,adj=a,null_p95=p95,above=bool(a>p95)))
C=pd.DataFrame(calls); E=pd.DataFrame(enr); A=pd.DataFrame(amy); PS=pd.DataFrame(persample); PS.to_csv("atlas_persample_nociceptor.csv",index=False)
C.to_csv("atlas_calls.csv",index=False); E.to_csv("atlas_enrichment.csv",index=False); A.to_csv("atlas_amylin.csv",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_rows",500)
t=C[(C.level=="compartment")&(C.cls=="target")]
print(t.assign(adj_pct=(100*t.adj).round(3),p95_pct=(100*t.null_p95).round(3))[["dataset","group","gene","n","det","adj_pct","p95_pct","call"]].to_string())
print(E[E.cls=="target"].round(3).to_string()); print(A.to_string())
print("subtype-level calls (targets):"); print(C[(C.level=="subtype")&(C.cls=="target")&(C.call)][["dataset","group","gene","n","det","adj","null_p95"]].to_string())
