# ATL-08: robustness addendum, panel-based (DEVIATIONS_ATLAS item 10, criteria a-e; maximum hidden fraction for GLP1R).
# Reads the panel files of atl-01..07; the primary decision rule is re-implemented exactly as in atl-05.
import glob, os, warnings, numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
warnings.filterwarnings("ignore"); pd.set_option("display.width",250); pd.set_option("display.max_rows",500)
TARGETS=["GLP1R","GIPR","GCGR","CALCR"]
ORGAN={'ALB':'liver','APOA1':'liver','APOC3':'liver','FGA':'liver','FGB':'liver','SERPINC1':'liver','CYP2E1':'liver','HP':'liver','AHSG':'liver','SFTPC':'lung','SFTPB':'lung','SFTPA1':'lung','SFTPA2':'lung','MYH6':'heart','MYH7':'heart','NPPA':'heart','NPPB':'heart','MYL7':'heart','ACTA1':'skeletal muscle','MYH1':'skeletal muscle','MYH2':'skeletal muscle','CKM':'skeletal muscle','MYLPF':'skeletal muscle','INS':'pancreas (endocrine)','GCG':'pancreas (endocrine)','PRSS1':'pancreas (exocrine)','CPA1':'pancreas (exocrine)','CELA3A':'pancreas (exocrine)','CTRB1':'pancreas (exocrine)','PNLIP':'pancreas (exocrine)','TG':'thyroid','TPO':'thyroid','PRL':'pituitary','GH1':'pituitary','LHB':'pituitary','UMOD':'kidney','SLC34A1':'kidney','NPHS1':'kidney','NPHS2':'kidney','GKN1':'stomach','GKN2':'stomach','LIPF':'stomach','PGA3':'stomach','PRM1':'testis','PRM2':'testis','STATH':'salivary gland','HTN3':'salivary gland','CSN2':'mammary gland','LALBA':'mammary gland','KLK3':'prostate'}
NULL=list(ORGAN)
NEURONAL={"nociceptor","other neuron","TRPM8 neuron","dorsal-horn neuron","vagal sensory neuron","sympathetic neuron"}
EXCL_FOR_NEURON=["MPZ","SOX10","FABP7","PTPRC","DCN","APOE","PECAM1","COL1A1"]
EXCL_FOR_GLIA=["SNAP25","RBFOX3","PRDM12","SCN10A","NEFH","CALCA","TAC1","PVALB"]
SKIN={"keratinocyte":["KRT14","KRT10","KRT5"],"fibroblast":["COL1A1","DCN"],"endothelial":["PECAM1","VWF"],"immune":["PTPRC","CD3E","LYZ","TPSAB1"],
      "melanocyte":["PMEL","MLANA"],"smooth muscle/pericyte":["ACTA2","RGS5"]}
CONTROL=("islet","hindbrain","nodose")
def expit(z): return 1/(1+np.exp(-z))
def adj_det(y,lx,at):
    k=int(y.sum()); n=len(y)
    if k==0: return 0.0,k
    if k==n: return 1.0,k
    try:
        r=sm.GLM(y,sm.add_constant(lx),family=sm.families.Binomial()).fit(); return float(expit(r.params[0]+r.params[1]*at)),k
    except Exception: return k/n,k
def rates(T,genes,thr=1):
    lx=np.log(T.total.values); at=np.log(np.median(T.total.values))
    return {g:adj_det((T[g].values>=thr).astype(float),lx,at) for g in genes}
def cp_upper(k,n,a=0.05): return 1.0 if k>=n else float(stats.beta.ppf(1-a/2,k+1,n-k))
files=sorted(glob.glob("/kaggle/input/**/panel_*.csv.gz",recursive=True)) or sorted(glob.glob(os.environ.get("PANELS",".")+"/panel_*.csv.gz"))
P={}
for f in files:
    D=pd.read_csv(f,index_col=0); D=D[D.total>0]; P[D.dataset.iloc[0]]=D
print("datasets:",list(P))
# ---------- islet capture probability for the maximum hidden fraction
rng=np.random.default_rng(7)
def capture_curve(B):
    """per-cell GLP1R capture probability of GLP1R-expressing cells, as a function of target depth (binomial thinning)."""
    def q(d):
        T=B[B.total>=d]
        if len(T)<50: T=B; d=None
        v=[]
        for _ in range(20):
            p=np.ones(len(T)) if d is None else d/T.total.values
            v.append(np.mean(rng.binomial(T.GLP1R.values.astype(int),np.minimum(p,1))>0))
        return float(np.mean(v)),(len(T) if d else -len(T))
    return q
cap={}
hk=[k for k in P if "human islet" in k]
if hk: cap["human"]=capture_curve(P[hk[0]][P[hk[0]].compartment=="beta"])
mk=[k for k in P if "mouse islet" in k]
if mk:
    M=P[mk[0]]; best=M.groupby("subtype").GLP1R.apply(lambda s:(s>0).mean()).idxmax(); print("mouse islet capture cluster",best)
    cap["mouse"]=capture_curve(M[M.subtype==best])
# ---------- primary calls (exact atl-05 rule) + criteria
calls=[]; crit=[]; hidden=[]; persample=[]; ambient=[]
for ds,D in P.items():
    nullc=[g for g in NULL if g in D]; fr=D.groupby("compartment")[nullc].apply(lambda t:(t>0).mean())
    null_ok=[g for g in nullc if fr[g].max()<=0.10]
    fr2=D.groupby("compartment")[nullc].apply(lambda t:(t>=2).mean()); null_ok2=[g for g in nullc if fr2[g].max()<=0.10]
    tg=[g for g in TARGETS if g in D]
    for comp,T in D.groupby("compartment"):
        if len(T)<50: continue
        r1=rates(T,tg+null_ok); r2=rates(T,tg+null_ok2,thr=2)
        nv=np.array([r1[g][0] for g in null_ok]); nv2=np.array([r2[g][0] for g in null_ok2])
        p95,p99,p90=np.percentile(nv,[95,99,90]); p95_2=np.percentile(nv2,95) if len(nv2) else np.nan
        organs=sorted({ORGAN[g] for g in null_ok}); loo={o:np.percentile([r1[g][0] for g in null_ok if ORGAN[g]!=o],95) for o in organs}
        for g in tg:
            a,k=r1[g]; a2,k2=r2[g]; call=bool(a>p95 and k>=10)
            calls.append(dict(dataset=ds,compartment=comp,gene=g,n=len(T),det=k,adj=a,p95=p95,call=call))
            if g=="GLP1R" and not any(c in ds for c in ("islet","hindbrain")):
                sp="mouse" if ("mouse" in ds or "nodose" in ds) else "human"
                if sp in cap:
                    q,nq=cap[sp](np.median(T.total)); u=cp_upper(k,len(T))
                    hidden.append(dict(dataset=ds,compartment=comp,n=len(T),det=k,median_depth=float(np.median(T.total)),capture_q=q,capture_cells=nq,
                                       upper95_detection=u,max_hidden_fraction=min(1.0,u/q) if q>0 else np.nan,lenient_call=bool(a>p90 and k>=5)))
            if not call or any(c in ds for c in CONTROL): continue
            # (d) per-sample
            ps=[]
            for smp,Ts in T.groupby("sample"):
                if len(Ts)<30: continue
                rs=rates(Ts,[g]+null_ok); pv=np.percentile([rs[x][0] for x in null_ok],95); ps.append(rs[g][0]>pv)
                persample.append(dict(dataset=ds,compartment=comp,gene=g,sample=smp,n=len(Ts),det=rs[g][1],adj=rs[g][0],p95=pv,above=bool(rs[g][0]>pv)))
            # (e) ambient, panel-based (worst-case marker contamination; soup = pooled other compartments)
            R=D[D.compartment!=comp]
            if comp in SKIN: ex=[m for t,ms in SKIN.items() if t!=comp for m in ms]
            elif comp in NEURONAL: ex=EXCL_FOR_NEURON
            else: ex=EXCL_FOR_GLIA
            ex=[m for m in ex if m in D and R[m].sum()>0 and (R[m]>0).mean()>(T[m]>0).mean()]
            rho={m:(T[m].sum()/T.total.sum())/(R[m].sum()/R.total.sum()) for m in ex}
            def exp_det(gene,rh): mu=R[gene].sum()/R.total.sum(); return float(np.sum(1-np.exp(-rh*T.total.values*mu)))
            if rho:
                rmax=max(rho.values()); rmed=float(np.median(list(rho.values())))
                e_max=exp_det(g,rmax); e_med=exp_det(g,rmed)
                calib=np.mean([(T[x]>0).sum()>exp_det(x,rmax) for x in null_ok if R[x].sum()>0]) if null_ok else np.nan
                ambient.append(dict(dataset=ds,compartment=comp,gene=g,obs=k,exp_rho_max=e_max,exp_rho_med=e_med,rho_max=rmax,rho_max_marker=max(rho,key=rho.get),
                                    rho_med=rmed,markers=",".join(ex),null_obs_gt_exp_frac=calib))
                amb_ok=bool(k>e_max)
            else: amb_ok=None; e_max=np.nan
            crit.append(dict(dataset=ds,compartment=comp,gene=g,n=len(T),det=k,adj=a,p95=p95,
                a_2umi=bool(a2>p95_2 and k2>=10),b_p99=bool(a>p99 and k>=10),c_leave_organ_out=bool(all(a>v for v in loo.values())),
                c_worst_organ=min(loo,key=lambda o:a-loo[o]),d_samples_above=f"{sum(ps)}/{len(ps)}",d_ok=bool(len(ps)>0 and np.mean(ps)>=0.5),
                e_ambient_ok=amb_ok,e_obs=k,e_expected_worstcase=e_max))
C=pd.DataFrame(crit); C["robust_a_to_e"]=C[["a_2umi","b_p99","c_leave_organ_out","d_ok"]].all(axis=1)&(C.e_ambient_ok==True)
for n_,X in [("robust_criteria.csv",C),("robust_calls_reproduced.csv",pd.DataFrame(calls)),("robust_max_hidden_fraction.csv",pd.DataFrame(hidden)),
            ("robust_persample.csv",pd.DataFrame(persample)),("robust_ambient_panel.csv",pd.DataFrame(ambient))]: X.to_csv(n_,index=False)
print("\n== criteria for positive calls\n",C.round(4).to_string())
print("\n== ambient\n",pd.DataFrame(ambient).round(4).to_string())
H=pd.DataFrame(hidden); print("\n== GLP1R maximum hidden fraction\n",H.round(4).to_string())
