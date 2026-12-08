# ATL-11: one-time export of plot-ready tables for the receptor paper's figures (figures kernel atl-12 only draws).
# Inputs: npd-18, npd-19 (detectability), atl-05 v4 (atlas calls), atl-08 (robustness), atl-09/atl-10 (deep robustness).
import glob, os, numpy as np, pandas as pd
from scipy import stats
ROOTS=["/kaggle/input",os.environ.get("FIGIN",".")]
def find(name,required=True):
    for r in ROOTS:
        h=sorted(glob.glob(f"{r}/**/{name}",recursive=True))
        if h: return h
    if required: raise FileNotFoundError(name)
    return []
rd=lambda n: pd.concat([pd.read_csv(f) for f in find(n)],ignore_index=True)
T4=["GLP1R","GIPR","GCGR","CALCR"]
# ---------- Figure 2: human nociceptors (short-communication analyses) + maximum hidden fraction
D=pd.read_csv(find("detectability_panel.csv")[0]); I=pd.read_csv(find("islet_thinned_detection.csv")[0])
D.to_csv("f2_panel.csv",index=False); I.to_csv("f2_islet_thinned.csv",index=False)
rows=[]
for ds in ["GSE168243","GSE201586","GSE310000"]:
    r=D[(D.dataset==ds)&(D.group=="nociceptors")&(D.gene=="GLP1R")].iloc[0]; n=int(r.n); k=int(round(r.frac1*n))
    q=float(I[(I.cell_type=="beta")&(I.depth_of==ds)&(I.gene=="GLP1R")]["mean"].iloc[0])
    lo=0.0 if k==0 else stats.beta.ppf(0.025,k,n-k+1); up=stats.beta.ppf(0.975,k+1,n-k)
    rows.append(dict(dataset=ds,n=n,det=k,rate=k/n,rate_lo=lo,rate_hi=up,capture_q=q,max_hidden=min(1,up/q)))
H=pd.DataFrame(rows); K=H.det.sum(); E=(H.n*H.capture_q).sum(); up=stats.chi2.ppf(0.975,2*(K+1))/2
H=pd.concat([H,pd.DataFrame([dict(dataset="pooled",n=H.n.sum(),det=K,rate=K/H.n.sum(),capture_q=E/H.n.sum(),max_hidden=up/E)])])
H.to_csv("f2_hidden.csv",index=False); print(H.round(4).to_string())
# ---------- Figure 3: human pathway map (atlas rule, compartment level)
C=pd.read_csv(find("atlas_calls.csv")[0])
HUM={"GSE168243 human DRG":("DRG","GSE168243"),"GSE201586 Jung human DRG":("DRG","GSE201586"),"GSE310000 human DRG":("DRG","GSE310000"),
     "GSE249746 human DRG single-soma":("DRG","GSE249746 (soma)"),"GSE197289 human TG":("Trigeminal ganglion","GSE197289"),
     "GSE190442 human spinal cord":("Spinal cord","GSE190442"),"GSE130973 human skin":("Skin","GSE130973"),"GSE202491 human islet":("Islet (control)","GSE202491")}
M=C[(C.level=="compartment")&C.gene.isin(T4)&C.dataset.isin(HUM)].copy()
M["tissue"]=M.dataset.map(lambda d:HUM[d][0]); M["ds"]=M.dataset.map(lambda d:HUM[d][1])
M["log2_ratio"]=np.log2((M.adj+1e-4)/(M.null_p95+1e-4))
crit=pd.read_csv(find("robust_criteria.csv")[0])
crit=crit[~crit.dataset.str.contains("no depth")]
M=M.merge(crit[["dataset","compartment","gene","robust_a_to_e"]].rename(columns={"compartment":"group"}),on=["dataset","group","gene"],how="left")
M.to_csv("f3_map.csv",index=False); print(M[M.call][["ds","group","gene","adj","null_p95","robust_a_to_e"]].to_string())
# ---------- Figure 4: species, positive controls, sensitivity and hidden fraction
J=C[C.dataset.str.contains("Jung")&(C.level=="compartment")].copy()
J["species"]=J.dataset.str.extract(r"Jung (human|macaque|mouse|guinea pig)")[0]; J["filter"]=np.where(J.dataset.str.contains("no depth"),"none","class-relative")
J[J.gene.isin(T4)].to_csv("f4_species_targets.csv",index=False)
J[(J.cls=="sensitivity")&(J.group=="nociceptor")].to_csv("f4_species_sens.csv",index=False)
P=C[C.dataset.str.contains("hindbrain|mouse islet|mouse nodose|mouse TG|human islet")&(C.gene=="GLP1R")].copy(); P.to_csv("f4_controls.csv",index=False)
MH=pd.read_csv(find("robust_max_hidden_fraction.csv")[0]); MH.to_csv("f4_hidden.csv",index=False)
# ---------- Figure 5: robustness of positive calls
deep=[]
for f in find("deep_calls.csv",required=False): deep.append(pd.read_csv(f))
amb=[]
for f in find("deep_ambient.csv",required=False): amb.append(pd.read_csv(f))
R=crit.copy()
if deep:
    Dp=pd.concat(deep); Dp["dataset"]=Dp.dataset.str.replace(" no depth filter","")
    f=Dp.groupby(["dataset","group","gene"]).apply(lambda t:pd.Series({"f_res_called":int(t.call.sum()),"f_res_n":len(t)})).reset_index().rename(columns={"group":"compartment"})
    R=R.merge(f,on=["dataset","compartment","gene"],how="left")
if amb:
    A=pd.concat(amb); A=A[A.rho_kind=="rho_max"].groupby(["dataset","compartment","gene"]).agg(e2_obs=("obs","sum"),e2_exp=("expected","sum")).reset_index()
    R=R.merge(A,on=["dataset","compartment","gene"],how="left")
R.to_csv("f5_criteria.csv",index=False); print(R.to_string())
pd.read_csv(find("robust_persample.csv")[0]).to_csv("f5_persample.csv",index=False)
ps=[pd.read_csv(f) for f in find("deep_persample_sub.csv",required=False)]
if ps: pd.concat(ps).to_csv("f5_persample_subclusters.csv",index=False)
sm=[pd.read_csv(f) for f in find("deep_subtype_markers.csv",required=False)]
if sm: pd.concat(sm).to_csv("f5_subtype_markers.csv",index=False)
sc_=[pd.read_csv(f) for f in find("deep_subtype_calls.csv",required=False)]
if sc_: pd.concat(sc_).to_csv("f5_subtype_calls.csv",index=False)
print("exported:",sorted(x for x in os.listdir(".") if x.startswith("f")))
