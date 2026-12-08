# NPD-13: Addendum B1 - randomized within-trial dose contrasts (semaglutide vs tirzepatide), NNH
import glob, numpy as np, pandas as pd
from scipy import stats
pd.set_option("display.width",250)
A=pd.read_csv(glob.glob("/kaggle/input/**/arms.csv",recursive=True)[0])
A=A[(A.N>0)&(~A.combo)&A.molecule.isin(["semaglutide","tirzepatide","placebo"])].copy()
def rr(a,n1,c,n2):
    if a==0 and c==0: return None
    if a==0 or c==0: a,c,n1,n2=a+0.5,c+0.5,n1+1,n2+1
    l=np.log((a/n1)/(c/n2)); se=np.sqrt(1/a-1/n1+1/c-1/n2); return l,se
def dl(rows,label):
    L=np.array([r["logRR"] for r in rows]); S=np.array([r["se"] for r in rows]); w=1/S**2
    fe=np.sum(w*L)/np.sum(w); Q=np.sum(w*(L-fe)**2); k=len(L); tau2=max(0,(Q-(k-1))/(np.sum(w)-np.sum(w**2)/np.sum(w))) if k>1 else 0
    ws=1/(S**2+tau2); m=np.sum(ws*L)/np.sum(ws); se=np.sqrt(1/np.sum(ws))
    I2=max(0,(Q-(k-1))/Q)*100 if Q>0 else 0
    out=dict(analysis=label,k=k,RR=np.exp(m),lo=np.exp(m-1.96*se),hi=np.exp(m+1.96*se),p=2*stats.norm.sf(abs(m/se)),logRR=m,se=se,tau2=tau2,I2=I2)
    print(out); return out
def contrasts(mol,listed_only=True):
    D=[];P=[]
    for nct,t in A.groupby("nct"):
        if listed_only and not t.listed_dys.any(): continue
        act=t[t.molecule==mol].dropna(subset=["dose_mg"]); pl=t[t.molecule=="placebo"]
        if act.dose_mg.nunique()>=2:
            hi=act[act.dose_mg==act.dose_mg.max()]; lo=act[act.dose_mg==act.dose_mg.min()]
            r=rr(hi.dys_max.sum(),hi.N.sum(),lo.dys_max.sum(),lo.N.sum())
            row=dict(nct=nct,mol=mol,contrast=f"{hi.dose_mg.iloc[0]:g} vs {lo.dose_mg.iloc[0]:g} mg",e_hi=int(hi.dys_max.sum()),n_hi=int(hi.N.sum()),e_lo=int(lo.dys_max.sum()),n_lo=int(lo.N.sum()))
            if r: row.update(logRR=r[0],se=r[1]); D.append(row)
            else: print("double zero excluded:",row)
        allact=t[t.molecule==mol]
        if len(pl) and len(allact):
            r=rr(allact.dys_max.sum(),allact.N.sum(),pl.dys_max.sum(),pl.N.sum())
            row=dict(nct=nct,mol=mol,contrast="any dose vs placebo",e_hi=int(allact.dys_max.sum()),n_hi=int(allact.N.sum()),e_lo=int(pl.dys_max.sum()),n_lo=int(pl.N.sum()))
            if r: row.update(logRR=r[0],se=r[1]); P.append(row)
            else: print("double zero excluded:",row)
    return D,P
R=[];T=[]
for mol in ["semaglutide","tirzepatide"]:
    D,P=contrasts(mol); T+=D+P
    print(f"\n== {mol} dose contrasts"); print(pd.DataFrame(D).round(3).to_string())
    print(f"== {mol} vs placebo"); print(pd.DataFrame(P).round(3).to_string())
    if D: R.append(dl(D,f"{mol}: highest vs lowest randomized dose"))
    if P: R.append(dl(P,f"{mol}: any dose vs placebo"))
R=pd.DataFrame(R); print(R.round(4).to_string())
# ratio of RRs (dose contrast)
for kind in ["highest vs lowest randomized dose","any dose vs placebo"]:
    s=R[R.analysis==f"semaglutide: {kind}"]; t=R[R.analysis==f"tirzepatide: {kind}"]
    if len(s) and len(t):
        d=s.logRR.iloc[0]-t.logRR.iloc[0]; se=np.hypot(s.se.iloc[0],t.se.iloc[0])
        print(f"Ratio of RRs semaglutide/tirzepatide ({kind}): {np.exp(d):.2f} ({np.exp(d-1.96*se):.2f}-{np.exp(d+1.96*se):.2f}), P={2*stats.norm.sf(abs(d/se)):.4f}")
# NNH: semaglutide 7.2 vs 2.4 mg (randomized trials containing both)
rows=[]
for nct,t in A[A.molecule=="semaglutide"].groupby("nct"):
    h=t[t.dose_mg==7.2]; l=t[t.dose_mg==2.4]
    if len(h) and len(l): rows.append((nct,h.dys_max.sum(),h.N.sum(),l.dys_max.sum(),l.N.sum()))
if rows:
    e1=sum(r[1] for r in rows); n1=sum(r[2] for r in rows); e2=sum(r[3] for r in rows); n2=sum(r[4] for r in rows)
    # Mantel-Haenszel risk difference
    w=[r[2]*r[4]/(r[2]+r[4]) for r in rows]; rd=sum(wi*(r[1]/r[2]-r[3]/r[4]) for wi,r in zip(w,rows))/sum(w)
    var=sum((wi**2)*((r[1]/r[2])*(1-r[1]/r[2])/r[2]+(r[3]/r[4])*(1-r[3]/r[4])/r[4]) for wi,r in zip(w,rows))/sum(w)**2
    lo,hi=rd-1.96*np.sqrt(var),rd+1.96*np.sqrt(var)
    print(f"\n7.2 vs 2.4 mg trials: {rows}\nMH risk difference {100*rd:.2f}% ({100*lo:.2f}-{100*hi:.2f}); NNH {1/rd:.1f} ({1/hi:.1f}-{1/lo:.1f})")
    R=pd.concat([R,pd.DataFrame([dict(analysis="NNH semaglutide 7.2 vs 2.4 mg",RR=np.nan,RD=rd,RD_lo=lo,RD_hi=hi,NNH=1/rd,NNH_lo=1/hi,NNH_hi=1/lo)])])
R.to_csv("b1_dose_contrasts.csv",index=False); pd.DataFrame(T).to_csv("b1_trial_contrasts.csv",index=False)
