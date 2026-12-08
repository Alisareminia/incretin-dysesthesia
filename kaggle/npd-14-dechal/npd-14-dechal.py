# NPD-14: Addendum B2 - FAERS dechallenge / rechallenge for dysesthesia vs nausea reports (single-incretin PS)
import glob, io, re, zipfile, requests, numpy as np, pandas as pd, gc
from statsmodels.stats.proportion import proportion_confint
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 academic-research"
H=pd.read_parquet(glob.glob("/kaggle/input/**/h2h.parquet",recursive=True)[0])
H=H[H.drug.astype(str).isin(["semaglutide","tirzepatide","liraglutide","dulaglutide"])]
key=set(zip(H.primaryid,H.drug_seq)); ids=set(H.primaryid)
G=[]
for y in range(2018,2027):
    for q in range(1,5):
        r=S.get(f"https://fis.fda.gov/content/Exports/faers_ascii_{y}q{q}.zip",timeout=600)
        if r.status_code!=200 or len(r.content)<1e6: break
        z=zipfile.ZipFile(io.BytesIO(r.content))
        n=[f for f in z.namelist() if re.search(r"(^|/)DRUG\d\dQ\d\.txt$",f,re.I)][0]
        d=pd.read_csv(z.open(n),sep="$",dtype=str,encoding="latin1",on_bad_lines="skip",low_memory=False); d.columns=d.columns.str.lower()
        d=d[d.primaryid.isin(ids)][["primaryid","drug_seq","dechal","rechal"]]
        G.append(d[[k in key for k in zip(d.primaryid,d.drug_seq)]]); print(y,q,flush=True); del z,r,d; gc.collect()
G=pd.concat(G).drop_duplicates(["primaryid","drug_seq"])
X=H.merge(G,on=["primaryid","drug_seq"],how="left")
X["drug"]=X.drug.astype(str)
out=[]
for ev in ["dys","nau"]:
    for dname,d in X[X[ev]].groupby("drug"):
        for fld in ["dechal","rechal"]:
            v=d[fld].fillna("U"); known=v.isin(["Y","N"]); k=(v=="Y").sum(); n=known.sum()
            lo,hi=proportion_confint(k,n,method="wilson") if n else (np.nan,np.nan)
            out.append(dict(event=ev,drug=dname,field=fld,reports=len(d),informative=int(n),positive=int(k),pct_pos=100*k/n if n else np.nan,lo=100*lo,hi=100*hi,
                            Y=int((v=="Y").sum()),N=int((v=="N").sum()),D=int((v=="D").sum()),U=int((v=="U").sum())))
O=pd.DataFrame(out); print(O.round(1).to_string()); O.to_csv("b2_dechal.csv",index=False)
