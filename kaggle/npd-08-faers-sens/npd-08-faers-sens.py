# NPD-08: FAERS sensitivity analyses for the semaglutide vs tirzepatide dysesthesia contrast (requested 2026-11-25; DEVIATIONS #5)
import glob, io, re, zipfile, requests, numpy as np, pandas as pd, statsmodels.formula.api as smf, warnings, gc
warnings.filterwarnings("ignore")
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 academic-research"
H=pd.read_parquet(glob.glob("/kaggle/input/**/h2h.parquet",recursive=True)[0])
ids=set(H.primaryid); print("incretin PS reports:",len(H))
def rd(z,prefix,cols):
    c=[f for f in z.namelist() if re.search(rf"(^|/){prefix}\d\dQ\d\.txt$",f,re.I)]
    if not c: c=[f for f in z.namelist() if re.search(prefix,f.split("/")[-1],re.I) and f.lower().endswith(".txt") and "stat" not in f.lower()]
    d=pd.read_csv(z.open(c[0]),sep="$",dtype=str,encoding="latin1",on_bad_lines="skip",low_memory=False); d.columns=d.columns.str.lower()
    return d[d.primaryid.isin(ids)][cols]
R=[];I=[];T=[]
for y in range(2018,2027):
    for q in range(1,5):
        r=S.get(f"https://fis.fda.gov/content/Exports/faers_ascii_{y}q{q}.zip",timeout=600)
        if r.status_code!=200 or len(r.content)<1e6: break
        z=zipfile.ZipFile(io.BytesIO(r.content))
        R.append(rd(z,"REAC",["primaryid","pt"])); I.append(rd(z,"INDI",["primaryid","indi_drug_seq","indi_pt"])); T.append(rd(z,"THER",["primaryid","dsg_drug_seq","start_dt"]))
        print(y,q,flush=True); del z,r; gc.collect()
R=pd.concat(R).drop_duplicates(); R["pt"]=R.pt.str.upper(); I=pd.concat(I).drop_duplicates(); T=pd.concat(T).drop_duplicates()
CORE={"DYSAESTHESIA","HYPERAESTHESIA","ALLODYNIA","PAIN OF SKIN","SENSITIVE SKIN"}
FULL=CORE|{"SKIN BURNING SENSATION","BURNING SENSATION"}
flag=lambda s:set(R[R.pt.isin(s)].primaryid)
inj=set(R[R.pt.str.contains("INJECTION SITE|ADMINISTRATION SITE|APPLICATION SITE",na=False)].primaryid)
H["full"]=H.primaryid.isin(flag(FULL)).astype(int)
H["noburn"]=H.primaryid.isin(flag(FULL-{"BURNING SENSATION"})).astype(int)
H["core"]=H.primaryid.isin(flag(CORE)).astype(int)
H["inj"]=H.primaryid.isin(inj).astype(int)
ind=I.merge(H[["primaryid","drug_seq"]].rename(columns={"drug_seq":"indi_drug_seq"}),on=["primaryid","indi_drug_seq"])
ind["obes"]=ind.indi_pt.str.upper().str.contains("OBES|WEIGHT|OVERWEIGHT|BODY MASS",na=False)
ind["dm"]=ind.indi_pt.str.upper().str.contains("DIABETES|GLYCAEMIC|GLYCEMIC|BLOOD GLUCOSE",na=False)
H=H.merge(ind.groupby("primaryid")[["obes","dm"]].max().reset_index(),on="primaryid",how="left")
H[["obes","dm"]]=H[["obes","dm"]].fillna(False)
H["drug"]=pd.Categorical(H.drug.astype(str),categories=["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide"])
H["q2"]=H.q.str[:4].astype(int)*10+H.q.str[-1].astype(int)
# per-PT counts per drug
pt=R[R.pt.isin(FULL)].merge(H[["primaryid","drug"]],on="primaryid")
P=pt.groupby(["pt","drug"],observed=True).size().unstack(fill_value=0); P.loc["N reports"]=H.drug.value_counts()
print(P.to_string()); P.to_csv("pt_counts.csv")
SPEC=[("Primary (all 7 terms)","full",None),("Exclude generic 'burning sensation'","noburn",None),
      ("Core 5 terms (no burning terms)","core",None),("Core, no injection-site co-report","core",lambda h:h[h.inj==0]),
      ("Core, health-professional reporters","core",lambda h:h[h.hcp==1]),("Core, obesity indication","core",lambda h:h[h.obes]),
      ("Core, diabetes indication","core",lambda h:h[h.dm]),("Core, reports from 2022Q3 on","core",lambda h:h[h.q2>=20223]),
      ("Core, US reports","core",lambda h:h[h.us==1])]
out=[]
for lab,y,f in SPEC:
    h=H.dropna(subset=["age_y","female"]).copy(); h=f(h) if f else h; h["y"]=h[y]
    h=h[h.drug.isin(["semaglutide","tirzepatide"])].copy(); h["drug"]=h.drug.cat.remove_unused_categories()
    fx="y ~ C(drug) + age_y + female + hcp + us + C(year)" if h.year.nunique()>1 else "y ~ C(drug) + age_y + female + hcp + us"
    if h.hcp.nunique()==1: fx=fx.replace(" + hcp","")
    if h.us.nunique()==1: fx=fx.replace(" + us","")
    m=smf.logit(fx,data=h).fit(disp=0); k="C(drug)[T.tirzepatide]"; ci=m.conf_int().loc[k]
    o=dict(analysis=lab,n=len(h),events_sema=int(h[h.drug=="semaglutide"].y.sum()),n_sema=int((h.drug=="semaglutide").sum()),
           events_tirz=int(h[h.drug=="tirzepatide"].y.sum()),n_tirz=int((h.drug=="tirzepatide").sum()),OR=np.exp(m.params[k]),lo=np.exp(ci[0]),hi=np.exp(ci[1]),p=m.pvalues[k])
    out.append(o); print(o,flush=True)
O=pd.DataFrame(out); O.to_csv("faers_sensitivity.csv",index=False); print(O.round(4).to_string())
# time to onset, core terms, no injection-site co-report
t=H[(H.core==1)&(H.inj==0)].merge(T.rename(columns={"dsg_drug_seq":"drug_seq"}),on=["primaryid","drug_seq"],how="left")
f=lambda s:pd.to_datetime(s.where(s.astype(str).str.len()==8),format="%Y%m%d",errors="coerce")
t["tto"]=(f(t.event_dt.astype(str))-f(t.start_dt.astype(str))).dt.days; t=t[(t.tto>=0)&(t.tto<3650)].drop_duplicates("primaryid")
print(t.groupby("drug",observed=True).tto.describe().round(1).to_string()); t[["primaryid","drug","tto"]].to_csv("tto_core.csv",index=False)
# semaglutide dose gradient, core terms
s=H[H.drug=="semaglutide"].copy(); s["dose"]=pd.to_numeric(s.dose_amt,errors="coerce"); s=s[s.dose_unit.astype(str).str.upper().eq("MG")]
s["oral"]=s.route.astype(str).str.upper().str.contains("ORAL")
s["tier"]=np.where(s.oral,pd.cut(s.dose,[0,3.5,7.5,14.5,100],labels=["oral 3","oral 7","oral 14","oral >14"]).astype(str),
                   pd.cut(s.dose,[0,0.3,0.6,1.1,1.8,2.5,100],labels=["0.25","0.5","1","1.7","2.4",">2.4"]).astype(str))
G=s.groupby("tier").agg(events=("core","sum"),n=("core","size"),events_full=("full","sum")); print(G.to_string()); G.to_csv("sema_dose_core.csv")
