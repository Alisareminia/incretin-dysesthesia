# NPD-04: FAERS quarterly ASCII 2018Q1-latest. H4 (PROTOCOL.md): dysesthesia cluster, semaglutide vs tirzepatide.
import requests, io, zipfile, re, numpy as np, pandas as pd, statsmodels.formula.api as smf, gc, warnings
warnings.filterwarnings("ignore")
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 academic-research"
DYS={"DYSAESTHESIA","HYPERAESTHESIA","ALLODYNIA","SKIN BURNING SENSATION","PAIN OF SKIN","SENSITIVE SKIN","BURNING SENSATION"}
PAR={"PARAESTHESIA","HYPOAESTHESIA"}; NEU={"NEUROPATHY PERIPHERAL","PERIPHERAL SENSORY NEUROPATHY","POLYNEUROPATHY","NEURALGIA"}
NAU={"NAUSEA"}; VOM={"VOMITING"}; PER={"PERONEAL NERVE PALSY","PERONEAL NERVE INJURY"}
OUT={"dys":DYS,"par":PAR,"neu":NEU,"nau":NAU,"vom":VOM,"per":PER}
DR={"semaglutide":r"SEMAGLUTIDE|OZEMPIC|WEGOVY|RYBELSUS","tirzepatide":r"TIRZEPATIDE|MOUNJARO|ZEPBOUND","liraglutide":r"LIRAGLUTIDE|VICTOZA|SAXENDA",
"dulaglutide":r"DULAGLUTIDE|TRULICITY","exenatide":r"EXENATIDE|BYETTA|BYDUREON","SGLT2i":r"EMPAGLIFLOZIN|DAPAGLIFLOZIN|CANAGLIFLOZIN|JARDIANCE|FARXIGA|INVOKANA",
"DPP4i":r"SITAGLIPTIN|LINAGLIPTIN|SAXAGLIPTIN|JANUVIA|TRADJENTA","phentermine":r"PHENTERMINE|QSYMIA|ADIPEX","naltrexone_bupropion":r"CONTRAVE","orlistat":r"ORLISTAT|XENICAL|\bALLI\b"}
demo=[];drug=[];reac=[];ther=[]
def rd(z,prefix):
    c=[f for f in z.namelist() if re.search(rf"(^|/){prefix}\d\dQ\d\.txt$",f,re.I)]
    if not c: c=[f for f in z.namelist() if re.search(prefix,f.split("/")[-1],re.I) and f.lower().endswith(".txt") and "stat" not in f.lower()]
    if not c: print("FILES:",z.namelist()[:30]); raise SystemExit("no "+prefix)
    n=c[0]
    return pd.read_csv(z.open(n),sep="$",dtype=str,encoding="latin1",on_bad_lines="skip",low_memory=False)
qs=[(y,q) for y in range(2018,2027) for q in range(1,5)]
for y,q in qs:
    url=f"https://fis.fda.gov/content/Exports/faers_ascii_{y}q{q}.zip"
    r=S.get(url,timeout=600)
    if r.status_code!=200: r=S.get(url.replace(f"{y}q{q}",f"{y}Q{q}"),timeout=600)
    if r.status_code!=200 or len(r.content)<1e6: print("stop at",y,q,r.status_code); break
    z=zipfile.ZipFile(io.BytesIO(r.content))
    D=rd(z,"DEMO"); D.columns=D.columns.str.lower()
    D=D[["primaryid","caseid","caseversion","fda_dt","event_dt","age","age_cod","sex","occp_cod","reporter_country"]]; D["q"]=f"{y}Q{q}"; demo.append(D)
    G=rd(z,"DRUG"); G.columns=G.columns.str.lower()
    G["nm"]=(G.drugname.fillna("")+" "+G.prod_ai.fillna("")).str.upper()
    keep=pd.Series(False,index=G.index)
    for k,p in DR.items():
        m=G.nm.str.contains(p,regex=True); G.loc[m,"drug"]=k; keep|=m
    G=G[keep][["primaryid","drug_seq","drug","role_cod","dose_amt","dose_unit","route","dose_form"]]; drug.append(G)
    R=rd(z,"REAC"); R.columns=R.columns.str.lower(); R["pt"]=R.pt.str.upper()
    for k,s in OUT.items(): R[k]=R.pt.isin(s)
    reac.append(R.groupby("primaryid")[list(OUT)].max().reset_index())
    T=rd(z,"THER"); T.columns=T.columns.str.lower()
    T=T[T.primaryid.isin(G.primaryid)][["primaryid","dsg_drug_seq","start_dt"]]; ther.append(T)
    print(y,q,len(D),len(G),flush=True); del z,D,G,R,T,r; gc.collect()
D=pd.concat(demo); D["cv"]=pd.to_numeric(D.caseversion,errors="coerce")
D=D.sort_values(["caseid","cv","fda_dt"]).drop_duplicates("caseid",keep="last")   # latest version per case
R=pd.concat(reac).drop_duplicates("primaryid"); G=pd.concat(drug); T=pd.concat(ther)
D=D.merge(R,on="primaryid",how="left"); D[list(OUT)]=D[list(OUT)].fillna(False).astype(bool)
G=G[G.primaryid.isin(D.primaryid)]
print("deduplicated reports:",len(D))
res=[]
for role in ["PS","any"]:
    g=G if role=="any" else G[G.role_cod=="PS"]
    for k in DR:
        ids=set(g[g.drug==k].primaryid); x=D.primaryid.isin(ids)
        for o in OUT:
            a=(x&D[o]).sum(); b=(x&~D[o]).sum(); c=(~x&D[o]).sum(); d=(~x&~D[o]).sum()
            lr=np.log((a*d)/(b*c)) if a>0 else np.nan; se=np.sqrt(1/a+1/b+1/c+1/d) if a>0 else np.nan
            res.append(dict(role=role,drug=k,outcome=o,n_drug=x.sum(),a=a,ROR=np.exp(lr),lo=np.exp(lr-1.96*se),hi=np.exp(lr+1.96*se)))
RR=pd.DataFrame(res); RR.to_csv("faers_ror.csv",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_rows",300)
print(RR[RR.role=="PS"].pivot(index="drug",columns="outcome",values="ROR").round(2).to_string())
print(RR[RR.role=="PS"].pivot(index="drug",columns="outcome",values="a").to_string())
# head-to-head among PS reports of incretins (single incretin per report)
ps=G[(G.role_cod=="PS")&G.drug.isin(["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide"])]
one=ps.groupby("primaryid").drug.nunique(); ps=ps[ps.primaryid.isin(one[one==1].index)].drop_duplicates("primaryid")
H=D.merge(ps[["primaryid","drug","drug_seq","dose_amt","dose_unit","route"]],on="primaryid")
H["age_y"]=pd.to_numeric(H.age,errors="coerce").where(H.age_cod=="YR"); H["year"]=H.q.str[:4].astype(int)
H["female"]=(H.sex=="F").astype(float).where(H.sex.isin(["F","M"])); H["hcp"]=H.occp_cod.isin(["MD","HP","PH","RN"]).astype(int)
H["us"]=(H.reporter_country=="US").astype(int)
H["drug"]=pd.Categorical(H.drug,categories=["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide"])
H.to_parquet("h2h.parquet")
for o in ["dys","par","neu","nau","vom"]:
    h=H.dropna(subset=["age_y","female"]).copy(); h["y"]=h[o].astype(int)
    m=smf.logit("y ~ C(drug) + age_y + female + C(year) + hcp + us",data=h).fit(disp=0)
    p=m.params.filter(like="drug"); ci=m.conf_int().filter(like="drug",axis=0)
    print(f"\n[{o}] adjusted OR vs semaglutide (n={len(h)}, events={h.y.sum()})")
    print(pd.DataFrame({"OR":np.exp(p),"lo":np.exp(ci[0]),"hi":np.exp(ci[1]),"p":m.pvalues.filter(like="drug")}).round(3).to_string())
# time to onset for dysesthesia reports (PS drug start -> event)
t=H[H.dys].merge(T.rename(columns={"dsg_drug_seq":"drug_seq"}),on=["primaryid","drug_seq"],how="left")
f=lambda s:pd.to_datetime(s.where(s.str.len()==8),format="%Y%m%d",errors="coerce")
t["tto"]=(f(t.event_dt.astype(str))-f(t.start_dt.astype(str))).dt.days
t=t[(t.tto>=0)&(t.tto<3650)]
print("\nTime to onset (days), dysesthesia cluster:"); print(t.groupby("drug",observed=True).tto.describe().round(1).to_string())
t[["primaryid","drug","tto"]].to_csv("tto_dys.csv",index=False)
# semaglutide dose (exploratory): subcutaneous weekly mg
s=H[(H.drug=="semaglutide")].copy(); s["dose"]=pd.to_numeric(s.dose_amt,errors="coerce"); s=s[s.dose_unit.str.upper().eq("MG")]
s["tier"]=pd.cut(s.dose,[0,0.3,0.6,1.1,1.8,2.5,8,100],labels=["0.25","0.5","1","1.7","2.4","7.2/oral<=7","oral>7"])
print("\nSemaglutide dysesthesia by reported dose:"); print(s.groupby("tier",observed=True).dys.agg(["sum","count","mean"]).to_string())
