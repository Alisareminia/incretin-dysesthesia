# NPD-02 smoke test: neuropathy phenotypes (insensate / painful / hidden) x Romberg foam balance x falls x mortality, NHANES 2001-2004
import requests, io, re, numpy as np, pandas as pd, statsmodels.formula.api as smf, warnings
warnings.filterwarnings("ignore")
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
BASE="https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{y}/DataFiles/{n}.{e}"
def xpt(y,n):
    r=S.get(BASE.format(y=y,n=n,e="xpt"),timeout=240); df=pd.read_sas(io.BytesIO(r.content),format="xport")
    df["SEQN"]=df.SEQN.round().astype(int); return df.drop_duplicates("SEQN")
def doc(y,n):
    h=S.get(BASE.format(y=y,n=n,e="htm"),timeout=120).text
    v=re.findall(r"Variable Name:\s*</dt>\s*<dd[^>]*>\s*([A-Z0-9_]+)",h); l=re.findall(r"SAS Label:\s*</dt>\s*<dd[^>]*>\s*([^<]+)",h)
    return list(zip(v,l))
for y,n in [(2001,"BAX_B"),(2001,"BAQ_B"),(2003,"BAX_C"),(2003,"BAQ_C")]:
    try:
        print("==",n); [print("  ",a,"|",b.strip()) for a,b in doc(y,n)]
    except Exception as e: print(n,"ERR",e)
F={"DEMO":{2001:"DEMO_B",2003:"DEMO_C"},"LEXPN":{2001:"LEXPN_B",2003:"LEXPN_C"},"DIQ":{2001:"DIQ_B",2003:"DIQ_C"},
   "BAX":{2001:"BAX_B",2003:"BAX_C"},"BAQ":{2001:"BAQ_B",2003:"BAQ_C"},"BMX":{2001:"BMX_B",2003:"BMX_C"},"GHB":{2001:"L10_B",2003:"L10_C"}}
T={}
for k,v in F.items():
    try: T[k]=pd.concat([xpt(y,n) for y,n in v.items()],ignore_index=True); print(k,T[k].shape)
    except Exception as e: print(k,"ERR",e)
d=T["DEMO"][["SEQN","RIAGENDR","RIDAGEYR","RIDRETH1","INDFMPIR","WTMEC4YR","SDMVPSU","SDMVSTRA"]]
for k in T:
    if k!="DEMO": d=d.merge(T[k],on="SEQN",how="left",suffixes=("",f"__{k}"))
M="https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{a}_{b}_MORT_2019_PUBLIC.dat"
mort=pd.concat([pd.read_fwf(io.StringIO(S.get(M.format(a=y,b=y+1),timeout=120).text),colspecs=[(0,6),(14,15),(15,16),(16,19),(45,48)],
     names=["SEQN","ELIGSTAT","MORTSTAT","UCOD","PERMTH_EXAM"],na_values=["."],dtype={"UCOD":str}) for y in (2001,2003)])
d=d.merge(mort,on="SEQN",how="left")
L_,R_=d.LEALPN.where(d.LEALPN>=0),d.LEARPN.where(d.LEARPN>=0)
d["pn"]=np.where((L_>=1)|(R_>=1),1,np.where((L_==0)&(R_==0),0,np.nan))
d["foot_sx"]=np.where(d.DIQ120==1,d.DIQ130.isin([2,3]).astype(float),np.where(d.DIQ120==2,0.0,np.nan))
d=d[(d.RIDAGEYR>=40)&d.pn.notna()&d.foot_sx.notna()].copy()
d["grp"]=np.select([(d.pn==1)&(d.foot_sx==1),(d.pn==1)&(d.foot_sx==0),(d.pn==0)&(d.foot_sx==1)],["painful_PN","insensate_PN","symptoms_only"],"reference")
print(d.grp.value_counts())
print("columns BAX/BAQ present:",[c for c in d.columns if c.startswith(("BAX","BAA","BAQ","BAD","BAR"))])
for c in [c for c in d.columns if c.startswith(("BAX","BAA","BAQ","BAD","BAR"))]:
    print(c, d[c].value_counts(dropna=False).head(8).to_dict())
d.to_parquet("nhanes_balance_merged.parquet")
