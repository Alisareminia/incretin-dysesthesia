# NPD-11: H6 (JADER) and H7 (Canada Vigilance) replication, Addendum A of PROTOCOL.md
import requests, re, io, zipfile, os, numpy as np, pandas as pd, statsmodels.formula.api as smf, warnings
warnings.filterwarnings("ignore")
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 (academic research)"
DR={"semaglutide":r"SEMAGLUTIDE|OZEMPIC|WEGOVY|RYBELSUS|セマグルチド|オゼンピック|ウゴービ|リベルサス","tirzepatide":r"TIRZEPATIDE|MOUNJARO|ZEPBOUND|チルゼパチド|マンジャロ|ゼップバウンド",
    "liraglutide":r"LIRAGLUTIDE|VICTOZA|SAXENDA|リラグルチド|ビクトーザ","dulaglutide":r"DULAGLUTIDE|TRULICITY|デュラグルチド|トルリシティ"}
DYS_EN={"Dysaesthesia","Hyperaesthesia","Allodynia","Pain of skin","Sensitive skin","Skin burning sensation","Burning sensation"}
DYS_JA={"異常感覚","感覚過敏","アロディニア","皮膚疼痛","敏感肌","皮膚灼熱感","灼熱感"}
NAU={"Nausea","悪心"}; VOM={"Vomiting","嘔吐"}
def which(s):
    for k,p in DR.items():
        if re.search(p,str(s),re.I): return k
    return None
def h2h(d,label,cov):
    out=[]
    d=d[d.drug.isin(["semaglutide","tirzepatide"])].copy(); d["tirz"]=(d.drug=="tirzepatide").astype(int)
    for o in ["dys","nau","vom"]:
        d["y"]=d[o].astype(int)
        try:
            m=smf.logit("y ~ tirz"+cov,data=d).fit(disp=0); ci=m.conf_int().loc["tirz"]
            r=dict(db=label,outcome=o,n=len(d),ev_sema=int(d[d.tirz==0].y.sum()),n_sema=int((d.tirz==0).sum()),ev_tirz=int(d[d.tirz==1].y.sum()),n_tirz=int((d.tirz==1).sum()),
                   OR=np.exp(m.params["tirz"]),lo=np.exp(ci[0]),hi=np.exp(ci[1]),p=m.pvalues["tirz"],logOR=m.params["tirz"],se=m.bse["tirz"])
        except Exception as e: r=dict(db=label,outcome=o,error=repr(e)[:100])
        print(r,flush=True); out.append(r)
    return out
RES=[]
# ================= H7: Canada Vigilance =================
RUN_CV=True
try:
    if not RUN_CV: raise RuntimeError('skipped in v2')
    z=zipfile.ZipFile(io.BytesIO(S.get("https://open.canada.ca/data/dataset/9cbaef00-b52c-4a70-9fed-d9aa8263ab74/resource/2e736909-ef1f-4d60-bfb6-f15b3be3b1fa/download/extract_extrait.zip",timeout=1800).content))
    nm=lambda k:[n for n in z.namelist() if n.endswith(k)][0]
    rd=lambda k,cols,names:pd.read_csv(z.open(nm(k)),sep="$",header=None,usecols=cols,names=None,dtype=str,quotechar='"',encoding="latin1",on_bad_lines="skip").set_axis(names,axis=1)
    D=[]
    for ch in pd.read_csv(z.open(nm("report_drug.txt")),sep="$",header=None,usecols=[1,3,4],dtype=str,quotechar='"',encoding="latin1",on_bad_lines="skip",chunksize=2_000_000):
        ch.columns=["rid","name","inv"]; ch["drug"]=ch.name.map(which); D.append(ch[ch.drug.notna()])
    D=pd.concat(D); print("CV incretin drug rows:",len(D),D.inv.value_counts().to_dict())
    D=D[D.inv.str.contains("Suspect",case=False,na=False)]
    one=D.groupby("rid").drug.nunique(); D=D[D.rid.isin(one[one==1].index)].drop_duplicates("rid")[["rid","drug"]]
    rep=pd.read_csv(z.open(nm("reports.txt")),sep="$",header=None,usecols=[0,1,2,3,10,13],dtype=str,quotechar='"',encoding="latin1",on_bad_lines="skip")
    rep.columns=["rid","rno","ver","date","sex","age_y"]; rep=rep[rep.rid.isin(D.rid)]
    rep["ver"]=pd.to_numeric(rep.ver,errors="coerce"); rep=rep.sort_values("ver").drop_duplicates("rno",keep="last")
    rx=[]
    for ch in pd.read_csv(z.open(nm("reactions.txt")),sep="$",header=None,usecols=[1,5],dtype=str,quotechar='"',encoding="latin1",on_bad_lines="skip",chunksize=3_000_000):
        ch.columns=["rid","pt"]; rx.append(ch[ch.rid.isin(rep.rid)])
    rx=pd.concat(rx)
    F=rep.merge(D,on="rid")
    for o,s in [("dys",DYS_EN),("nau",{"Nausea"}),("vom",{"Vomiting"})]: F[o]=F.rid.isin(rx[rx.pt.isin(s)].rid)
    F["year"]=pd.to_datetime(F.date,format="%d-%b-%y",errors="coerce").dt.year; F["age"]=pd.to_numeric(F.age_y,errors="coerce"); F["female"]=(F.sex=="Female").astype(int)
    print(F.groupby("drug")[["dys","nau","vom"]].agg(["sum","mean"]).round(4).to_string()); print("years:",F.groupby(["drug","year"]).size().unstack(0).to_string())
    print("CV sensory PTs by drug:"); print(rx[rx.pt.isin(DYS_EN)].merge(F[["rid","drug"]],on="rid").groupby(["pt","drug"]).size().unstack(fill_value=0).to_string())
    Fa=F.dropna(subset=["age","year"])
    RES+=h2h(Fa,"Canada Vigilance (to 2024-11)"," + age + female + C(year)")
    F.to_csv("cv_reports.csv",index=False)
except Exception as e: print("CV FAILED",repr(e)[:500])
# ================= H6: JADER =================
try:
    import glob as _g
    fj=lambda k:sorted(_g.glob(f"/kaggle/input/**/{k}*.csv*",recursive=True))[0]
    rj=lambda k:pd.read_csv(fj(k),encoding="cp932",dtype=str,on_bad_lines="skip")
    demo,drug,reac=rj("demo"),rj("drug"),rj("reac")
    for t,df in [("demo",demo),("drug",drug),("reac",reac)]: print(t,df.shape,list(df.columns))
    ID,VER="識別番号","報告回数"
    def latest(df):
        df=df.copy(); df["_v"]=pd.to_numeric(df[VER],errors="coerce"); mx=df.groupby(ID)._v.transform("max"); return df[df._v==mx]
    demo,drug,reac=latest(demo).drop_duplicates(ID),latest(drug),latest(reac)
    drug["drug"]=(drug["医薬品（一般名）"].fillna("")+" "+drug["医薬品（販売名）"].fillna("")).map(which)
    print("involvement:",drug["医薬品の関与"].value_counts().head().to_dict())
    dj=drug[drug.drug.notna()&drug["医薬品の関与"].eq("被疑薬")]
    one=dj.groupby(ID).drug.nunique(); dj=dj[dj[ID].isin(one[one==1].index)].drop_duplicates(ID)[[ID,"drug"]]
    print("single-incretin suspect reports:",dj.drug.value_counts().to_dict())
    rr=reac[reac[ID].isin(dj[ID])]
    print("top 25 PTs per drug:"); print(rr.merge(dj,on=ID).groupby(["drug","有害事象"]).size().groupby(level=0,group_keys=False).nlargest(25).to_string())
    print("sensory terms present:"); print(rr[rr["有害事象"].isin(DYS_JA)].merge(dj,on=ID).groupby(["有害事象","drug"]).size().unstack(fill_value=0).to_string())
    J=dj.merge(demo,on=ID,how="left")
    for o,s_ in [("dys",DYS_JA),("nau",{"悪心"}),("vom",{"嘔吐"})]: J[o]=J[ID].isin(rr[rr["有害事象"].isin(s_)][ID])
    J["female"]=(J["性別"]=="女性").astype(int); J["ageband"]=J["年齢"].fillna("unk"); J["year"]=J["報告年度・四半期"].astype(str).str[:4]
    print(J.groupby("drug")[["dys","nau","vom"]].agg(["sum","mean"]).round(4).to_string())
    print(J.groupby(["drug","year"]).size().unstack(0).to_string())
    RES+=h2h(J,"JADER (Japan, 2026-11 release)"," + female + C(ageband) + C(year)"); J.to_csv("jader_reports.csv",index=False)
except Exception as e: print("JADER FAILED",repr(e)[:500])
pd.DataFrame(RES).to_csv("replication.csv",index=False); print(pd.DataFrame(RES).round(4).to_string())
