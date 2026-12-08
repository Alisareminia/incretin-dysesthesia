# NPD-03: build arm-level dataset from ClinicalTrials.gov posted results (PROTOCOL.md sections 4-5)
import requests, re, json, time, numpy as np, pandas as pd
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
TERMS=["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide","lixisenatide","albiglutide","efpeglenatide",
"retatrutide","orforglipron","mazdutide","survodutide","cagrilintide","ecnoglutide","danuglipron","LY3493269","LY3437943","LY3298176","LY3502970"]
def ctg(term):
    out=[];tok=None
    while True:
        p={"query.intr":term,"filter.overallStatus":"COMPLETED","aggFilters":"results:with","pageSize":100,"format":"json"}
        if tok: p["pageToken"]=tok
        for i in range(4):
            try: r=S.get("https://clinicaltrials.gov/api/v2/studies",params=p,timeout=120).json(); break
            except Exception: time.sleep(5)
        out+=r.get("studies",[]); tok=r.get("nextPageToken")
        if not tok: return out
studies={}
for t in TERMS:
    for s in ctg(t): studies[s["protocolSection"]["identificationModule"]["nctId"]]=s
print("unique trials with results:",len(studies))
CL=re.compile(r"dys(a)?esthe|hyper(a)?esthe|allodyn|skin burning|burning sensation|pain of skin|skin pain|sensitive skin|skin sensitivity|sensitivity of skin",re.I)
# terms outside the prespecified cluster that the patterns would otherwise catch (DEVIATIONS item 9):
# hemihyperaesthesia (focal neurological sign), oral dysaesthesia (oral mucosa), "foreskin pain" (genital)
EXC=re.compile(r"injection|infusion|palmar|plantar erythro|application site|teeth|dentin|gastro|oesoph|esoph|stomach|epigastr|urin|micturition|eye|mouth|throat|hemi|oral|foreskin|vagin|genital|penile|vulv|tongue|\blip",re.I)
PAR=re.compile(r"^(paraesthesia|paresthesia|hypoaesthesia|hypoesthesia)$",re.I)
NAU=re.compile(r"^nausea$",re.I); VOM=re.compile(r"^vomiting$",re.I)
MOL=[("retatrutide",r"retatrutide|LY3437943"),("tirzepatide",r"tirzepatide|LY3298176"),("orforglipron",r"orforglipron|LY3502970"),
("cagrisema",r"cagri.*sema|sema.*cagri|cagrisema"),("cagrilintide",r"cagrilintide"),("mazdutide",r"mazdutide|IBI362|LY3305677"),
("survodutide",r"survodutide|BI 456906"),("LY3493269",r"LY3493269"),("semaglutide",r"semaglutide|NN9535|NN9536|NN9924|ozempic|wegovy|rybelsus"),
("liraglutide",r"liraglutide|victoza|saxenda|NN2211|NN8022"),("dulaglutide",r"dulaglutide|LY2189265|trulicity"),("exenatide",r"exenatide|byetta|bydureon"),
("lixisenatide",r"lixisenatide"),("albiglutide",r"albiglutide"),("efpeglenatide",r"efpeglenatide"),("ecnoglutide",r"ecnoglutide"),("danuglipron",r"danuglipron"),
("placebo",r"placebo")]
def molecule(t):
    if re.search(r"placebo",t,re.I) and not re.search(r"placebo\s*(\+|/|and|plus)|(\+|plus)\s*placebo",t,re.I) and np.isnan(dose(t)): return "placebo", False
    if re.search(r"^\s*placebo",t,re.I) and not re.search(r"\+|plus",t,re.I): return "placebo", False
    hits=[m for m,p in MOL if re.search(p,t,re.I)]
    act=[h for h in hits if h!="placebo"]
    if not act: return ("placebo" if "placebo" in hits else "other"), False
    return act[0], len(act)>1 or bool(re.search(r"bimagrumab|insulin|degludec|glargine|\+",t,re.I)) and not re.search(r"placebo",t,re.I)
def dose(t):
    t=re.sub(r"\([^)]*\)","",t)                                   # drop bracketed starting doses
    t=re.sub(r"\d+(?:\.\d+)?\s*(?:/\d+(?:\.\d+)?)?\s*mg/kg[^+]*","",t,flags=re.I)  # drop mg/kg (bimagrumab)
    t=re.sub(r"\d+(?:\.\d+)?\s*mg\s*SNAC","",t,flags=re.I)
    t=re.sub(r"(?i)\bdapagliflozin\b.*|\bcanagliflozin\b.*","",t)
    m=re.findall(r"(\d+(?:\.\d+)?)\s*(mg|µg|ug|mcg|milligram)",t,re.I)
    if not m: return np.nan
    v,u=m[-1]; v=float(v); return v/1000 if u.lower() in("µg","ug","mcg") else v
COMPARATOR=r"(?i)\b(sitagliptin|metformin|empagliflozin|dapagliflozin|canagliflozin|glimepiride|pioglitazone|dulaglutide|liraglutide|insulin\w*|cilofexor|firsocostat|bimagrumab)\b[^.;,]*?\d+(?:\.\d+)?\s*(?:mg|units?|iu)"
COMPARATOR_AFTER=r"(?i)\d+(?:\.\d+)?\s*(?:mg|units?|iu)\s+(?:of\s+)?(?:sitagliptin|metformin|empagliflozin|dapagliflozin|canagliflozin|glimepiride|pioglitazone|dulaglutide|liraglutide|insulin\w*|cilofexor|firsocostat|bimagrumab)\b"
def desc_dose(d):
    """Dose from an arm description (title had none): the highest study-drug dose mentioned anywhere in it, i.e. the
    maintenance dose of an escalation scheme; comparator doses (e.g. 'sitagliptin 100 mg') are removed first.
    Before 2026-11-26 this took the last dose in the first 160 characters (DEVIATIONS item 8)."""
    t=re.sub(COMPARATOR,"",d)
    t=re.sub(COMPARATOR_AFTER,"",t)
    t=re.sub(r"\d+(?:\.\d+)?\s*mg\s*/\s*m[lL]","",t)                       # pen concentrations (mg/mL)
    t=re.sub(r"\d+(?:\.\d+)?\s*(?:/\d+(?:\.\d+)?)?\s*mg/kg[^+]*","",t,flags=re.I)
    t=re.sub(r"\d+(?:\.\d+)?\s*mg\s*SNAC","",t,flags=re.I)
    m=re.findall(r"(\d+(?:\.\d+)?)\s*(mg|µg|ug|mcg|milligram)",t,re.I)
    if not m: return np.nan
    return max(float(v)/1000 if u.lower() in("µg","ug","mcg") else float(v) for v,u in m)
rows=[];W=[]
for nct,s in studies.items():
    ps=s["protocolSection"]; ae=s.get("resultsSection",{}).get("adverseEventsModule",{})
    cond=" ".join(ps.get("conditionsModule",{}).get("conditions",[]))
    pop="T2D" if re.search(r"type 2|T2D|diabet",cond,re.I) else ("obesity" if re.search(r"obes|overweight|weight",cond,re.I) else "other")
    phase=",".join(ps.get("designModule",{}).get("phases",[]))
    thr=ae.get("frequencyThreshold"); tf=ae.get("timeFrame","")
    G={}
    for g in ae.get("eventGroups",[]):
        txt=(g.get("title","")+" | "+g.get("description",""))
        mol,combo=molecule(g.get("title","")) if molecule(g.get("title",""))[0]!="other" else molecule(txt)
        G[g["id"]]=dict(nct=nct,pop=pop,phase=phase,thr=thr,ae_timeframe=tf[:80],group=g.get("title",""),desc=g.get("description","")[:300],
             molecule=mol,combo=combo,oral=bool(re.search(r"oral|tablet|capsule|rybelsus",txt,re.I)),dose_mg=dose(g.get("title","")) if not np.isnan(dose(g.get("title",""))) else desc_dose(g.get("description","")),
             N=max(g.get("seriousNumAtRisk") or 0,g.get("otherNumAtRisk") or 0),
             dys_max=0,dys_sum=0,dys_terms="",par_max=0,nausea=np.nan,vomiting=np.nan,listed_dys=False)
    listed=False
    for typ in ["seriousEvents","otherEvents"]:
        for ev in ae.get(typ,[]):
            term=ev.get("term","").strip()
            for st in ev.get("stats",[]):
                g=G.get(st["groupId"]); 
                if g is None: continue
                a=st.get("numAffected") or 0; g["N"]=max(g["N"],st.get("numAtRisk") or 0)
                if CL.search(term) and not EXC.search(term):
                    listed=True; g["dys_max"]=max(g["dys_max"],a); g["dys_sum"]+=a; g["dys_terms"]+=term+";"
                if PAR.search(term): g["par_max"]=max(g["par_max"],a)
                if typ=="otherEvents" and NAU.search(term): g["nausea"]=np.nansum([g["nausea"],a])
                if typ=="otherEvents" and VOM.search(term): g["vomiting"]=np.nansum([g["vomiting"],a])
    for g in G.values(): g["listed_dys"]=listed; rows.append(g)
    # weight outcome: prefer PRIMARY, percent change in body weight
    oms=s.get("resultsSection",{}).get("outcomeMeasuresModule",{}).get("outcomeMeasures",[])
    cand=[o for o in oms if re.search(r"body ?weight",o.get("title",""),re.I) and re.search(r"percent|%",o.get("title","")+" "+o.get("unitOfMeasure",""),re.I)
          and not re.search(r"achiev|proportion|number of|participants|responder|≥|>=|at least|target",o.get("title",""),re.I)]
    cand=sorted(cand,key=lambda o:(o.get("type")!="PRIMARY",len(o.get("title",""))))
    if cand:
        o=cand[0]; gt={g["id"]:g.get("title","") for g in o.get("groups",[])}
        for cl in o.get("classes",[]):
            for cat in cl.get("categories",[]):
                for m in cat.get("measurements",[]):
                    try: v=float(m.get("value"))
                    except Exception: continue
                    W.append(dict(nct=nct,wt_title=o.get("title","")[:150],wt_time=o.get("timeFrame","")[:80],wt_type=o.get("type"),wgroup=gt.get(m["groupId"],""),wt_pct=v))
        
A=pd.DataFrame(rows); Wd=pd.DataFrame(W).drop_duplicates(["nct","wgroup"])
# match weight groups to AE groups by normalized title, then by molecule+dose within trial
norm=lambda x:re.sub(r"[^a-z0-9.]","",x.lower())
A["key"]=A.group.map(norm); Wd["key"]=Wd.wgroup.map(norm)
A=A.merge(Wd[["nct","key","wt_pct","wt_title","wt_time"]],on=["nct","key"],how="left")
miss=A.wt_pct.isna()
Wd["molecule"]=Wd.wgroup.map(lambda t:molecule(t)[0]); Wd["dose_mg"]=Wd.wgroup.map(dose)
for i in A[miss].index:
    c=Wd[(Wd.nct==A.at[i,"nct"])&(Wd.molecule==A.at[i,"molecule"])&((Wd.dose_mg==A.at[i,"dose_mg"])|(Wd.dose_mg.isna()&pd.isna(A.at[i,"dose_mg"])))]
    if len(c)!=1:
        c=Wd[(Wd.nct==A.at[i,"nct"])&(Wd.molecule==A.at[i,"molecule"])]
        if len(c)!=1 or (A[(A.nct==A.at[i,"nct"])&(A.molecule==A.at[i,"molecule"])].shape[0]!=1): continue
    A.loc[i,["wt_pct","wt_title","wt_time"]]=c.iloc[0][["wt_pct","wt_title","wt_time"]].values
# placebo-adjusted weight change
pl=A[A.molecule=="placebo"].groupby("nct").wt_pct.mean()
A["wt_pl_adj"]=A.wt_pct-A.nct.map(pl)
CLS={"semaglutide":"GLP1","liraglutide":"GLP1","dulaglutide":"GLP1","exenatide":"GLP1","lixisenatide":"GLP1","albiglutide":"GLP1","efpeglenatide":"GLP1",
 "ecnoglutide":"GLP1","orforglipron":"GLP1","danuglipron":"GLP1","tirzepatide":"GIP_GLP1","retatrutide":"GIP_GLP1_GCG","mazdutide":"GLP1_GCG","survodutide":"GLP1_GCG",
 "cagrilintide":"amylin","cagrisema":"GLP1_amylin","LY3493269":"unclassified","placebo":"placebo","other":"other"}
A["cls"]=A.molecule.map(CLS)
A["weeks"]=A.ae_timeframe.str.extract(r"(\d+)\s*[Ww]eek")[0].astype(float)
A=A.drop(columns="key"); A.to_csv("arms.csv",index=False); Wd.to_csv("weights_raw.csv",index=False)
print(A.shape, "trials:",A.nct.nunique(), "trials listing dys term:",A[A.listed_dys].nct.nunique())
print(A.molecule.value_counts().to_string())
print("arms with weight %:",A.wt_pct.notna().sum(),"placebo-adjusted:",A.wt_pl_adj.notna().sum())
pd.set_option("display.width",250); pd.set_option("display.max_rows",400); pd.set_option("display.max_colwidth",60)
print(A[A.listed_dys][["nct","pop","molecule","oral","dose_mg","combo","N","dys_max","dys_sum","wt_pct","wt_pl_adj","group"]].to_string())
