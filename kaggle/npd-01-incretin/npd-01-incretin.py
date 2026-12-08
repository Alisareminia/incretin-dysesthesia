# NPD-01 smoke test: incretin-associated neuropathic/sensory events.
# Part A: FAERS via openFDA (disproportionality, ROR) incretins vs diabetes and anti-obesity comparators.
# Part B: ClinicalTrials.gov API v2 posted adverse-event tables: sensory events, active vs placebo, + arm weight change.
import requests, time, json, re, numpy as np, pandas as pd, urllib.parse as up
S=requests.Session(); S.headers["User-Agent"]="academic-pv-smoke/0.1"
B="https://api.fda.gov/drug/event.json"; DATE="receivedate:[20180101+TO+20261231]"
def cnt(q):
    for i in range(4):
        r=S.get(B+"?search="+q+"&limit=1",timeout=60)
        if r.status_code==404: return 0
        if r.ok: return r.json()["meta"]["results"]["total"]
        time.sleep(3+i*3)
    return np.nan
def prod(names): return "("+"+".join(f'patient.drug.medicinalproduct:"{up.quote(n)}"' for n in names)+")"
DR={"semaglutide":["OZEMPIC","WEGOVY","RYBELSUS","SEMAGLUTIDE"],"tirzepatide":["MOUNJARO","ZEPBOUND","TIRZEPATIDE"],
"liraglutide":["VICTOZA","SAXENDA","LIRAGLUTIDE"],"dulaglutide":["TRULICITY","DULAGLUTIDE"],
"SGLT2i":["JARDIANCE","FARXIGA","INVOKANA","EMPAGLIFLOZIN","DAPAGLIFLOZIN"],"DPP4i":["JANUVIA","SITAGLIPTIN","TRADJENTA","LINAGLIPTIN"],
"metformin":["METFORMIN","GLUCOPHAGE"],"insulin_glargine":["LANTUS","TOUJEO","BASAGLAR","INSULIN GLARGINE"],
"orlistat":["XENICAL","ALLI","ORLISTAT"],"phentermine":["QSYMIA","ADIPEX-P","PHENTERMINE"],"naltrexone_bupropion":["CONTRAVE"]}
PT={"sensory_dysesthesia":["DYSAESTHESIA","HYPERAESTHESIA","ALLODYNIA","SKIN BURNING SENSATION","PAIN OF SKIN","SENSITIVE SKIN"],
"neuropathy":["NEUROPATHY PERIPHERAL","PERIPHERAL SENSORY NEUROPATHY","POLYNEUROPATHY","NEURALGIA"],
"paraesthesia":["PARAESTHESIA","HYPOAESTHESIA"],
"compressive":["PERONEAL NERVE PALSY","PERONEAL NERVE INJURY","CARPAL TUNNEL SYNDROME"],
"nutritional":["VITAMIN B1 DEFICIENCY","WERNICKE'S ENCEPHALOPATHY","VITAMIN B12 DEFICIENCY"],
"guillain_barre":["GUILLAIN-BARRE SYNDROME"]}
def rx(names): return "("+"+".join(f'patient.reaction.reactionmeddrapt.exact:"{up.quote(n)}"' for n in names)+")"
N=cnt(DATE); print("FAERS reports 2018+:",N)
R={k:cnt(rx(v)+"+AND+"+DATE) for k,v in PT.items()}; print(R)
rows=[]
for d,names in DR.items():
    n=cnt(prod(names)+"+AND+"+DATE)
    for k,v in PT.items():
        a=cnt(prod(names)+"+AND+"+rx(v)+"+AND+"+DATE); b=n-a; c=R[k]-a; dd=N-n-c
        if a>0:
            lr=np.log((a/b)/(c/dd)); se=np.sqrt(1/a+1/b+1/c+1/dd); ror,lo,hi=np.exp([lr,lr-1.96*se,lr+1.96*se])
        else: ror=lo=hi=np.nan
        rows.append(dict(drug=d,n=n,event=k,a=a,ROR=ror,lo=lo,hi=hi))
    print(d,n,flush=True)
F=pd.DataFrame(rows); F.to_csv("faers_ror.csv",index=False)
print(F.pivot(index="drug",columns="event",values="ROR").round(2).to_string())
print(F.pivot(index="drug",columns="event",values="a").to_string())
# within-incretin contrast vs anti-obesity comparators (same indication) for sensory_dysesthesia
# ---------- Part B: ClinicalTrials.gov results ----------
SENS=re.compile(r"dys(a)?esthe|hyper(a)?esthe|allodyn|burning|skin pain|pain of skin|sensitive skin|paraesthe|paresthe|hypo(a)?esthe|neuropath|neuralg|peroneal|fibular|carpal",re.I)
def ctg(term):
    out=[];tok=None
    while True:
        p={"query.intr":term,"filter.overallStatus":"COMPLETED","aggFilters":"results:with","pageSize":100,"format":"json"}
        if tok: p["pageToken"]=tok
        r=S.get("https://clinicaltrials.gov/api/v2/studies",params=p,timeout=120).json()
        out+=r.get("studies",[]); tok=r.get("nextPageToken")
        if not tok: break
    return out
recs=[]; wt=[]
for drug in ["semaglutide","tirzepatide","liraglutide","dulaglutide","retatrutide","orforglipron","cagrilintide","survodutide","mazdutide"]:
    st=ctg(drug); print(drug,"trials with results:",len(st),flush=True)
    for s in st:
        nct=s["protocolSection"]["identificationModule"]["nctId"]
        ae=s.get("resultsSection",{}).get("adverseEventsModule",{})
        groups={g["id"]:g.get("title","") for g in ae.get("eventGroups",[])}
        thr=ae.get("frequencyThreshold")
        atrisk={}
        for typ in ["seriousEvents","otherEvents"]:
            for ev in ae.get(typ,[]):
                for stt in ev.get("stats",[]):
                    atrisk[stt["groupId"]]=max(atrisk.get(stt["groupId"],0),stt.get("numAtRisk",0) or 0)
        for typ in ["seriousEvents","otherEvents"]:
            for ev in ae.get(typ,[]):
                if SENS.search(ev.get("term","")):
                    for stt in ev.get("stats",[]):
                        recs.append(dict(drug=drug,nct=nct,thr=thr,type=typ,term=ev["term"],group=groups.get(stt["groupId"],""),
                                         affected=stt.get("numAffected",0),atrisk=stt.get("numAtRisk",0)))
        # weight outcome
        for om in s.get("resultsSection",{}).get("outcomeMeasuresModule",{}).get("outcomeMeasures",[]):
            t=om.get("title","")
            if re.search(r"body weight",t,re.I) and re.search(r"percent|%",t+om.get("unitOfMeasure",""),re.I):
                gt={g["id"]:g.get("title","") for g in om.get("groups",[])}
                for cl in om.get("classes",[]):
                    for cat in cl.get("categories",[]):
                        for m in cat.get("measurements",[]):
                            wt.append(dict(drug=drug,nct=nct,outcome=t[:120],group=gt.get(m["groupId"],""),value=m.get("value")))
                break
A=pd.DataFrame(recs); W=pd.DataFrame(wt)
A.to_csv("ctgov_sensory_ae.csv",index=False); W.to_csv("ctgov_weight.csv",index=False)
print("\nsensory AE rows:",len(A), "trials:",A.nct.nunique() if len(A) else 0)
if len(A):
    A["placebo"]=A.group.str.contains("placebo",case=False)
    g=A.groupby(["drug","term","placebo"])[["affected","atrisk"]].sum()
    print(g.to_string())
    # per-trial dysesthesia-type terms active vs placebo
    D=A[A.term.str.contains("dys|hyper|allod|burn|skin",case=False)]
    print(D.groupby(["nct","drug","group","term"])[["affected","atrisk"]].sum().to_string())
print("\nweight rows:",len(W),"trials:",W.nct.nunique() if len(W) else 0)
