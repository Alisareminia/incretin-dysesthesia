# NPD-00: literature novelty counts via Europe PMC REST API (titles of top hits saved)
import requests, json, time, pandas as pd
S=requests.Session(); S.headers["User-Agent"]="academic-novelty-check/0.1"
Q={
 "inc_sensory":'(semaglutide OR tirzepatide OR "GLP-1 receptor agonist*") AND (dysesthesia OR dysaesthesia OR allodynia OR hyperesthesia OR hyperaesthesia OR "skin pain")',
 "inc_sensory_weight":'(semaglutide OR tirzepatide) AND (dysesthesia OR dysaesthesia OR allodynia OR paresthesia) AND ("weight loss" OR "weight reduction") AND ("meta-regression" OR "dose-response")',
 "inc_peroneal":'(semaglutide OR tirzepatide OR "GLP-1") AND ("peroneal" OR "fibular") AND (neuropathy OR palsy)',
 "inc_tind":'("treatment-induced neuropathy" OR "insulin neuritis") AND (semaglutide OR tirzepatide OR "GLP-1")',
 "inc_faers_neuro":'(semaglutide OR tirzepatide) AND (FAERS OR VigiBase OR pharmacovigilance) AND (neuropathy OR dysesthesia OR paresthesia OR allodynia)',
 "nh_balance":'NHANES AND (neuropathy OR monofilament) AND (balance OR Romberg OR vestibular OR falls)',
 "ensanut_neuro":'ENSANUT AND (neuropathy OR neuropatia OR "diabetic foot" OR "pie diabetico")',
 "n2o_neuro":'"nitrous oxide" AND (myeloneuropathy OR neuropathy) AND (surveillance OR epidemiology OR trends)',
}
rows=[]; hits={}
for k,q in Q.items():
    r=S.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",params={"query":q,"format":"json","pageSize":25,"sort":"CITED desc"},timeout=60).json()
    rows.append((k,r.get("hitCount"))); hits[k]=[(x.get("pubYear"),x.get("journalTitle"),x.get("title")) for x in r.get("resultList",{}).get("result",[])]
    time.sleep(0.5)
print(pd.DataFrame(rows,columns=["idea","hits"]).to_string())
for k,v in hits.items():
    print("\n==",k)
    for y,j,t in v: print(" ",y,"|",(j or "")[:40],"|",t[:150])
json.dump({"counts":rows,"hits":hits},open("novelty.json","w"),indent=1)
