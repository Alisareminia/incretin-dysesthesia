# NPD-10: discover Canada Vigilance + JADER file structure; H8 notoriety test on FAERS (Addendum A)
import requests, re, io, zipfile, glob, os, json, numpy as np, pandas as pd, statsmodels.formula.api as smf
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 (academic research)"
os.makedirs("/kaggle/working/raw",exist_ok=True)
# ---- Canada Vigilance via Open Canada CKAN API ----
try:
    p=S.get("https://open.canada.ca/data/api/action/package_show?id=9cbaef00-b52c-4a70-9fed-d9aa8263ab74",timeout=60).json()["result"]
    for r in p["resources"]: print("CV resource:",r.get("name"),"|",r.get("format"),"|",r.get("url"))
    z_url=[r["url"] for r in p["resources"] if r.get("url","").lower().endswith(".zip")]
    print("zip candidates:",z_url)
    if z_url:
        b=S.get(z_url[0],timeout=1800).content; open("/kaggle/working/raw/cv.zip","wb").write(b); z=zipfile.ZipFile(io.BytesIO(b))
        for n in z.namelist():
            print("\n== CV file",n,z.getinfo(n).file_size)
            with z.open(n) as fh:
                for i,l in enumerate(fh):
                    print("  ",l.decode("latin1").rstrip()[:300]); 
                    if i>=2: break
except Exception as e: print("CV failed",repr(e)[:300])
# ---- JADER: find download page links ----
for u in ["https://www.pmda.go.jp/safety/info-services/drugs/adr-info/suspected-adr/0005.html",
          "https://www.pmda.go.jp/safety/info-services/drugs/adr-info/suspected-adr/0003.html",
          "https://www.pmda.go.jp/safety/info-services/drugs/adr-info/suspected-adr/0006.html"]:
    try:
        h=S.get(u,timeout=60); h.encoding="utf-8"
        links=re.findall(r'href="([^"]+)"[^>]*>([^<]{0,60})',h.text)
        print("\n== PMDA",u,h.status_code); [print("  ",a,"|",t.strip()) for a,t in links if re.search(r"zip|csv|download|ダウンロード|jader|0005|agree|同意",a+t,re.I)]
        forms=re.findall(r"<form[^>]*>.*?</form>",h.text,re.S); [print("  FORM:",re.sub(r"\s+"," ",f)[:600]) for f in forms]
    except Exception as e: print("PMDA failed",u,repr(e)[:200])
# ---- H8: FAERS notoriety (drug x year interaction), primary cluster ----
H=pd.read_parquet(glob.glob("/kaggle/input/**/h2h.parquet",recursive=True)[0])
h=H[H.drug.astype(str).isin(["semaglutide","tirzepatide"])&(H.year>=2022)].dropna(subset=["age_y","female"]).copy()
h["tirz"]=(h.drug.astype(str)=="tirzepatide").astype(int); h["y"]=h.dys.astype(int); h["yc"]=h.year-2024
m=smf.logit("y ~ tirz*yc + age_y + female + hcp + us",data=h).fit(disp=0)
print("\nH8 interaction model:"); print(pd.DataFrame({"OR":np.exp(m.params),"lo":np.exp(m.conf_int()[0]),"hi":np.exp(m.conf_int()[1]),"p":m.pvalues}).round(4).to_string())
rows=[]
for y,d in h.groupby("year"):
    if d.tirz.nunique()<2: continue
    mm=smf.logit("y ~ tirz + age_y + female + hcp + us",data=d).fit(disp=0); ci=mm.conf_int().loc["tirz"]
    rows.append(dict(year=y,n=len(d),ev_sema=int(d[d.tirz==0].y.sum()),n_sema=int((d.tirz==0).sum()),ev_tirz=int(d[d.tirz==1].y.sum()),n_tirz=int((d.tirz==1).sum()),
                     OR=np.exp(mm.params["tirz"]),lo=np.exp(ci[0]),hi=np.exp(ci[1]),sema_rate=d[d.tirz==0].y.mean()))
Y=pd.DataFrame(rows); print(Y.round(4).to_string()); Y.to_csv("h8_by_year.csv",index=False)
