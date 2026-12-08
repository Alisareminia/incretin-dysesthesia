# NPD-12: discovery only - JADER download links; Canada Vigilance live API coverage
import requests, re, json
S=requests.Session(); S.headers["User-Agent"]="Mozilla/5.0 (academic research)"
h=S.get("https://www.pmda.go.jp/safety/info-services/drugs/adr-info/suspected-adr/0004.html",timeout=60); h.encoding="utf-8"
body=h.text[h.text.find("<main"):] if "<main" in h.text else h.text
for a,t in re.findall(r'href="([^"]+)"[^>]*>(.*?)</a>',body,re.S)[:120]: print("LINK",a,"|",re.sub(r"<[^>]+>|\s+"," ",t)[:80])
print(re.sub(r"<[^>]+>"," ",re.sub(r"\s+"," ",body))[:4000])
for u in ["https://health-products.canada.ca/api/documentation/cvp-documentation-en.html"]:
    t=S.get(u,timeout=60).text; print(re.sub(r"<[^>]+>"," ",re.sub(r"\s+"," ",t))[:5000])
for u in ["https://health-products.canada.ca/api/canada-vigilance/report/?lang=en&type=json&id=1",
          "https://health-products.canada.ca/api/canada-vigilance/reportdrug/?lang=en&type=json&id=1"]:
    r=S.get(u,timeout=120); print(u,r.status_code,r.headers.get("content-length"),r.text[:800])
