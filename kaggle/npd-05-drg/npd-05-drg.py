# NPD-05 (discovery step): H5 data check. GEO GSE168243 human DRG snRNA-seq supplementary files + GTEx v8 median TPM.
import requests, re, io, gzip, os, tarfile, pandas as pd
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
for gse in ["GSE168243","GSE201586","GSE310000"]:
    base=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/"
    h=S.get(base,timeout=60).text
    files=re.findall(r'href="([^"?/][^"]*)"',h); print(gse,files)
    meta=S.get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief",timeout=60).text
    print("\n".join([l for l in meta.splitlines() if re.match(r"!Series_(title|summary|overall_design|sample_id|supplementary)",l)][:25]))
g=pd.read_csv("https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",sep="\t",skiprows=2)
x=g[g.Description.isin(["GLP1R","GIPR","GCGR","SCN10A","SCN9A","CALCA","TRPV1","PIEZO2"])].set_index("Description")
cols=[c for c in x.columns if re.search(r"Nerve|Brain - Hypothalamus|Pancreas|Stomach|Heart - Atrial|Lung|Skin - Sun",c)]
print(x[cols].T.round(2).to_string())
