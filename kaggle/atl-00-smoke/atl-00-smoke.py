# ATL-00: structure smoke test for PROTOCOL_ATLAS.md. Loads each new dataset and reports size, annotations, depth and
# gene-name format. It prints NO receptor values (only whether the receptor and null genes are present by name).
import os, io, re, gzip, shutil, tarfile, subprocess, requests, numpy as np, pandas as pd
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series"
REC=["GLP1R","GIPR","GCGR","CALCR","RAMP1","RAMP2","RAMP3"]
def url(gse,f): return f"{GEO}/{gse[:-3]}nnn/{gse}/suppl/{f}"
def fetch(u,dest):
    with S.get(u,stream=True,timeout=3600) as r:
        r.raise_for_status(); shutil.copyfileobj(r.raw,open(dest,"wb"),length=1<<22)
    return dest
def names_check(genes,label):
    g=set(map(str,genes)); up={x.upper() for x in g}
    ens=np.mean([str(x).startswith("ENS") for x in list(g)[:2000]])
    print(f"  [{label}] genes={len(g)} ensembl_fraction={ens:.2f} receptors_present={[r for r in REC if r in up]}")
def filelist(gse):
    t=S.get(url(gse,"filelist.txt"),timeout=120).text
    return t if t.startswith("#") else ""
W="/kaggle/working"
# --- GSE197289 human + mouse trigeminal ganglion (RDS sparse matrices + barcode metadata)
for sp_ in ["human","mouse"]:
    try:
        m=pd.read_csv(io.BytesIO(S.get(url("GSE197289",f"GSE197289_snRNA-seq_{sp_}_barcode_meta.csv.gz"),timeout=600).content),compression="gzip")
        print(f"GSE197289 {sp_} meta",m.shape,list(m.columns))
        for c in m.columns:
            if m[c].dtype==object and 1<m[c].nunique()<60: print("   ",c,m[c].value_counts().head(30).to_dict())
        f=fetch(url("GSE197289",f"GSE197289_snRNA-seq_{sp_}_raw_counts.RDS.gz"),f"{W}/tg_{sp_}.RDS.gz")
        R=f'''x<-readRDS(gzfile("{f}")); cat("class:",class(x),"\\n"); if(inherits(x,"dgCMatrix")||inherits(x,"matrix")){{cat("dim",dim(x),"\\n"); cat("rownames head",head(rownames(x)),"\\n"); cat("colnames head",head(colnames(x)),"\\n"); cs<-Matrix::colSums(x); cat("median colsum",median(cs),"\\n")}} else print(str(x,max.level=1))'''
        r=subprocess.run(["Rscript","-e","suppressMessages(library(Matrix));"+R],capture_output=True,text=True); print(r.stdout[-1500:],r.stderr[-800:])
        os.remove(f)
    except Exception as e: print("GSE197289",sp_,"FAILED",repr(e)[:400])
# --- GSE124312 mouse vagal ganglion (expression table + annotation)
try:
    a=pd.read_csv(io.BytesIO(S.get(url("GSE124312","GSE124312_Vagus_AnnotationTable.txt.gz"),timeout=600).content),sep="\t",compression="gzip")
    print("GSE124312 annotation",a.shape,list(a.columns)); 
    for c in a.columns:
        if a[c].dtype==object and 1<a[c].nunique()<60: print("   ",c,a[c].value_counts().head(30).to_dict())
    f=fetch(url("GSE124312","GSE124312_Vagus_ExpressionTable.txt.gz"),f"{W}/vag.txt.gz")
    X=pd.read_csv(f,sep="\t",index_col=0,compression="gzip"); print("GSE124312 expression",X.shape,"index head",list(X.index[:3]),"cols head",list(X.columns[:3]))
    genes=X.index if X.shape[0]>X.shape[1] else X.columns; names_check(genes,"GSE124312")
    v=X.values; print("  integer:",np.allclose(v[:200,:200],np.round(v[:200,:200])),"median depth",np.median(X.sum(0 if X.shape[0]>X.shape[1] else 1)))
    os.remove(f); del X
except Exception as e: print("GSE124312 FAILED",repr(e)[:400])
# --- GSE190442 human spinal cord (aggregated counts + metadata)
try:
    m=pd.read_csv(io.BytesIO(S.get(url("GSE190442","GSE190442_aggregated_metadata_postqc.csv.gz"),timeout=600).content),compression="gzip")
    print("GSE190442 meta",m.shape,list(m.columns))
    for c in m.columns:
        if m[c].dtype==object and 1<m[c].nunique()<80: print("   ",c,m[c].value_counts().head(40).to_dict())
    f=fetch(url("GSE190442","GSE190442_aggregated_counts_postqc.csv.gz"),f"{W}/sc.csv.gz")
    with gzip.open(f,"rt") as fh:
        head=fh.readline().rstrip("\n").split(","); print("  counts header n=",len(head),"first",head[:4])
        rows=[next(fh).split(",",1)[0] for _ in range(5)]; print("  first row ids",rows)
    os.remove(f)
except Exception as e: print("GSE190442 FAILED",repr(e)[:400])
# --- GSE130973 human skin (filtered mtx)
try:
    g=pd.read_csv(io.BytesIO(S.get(url("GSE130973","GSE130973_genes_filtered.tsv.gz"),timeout=600).content),sep="\t",header=None,compression="gzip")
    b=pd.read_csv(io.BytesIO(S.get(url("GSE130973","GSE130973_barcodes_filtered.tsv.gz"),timeout=600).content),sep="\t",header=None,compression="gzip")
    print("GSE130973 genes",g.shape,g.head(2).values.tolist(),"barcodes",b.shape,b.head(2).values.ravel().tolist()); names_check(g.iloc[:,-1],"GSE130973")
except Exception as e: print("GSE130973 FAILED",repr(e)[:400])
# --- Jung cross-species DRG series: file lists only
for gse in ["GSE201653","GSE201585","GSE201546"]:
    try: print(gse,"filelist:\n",filelist(gse)[:1500])
    except Exception as e: print(gse,"FAILED",repr(e)[:300])
print("SMOKE DONE")
