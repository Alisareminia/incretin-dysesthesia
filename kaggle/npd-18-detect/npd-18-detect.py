# NPD-18: detectability of GLP1R (external review, 2026-12-02). Exploratory, added after the protocol (DEVIATIONS item 10).
#  A. Positive control: same >=1 UMI detection measure in human islet snRNA-seq (GSE202491), beta cells express GLP1R.
#  B. Benchmark panel in the three human DRG snRNA-seq datasets (same pipeline as npd-07): known low-abundance DRG GPCRs
#     and off-target genes that define the background (ambient RNA / mis-mapping) floor.
#  C. Deep single-soma RNA-seq of human DRG neurons (Yu et al. 2024, GSE249746): same panel at ~30x depth.
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","scanpy","leidenalg","igraph"],check=False)
import os, re, tarfile, io, gzip, shutil, requests, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
TARGET=["GLP1R","GIPR","GCGR"]
LOWGPCR=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
NEG=["ALB","INS","GCG","SFTPC","MYH6","TG","PRL"]
HIGH=["SCN10A","CALCA","TAC1","PRDM12"]
MARK=["SCN9A","NEFH","TRPV1","APOE","FABP7","DCN","PTPRC"]
PANEL=TARGET+LOWGPCR+NEG+HIGH
def wil(k,n,z=1.96):
    if n==0: return np.nan,np.nan
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return c-h,c+h
def fetch(url,dest):
    with S.get(url,stream=True,timeout=3600) as r:
        r.raise_for_status()
        with open(dest,"wb") as f: shutil.copyfileobj(r.raw,f,length=1<<22)
    return dest
def detect_rows(counts,genes,groups,dataset,extra=None):
    """fraction of units with >=1 count (and >=5) per gene and group; counts: units x genes (dense or sparse)"""
    out=[]
    for gname,mask in groups.items():
        n=int(mask.sum())
        if n==0: continue
        sub=counts[mask]
        for j,g in enumerate(genes):
            col=sub[:,j]; col=col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel()
            k1=int((col>=1).sum()); k5=int((col>=5).sum()); lo,hi=wil(k1,n)
            out.append(dict(dataset=dataset,group=gname,gene=g,n=n,det1=k1,frac1=k1/n,lo1=lo,hi1=hi,det5=k5,frac5=k5/n,mean=float(col.mean()),**(extra or {})))
    return out
ROWS=[]

# ---------------- A. islet positive control (raw counts; labels from the authors' processed object)
try:
    def h5(url,name):
        f=fetch(url,f"/kaggle/working/{name}.h5ad.gz")
        with gzip.open(f,"rb") as fi, open(f"/kaggle/working/{name}.h5ad","wb") as fo: shutil.copyfileobj(fi,fo,length=1<<22)
        os.remove(f); return f"/kaggle/working/{name}.h5ad"
    lab=sc.read_h5ad(h5("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202491/suppl/GSE202491_final_cluster.h5ad.gz","lab"),backed="r")
    L=lab.obs[[c for c in ["anno","anno1","anno2","donor","subset"] if c in lab.obs.columns]].copy(); del lab
    for c in L.columns: print("ISLET label",c,L[c].astype(str).value_counts().head(25).to_dict())
    M=sc.read_h5ad(h5("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202491/suppl/GSE202491_raw.h5ad.gz","raw"))
    print("ISLET raw",M.shape,"layers",list(M.layers.keys()),"raw",M.raw is not None, "obs head",list(M.obs_names[:3]),"label head",list(L.index[:3]))
    xs=M.X[:2000]; xs=xs.toarray() if sp.issparse(xs) else np.asarray(xs); print("integer counts:",np.allclose(xs,np.round(xs)),"max",xs.max())
    common=M.obs_names.intersection(L.index); print("barcodes matched to labels:",len(common),"of",M.n_obs)
    if len(common)<0.5*M.n_obs:   # try stripping suffixes
        key=lambda x: re.sub(r"[-_][0-9A-Za-z]+$","",x)
        mp=dict(zip(map(key,L.index),L.index)); idx=[mp.get(key(x)) for x in M.obs_names]
        M.obs["lab"]=[L.loc[i,"anno"] if i is not None and "anno" in L.columns else None for i in idx]
    else:
        M=M[common].copy(); M.obs["lab"]=L.loc[common,"anno"].astype(str).values if "anno" in L.columns else "all"
    g=[x for x in PANEL+["SST","PPY","KRT19","PRSS1"] if x in M.var_names]; print("panel genes present:",g)
    groups={"all nuclei":np.ones(M.n_obs,bool)}
    for v in pd.Series(M.obs["lab"]).dropna().astype(str).unique(): groups[f"anno={v}"]=(M.obs["lab"].astype(str)==v).values
    umi=np.asarray(M.X.sum(1)).ravel()
    ROWS+=detect_rows(M[:,g].X,g,groups,"GSE202491 human islet snRNA-seq",{"median_umi":float(np.median(umi))})
    del M; [os.remove(f"/kaggle/working/{n}.h5ad") for n in ["lab","raw"]]
except Exception as e: print("ISLET FAILED",repr(e)[:800])

# ---------------- B. DRG snRNA-seq datasets (same loading and compartment rules as npd-07)
GENES=list(dict.fromkeys(PANEL+MARK))
def get(gse):
    d=f"/kaggle/working/{gse}"; os.makedirs(d,exist_ok=True)
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{gse}_RAW.tar"
    with S.get(url,stream=True,timeout=1200) as r:
        tf=tarfile.open(fileobj=io.BytesIO(r.content)); tf.extractall(d,members=[m for m in tf.getmembers() if "raw_feature" not in m.name])
    return d,sorted(os.listdir(d))
def load(d,fs,gse):
    ads=[]
    for f in [f for f in fs if f.endswith(".h5") and "raw_feature" not in f]:
        a=sc.read_10x_h5(os.path.join(d,f)); a.var_names_make_unique(); a.obs["sample"]=f[:10]; sc.pp.filter_cells(a,min_genes=300); ads.append(a)
    if not ads:
        pre=sorted({re.sub(r"(barcodes|features|genes|matrix)\.(tsv|mtx)(\.gz)?$","",f) for f in fs if re.search(r"(barcodes|features|genes|matrix)\.(tsv|mtx)",f)})
        for p in pre:
            sd=os.path.join(d,"s_"+p.strip("_")); os.makedirs(sd,exist_ok=True)
            for f in fs:
                if f.startswith(p) and re.search(r"(barcodes|features|genes|matrix)",f):
                    nm=re.sub(r"^"+re.escape(p),"",f)
                    if nm.startswith("genes"): nm=nm.replace("genes","features")
                    src=os.path.join(d,f); dst=os.path.join(sd,nm if nm.endswith(".gz") else nm+".gz")
                    if f.endswith(".gz"): os.replace(src,dst)
                    else: open(dst,"wb").write(gzip.compress(open(src,"rb").read()))
            ff=os.path.join(sd,"features.tsv.gz"); L=gzip.open(ff,"rt").readline().split("\t")
            if len(L)<3:
                rows=[l.rstrip("\n")+"\tGene Expression\n" for l in gzip.open(ff,"rt")]; gzip.open(ff,"wt").writelines(rows)
            a=sc.read_10x_mtx(sd); a.var_names_make_unique(); a.obs["sample"]=p[:10]; ads.append(a)
    if not ads:
        for f in [f for f in fs if re.search(r"\.(csv|tsv|txt)(\.gz)?$",f)]:
            df=pd.read_csv(os.path.join(d,f),sep=None,engine="python",index_col=0)
            if df.shape[0]<df.shape[1]: df=df.T
            gi=df.index.str.match(r"^[A-Z0-9\-\.]+$").mean()>0.5
            a=sc.AnnData(sp.csr_matrix(df.T.values.astype(float)) if gi else sp.csr_matrix(df.values.astype(float)))
            a.obs_names=df.columns if gi else df.index; a.var_names=df.index if gi else df.columns
            a.obs["sample"]=f[:10]; ads.append(a)
    A=sc.concat(ads,join="inner",index_unique="-"); A.obs["gse"]=gse; return A
for gse in ["GSE168243","GSE201586","GSE310000"]:
    try:
        d,fs=get(gse); A=load(d,fs,gse)
        sc.pp.filter_cells(A,min_genes=300); A.layers["counts"]=A.X.copy()
        sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
        sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key="sample" if A.obs["sample"].nunique()>1 else None)
        sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A); sc.tl.leiden(A,resolution=1.0,key_added="cl")
        g=[x for x in GENES if x in A.var_names]; C=A[:,g].layers["counts"]; Cd=C.toarray() if sp.issparse(C) else C
        det=pd.DataFrame(Cd>0,columns=g,index=A.obs_names); det["cl"]=A.obs.cl.values
        frac=det.groupby("cl").mean()
        neu_m=[x for x in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA"] if x in g]; glia_m=[x for x in ["APOE","FABP7","DCN","PTPRC"] if x in g]
        neuronal=frac[neu_m].max(axis=1)>frac[glia_m].max(axis=1)
        noc=neuronal&(frac[[x for x in ["SCN10A","PRDM12"] if x in g]].mean(axis=1)>0.3)
        isn=A.obs.cl.map(neuronal).values.astype(bool); isc=A.obs.cl.map(noc).values.astype(bool)
        umi=np.asarray(A.layers["counts"].sum(1)).ravel()
        print(f"{gse}: {A.n_obs} nuclei; neurons {isn.sum()}, nociceptors {isc.sum()}; median UMI neurons {np.median(umi[isn]):.0f}, non-neuronal {np.median(umi[~isn]):.0f}")
        pg=[x for x in PANEL if x in g]; Cp=A[:,pg].layers["counts"]
        ROWS+=detect_rows(Cp,pg,{"neurons":isn,"nociceptors":isc,"other neurons":isn&~isc,"non-neuronal":~isn},gse,{"median_umi":float(np.median(umi[isn]))})
        del A
    except Exception as e: print(gse,"FAILED:",repr(e)[:500])
    shutil.rmtree(f"/kaggle/working/{gse}",ignore_errors=True)

# ---------------- C. deep single-soma (Smart-seq) human DRG neurons
try:
    f=fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249746/suppl/GSE249746_Expression_matrix_raw_counts.csv.gz","/kaggle/working/soma.csv.gz")
    X=pd.read_csv(f,index_col=0)
    if "GAPDH" not in X.index: X=X.T
    tot=X.sum(0); print("SOMA",X.shape,"median reads/neuron",int(tot.median()),"median genes",int((X>0).sum(0).median()))
    pg=[x for x in PANEL if x in X.index]; C=X.loc[pg].T.values
    noc=((X.loc["SCN10A"]>=5)|(X.loc["PRDM12"]>=5)).values if "PRDM12" in X.index else (X.loc["SCN10A"]>=5).values
    ROWS+=detect_rows(C,pg,{"neurons":np.ones(C.shape[0],bool),"SCN10A/PRDM12-positive neurons":noc},"GSE249746 deep single-soma",{"median_umi":float(tot.median())})
    os.remove(f)
except Exception as e: print("SOMA FAILED",repr(e)[:500])

# D. dropped: GSE255436 holds only the axolotl sample; the harmonized human atlas is not downloadable.

O=pd.DataFrame(ROWS); O.to_csv("detectability_panel.csv",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_rows",2000)
for ds,t in O.groupby("dataset"):
    print("\n====",ds); print(t.pivot_table(index="gene",columns="group",values="frac1").reindex(PANEL+["SST","PPY","KRT19","PRSS1"]).dropna(how="all").mul(100).round(2).to_string())
