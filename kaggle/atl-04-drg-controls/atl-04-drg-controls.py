# ===== ATLAS common block (PROTOCOL_ATLAS.md). Pasted at the top of every atl-0x extraction kernel by build.sh. =====
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","scanpy","leidenalg","igraph"],check=False)
import os, re, io, gzip, shutil, tarfile, requests, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
W="/kaggle/working"; GEO="https://ftp.ncbi.nlm.nih.gov/geo/series"
TARGETS=["GLP1R","GIPR","GCGR","CALCR","RAMP1","RAMP2","RAMP3"]
NULL=[l.split("\t")[0] for l in """# Background null panel for PROTOCOL_ATLAS.md (frozen 2026-12-06). Tissue-restricted genes of organs not analysed.
# Blood genes (HBB, HBA1) are excluded on purpose: blood is genuinely present in every tissue sample.
ALB	liver
APOA1	liver
APOC3	liver
FGA	liver
FGB	liver
SERPINC1	liver
CYP2E1	liver
HP	liver
AHSG	liver
SFTPC	lung
SFTPB	lung
SFTPA1	lung
SFTPA2	lung
MYH6	heart
MYH7	heart
NPPA	heart
NPPB	heart
MYL7	heart
ACTA1	skeletal muscle
MYH1	skeletal muscle
MYH2	skeletal muscle
CKM	skeletal muscle
MYLPF	skeletal muscle
INS	pancreas (endocrine)
GCG	pancreas (endocrine)
PRSS1	pancreas (exocrine)
CPA1	pancreas (exocrine)
CELA3A	pancreas (exocrine)
CTRB1	pancreas (exocrine)
PNLIP	pancreas (exocrine)
TG	thyroid
TPO	thyroid
PRL	pituitary
GH1	pituitary
LHB	pituitary
UMOD	kidney
SLC34A1	kidney
NPHS1	kidney
NPHS2	kidney
GKN1	stomach
GKN2	stomach
LIPF	stomach
PGA3	stomach
PRM1	testis
PRM2	testis
STATH	salivary gland
HTN3	salivary gland
CSN2	mammary gland
LALBA	mammary gland
KLK3	prostate
""".strip().splitlines() if l and not l.startswith("#")]
SENS=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
MARK=["SCN10A","SCN9A","NEFH","PRDM12","CALCA","TAC1","TRPV1","PVALB","SNAP25","RBFOX3","APOE","FABP7","DCN","PTPRC","MPZ","SOX10",
      "KRT14","KRT10","KRT5","COL1A1","PECAM1","VWF","PMEL","MLANA","ACTA2","RGS5","CD3E","LYZ","TPSAB1"]
PANEL=list(dict.fromkeys(TARGETS+NULL+SENS+MARK))
# mouse ortholog symbols that differ from Title-case human symbols
MOUSE_ALIAS={"INS":["Ins1","Ins2"],"GH1":["Gh"],"PGA3":["Pga5"],"CELA3A":["Cela3a","Cela3b"],"SFTPA1":["Sftpa1"],"PRM1":["Prm1"],"PRM2":["Prm2"]}
def url(gse,f): return f"{GEO}/{gse[:-3]}nnn/{gse}/suppl/{f}"
def fetch(u,dest):
    with S.get(u,stream=True,timeout=7200) as r:
        r.raise_for_status(); shutil.copyfileobj(r.raw,open(dest,"wb"),length=1<<22)
    return dest
def resolve(var_names):
    """map each PANEL gene (human symbol) to the column(s) of var_names: exact, then case-insensitive, then mouse aliases."""
    v=list(map(str,var_names)); up={}
    for i,x in enumerate(v): up.setdefault(x.upper(),[]).append(i)
    out={}
    for g in PANEL:
        idx=up.get(g,[])
        if not idx and g in MOUSE_ALIAS: idx=[j for a in MOUSE_ALIAS[g] for j in up.get(a.upper(),[])]
        if idx: out[g]=idx
    return out
def panel_frame(X,var_names,obs_index):
    """X: cells x genes counts (sparse ok). returns DataFrame of PANEL gene counts (aliases summed) + total."""
    X=X.tocsc() if sp.issparse(X) else sp.csc_matrix(X)
    m=resolve(var_names); cols={}
    for g,idx in m.items():
        col=X[:,idx].sum(axis=1); cols[g]=np.asarray(col).ravel().astype(np.int32)
    df=pd.DataFrame(cols,index=obs_index); df["total"]=np.asarray(X.sum(axis=1)).ravel()
    return df
def save(df,name,meta):
    """df: panel counts + total; meta: same index with columns compartment, subtype, sample."""
    out=pd.concat([meta[["compartment","subtype","sample"]],df],axis=1); out.insert(0,"dataset",name)
    fn=f"panel_{re.sub(r'[^A-Za-z0-9]+','_',name)}.csv.gz"; out.to_csv(fn,index_label="cell",compression="gzip")
    miss=[g for g in TARGETS if g not in df.columns]; nn=sum(g in df.columns for g in NULL)
    print(f"SAVED {fn}: {len(out)} cells; compartments {out.compartment.value_counts().to_dict()}; targets missing {miss}; null genes found {nn}/{len(NULL)}; median total {out.total.median():.0f}")
def leiden_compartments(A,species="human"):
    """npd-07 rule, case-insensitive markers: neuronal clusters by marker detection; nociceptors where SCN10A/PRDM12 >30%."""
    A.layers["counts"]=A.X.copy(); sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key="sample" if A.obs["sample"].nunique()>1 else None)
    sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A); sc.tl.leiden(A,resolution=1.0,key_added="cl")
    m=resolve(A.var_names); C=A.layers["counts"].tocsc()
    def det(g): return pd.Series(np.asarray((C[:,m[g]].sum(axis=1)>0)).ravel(),index=A.obs_names) if g in m else None
    D={g:det(g) for g in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA","APOE","FABP7","DCN","PTPRC","MPZ"] if g in m}
    fr=pd.DataFrame({g:s.groupby(A.obs.cl).mean() for g,s in D.items()})
    neu=[g for g in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA"] if g in fr]; gl=[g for g in ["APOE","FABP7","DCN","PTPRC","MPZ"] if g in fr]
    neuronal=fr[neu].max(axis=1)>fr[gl].max(axis=1)
    noc=neuronal&(fr[[g for g in ["SCN10A","PRDM12"] if g in fr]].mean(axis=1)>0.3)
    comp=np.where(A.obs.cl.map(noc).astype(bool),"nociceptor",np.where(A.obs.cl.map(neuronal).astype(bool),"other neuron","non-neuronal"))
    print("cluster marker fractions:\n",fr.round(2).assign(neuronal=neuronal,noc=noc).to_string())
    return pd.DataFrame({"compartment":comp,"subtype":"cl"+A.obs.cl.astype(str).values,"sample":A.obs["sample"].values},index=A.obs_names)
def load_h5_tar(gse,keep=lambda n: True):
    d=f"{W}/{gse}"; os.makedirs(d,exist_ok=True)
    t=fetch(url(gse,f"{gse}_RAW.tar"),f"{W}/{gse}.tar")
    with tarfile.open(t) as tf: tf.extractall(d,members=[m for m in tf.getmembers() if "raw_feature" not in m.name and keep(m.name)])
    os.remove(t); ads=[]
    for f in sorted(os.listdir(d)):
        if f.endswith(".h5"):
            a=sc.read_10x_h5(os.path.join(d,f)); a.var_names_make_unique(); a.obs["sample"]=f[:10]; sc.pp.filter_cells(a,min_genes=300); ads.append(a)
    A=sc.concat(ads,join="inner",index_unique="-"); shutil.rmtree(d,ignore_errors=True); print(gse,A.shape); return A
# ===== end common block =====

# ATL-04: human DRG datasets of the short communication under the atlas rule (GSE168243, GSE310000, GSE249746), the
# mouse nodose neuronal positive control (GSE185173) and the human islet non-neuronal positive control (GSE202491).
def load_generic(gse):
    d=f"{W}/{gse}"; os.makedirs(d,exist_ok=True)
    t=fetch(url(gse,f"{gse}_RAW.tar"),f"{W}/{gse}.tar")
    with tarfile.open(t) as tf: tf.extractall(d,members=[m for m in tf.getmembers() if "raw_feature" not in m.name])
    os.remove(t); fs=sorted(os.listdir(d)); ads=[]
    for f in [f for f in fs if f.endswith(".h5")]:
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
                rr=[l.rstrip("\n")+"\tGene Expression\n" for l in gzip.open(ff,"rt")]; gzip.open(ff,"wt").writelines(rr)
            a=sc.read_10x_mtx(sd); a.var_names_make_unique(); a.obs["sample"]=p[:10]; ads.append(a)
    if not ads:
        for f in [f for f in fs if re.search(r"\.(csv|tsv|txt)(\.gz)?$",f)]:
            df=pd.read_csv(os.path.join(d,f),sep=None,engine="python",index_col=0)
            if df.shape[0]<df.shape[1]: df=df.T
            gi=df.index.str.match(r"^[A-Z0-9\-\.]+$").mean()>0.5
            a=sc.AnnData(sp.csr_matrix(df.T.values.astype(float)) if gi else sp.csr_matrix(df.values.astype(float)))
            a.obs_names=df.columns if gi else df.index; a.var_names=df.index if gi else df.columns; a.obs["sample"]=f[:10]; ads.append(a)
    A=sc.concat(ads,join="inner",index_unique="-"); shutil.rmtree(d,ignore_errors=True); print(gse,A.shape); return A
for gse in ["GSE168243","GSE310000"]:
    try:
        A=load_generic(gse); sc.pp.filter_cells(A,min_genes=300); df=panel_frame(A.X,A.var_names,A.obs_names); M=leiden_compartments(A)
        save(df,f"{gse} human DRG",M); del A
    except Exception as e: print(gse,"FAILED",repr(e)[:800])
# deep single-soma (reads; nociceptive = >=5 reads SCN10A or PRDM12)
try:
    f=fetch(url("GSE249746","GSE249746_Expression_matrix_raw_counts.csv.gz"),f"{W}/soma.csv.gz"); X=pd.read_csv(f,index_col=0); os.remove(f)
    if "GAPDH" not in X.index: X=X.T
    df=panel_frame(sp.csr_matrix(X.T.values),X.index,X.columns)
    noc=(df.get("SCN10A",0)>=5)|(df.get("PRDM12",0)>=5)
    M=pd.DataFrame({"compartment":np.where(noc,"nociceptor","other neuron"),"subtype":"soma","sample":[c.split("-")[0] for c in X.columns]},index=X.columns)
    save(df,"GSE249746 human DRG single-soma",M)
except Exception as e: print("SOMA FAILED",repr(e)[:800])
# mouse nodose positive control
try:
    f=fetch(url("GSE185173","GSE185173_nodoseMerged.counts.csv.gz"),f"{W}/nod.csv.gz"); X=pd.read_csv(f,index_col=0); os.remove(f)
    if "Gapdh" not in X.index: X=X.T
    meta=pd.read_csv(io.BytesIO(S.get(url("GSE185173","GSE185173_nodoseMerged.meta.csv.gz"),timeout=600).content),compression="gzip",index_col=0)
    df=panel_frame(sp.csr_matrix(X.T.values),X.index,X.columns); common=df.index.intersection(meta.index.astype(str)); print("nodose matched",len(common),"of",len(df))
    pid=meta.loc[common,"predicted.id"].astype(str)
    comp=np.where(pid.str.match(r"^(NG|JG)\d+"),"vagal sensory neuron",np.where(pid=="Sympathetic","sympathetic neuron","non-neuronal"))
    M=pd.DataFrame({"compartment":comp,"subtype":pid.values,"sample":meta.loc[common,"orig.ident"].astype(str).values},index=common)
    save(df.loc[common],"GSE185173 mouse nodose",M)
except Exception as e: print("NODOSE FAILED",repr(e)[:800])
# human islet positive control (raw counts + authors' labels)
try:
    def h5(u,n):
        f=fetch(u,f"{W}/{n}.h5ad.gz")
        with gzip.open(f,"rb") as fi, open(f"{W}/{n}.h5ad","wb") as fo: shutil.copyfileobj(fi,fo,length=1<<22)
        os.remove(f); return f"{W}/{n}.h5ad"
    lab=sc.read_h5ad(h5(url("GSE202491","GSE202491_final_cluster.h5ad.gz"),"lab"),backed="r"); L=lab.obs[["anno","donor"]].copy(); del lab
    A=sc.read_h5ad(h5(url("GSE202491","GSE202491_raw.h5ad.gz"),"raw")); A=A[A.obs_names.intersection(L.index)].copy()
    an=L.loc[A.obs_names,"anno"].astype(str)
    keep=an.isin(["alpha","beta","delta","gamma"]).values; A=A[keep].copy(); an=an[keep]   # adult endocrine cells
    df=panel_frame(A.X,A.var_names,A.obs_names)
    M=pd.DataFrame({"compartment":an.values,"subtype":an.values,"sample":L.loc[A.obs_names,"donor"].astype(str).values},index=A.obs_names)
    save(df,"GSE202491 human islet",M)
    for n in ["lab","raw"]: os.remove(f"{W}/{n}.h5ad")
except Exception as e: print("ISLET FAILED",repr(e)[:800])
