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

# ATL-02: human spinal cord (GSE190442, authors' labels; dense CSV streamed for panel genes only) and human skin
# (GSE130973, marker-based labels per Leiden cluster).
# ---- spinal cord
try:
    meta=pd.read_csv(io.BytesIO(S.get(url("GSE190442","GSE190442_aggregated_metadata_postqc.csv.gz"),timeout=600).content),compression="gzip",index_col=0)
    f=fetch(url("GSE190442","GSE190442_aggregated_counts_postqc.csv.gz"),f"{W}/cord.csv.gz")
    want=set(PANEL)|{a.upper() for v in MOUSE_ALIAS.values() for a in v}; rows={}
    with gzip.open(f,"rt") as fh:
        cells=[c.strip('"') for c in fh.readline().rstrip("\n").split(",")[1:]]
        for line in fh:
            name,rest=line.split(",",1); name=name.strip('"')
            if name.upper() in want: rows[name]=np.array(rest.rstrip("\n").split(","),dtype=np.float32).astype(np.int32)
    os.remove(f)
    P=pd.DataFrame(rows,index=cells); m=resolve(P.columns)
    df=pd.DataFrame({g:P.iloc[:,idx].sum(axis=1).astype(np.int32) for g,idx in m.items()},index=P.index)
    meta.index=meta.index.astype(str); norm=lambda x: re.sub(r"[^A-Za-z0-9]","",x)
    print("cord id examples: counts",list(df.index[:3]),"meta",list(meta.index[:3]))
    df.index=[norm(x) for x in df.index]; meta.index=[norm(x) for x in meta.index]
    meta=meta[~meta.index.duplicated(keep=False)]; df=df[~df.index.duplicated(keep=False)]
    common=df.index.intersection(meta.index); print("cord barcodes matched",len(common),"of",len(df))
    mm=meta.loc[common]; df=df.loc[common]; df["total"]=mm["nCount_RNA"].values
    st=mm["subtype_annotation"].astype(str)
    comp=np.where(mm["top_level_annotation"]!="Neurons","non-neuronal",np.where(st.str.startswith("Ex-Dorsal")|st.str.startswith("Inh-Dorsal"),"dorsal-horn neuron","other neuron"))
    M=pd.DataFrame({"compartment":comp,"subtype":st.values,"sample":mm["sample"].astype(str).values},index=common)
    save(df,"GSE190442 human spinal cord",M)
except Exception as e: print("CORD FAILED",repr(e)[:800])
# ---- skin
try:
    for f in ["GSE130973_matrix_filtered.mtx.gz","GSE130973_genes_filtered.tsv.gz","GSE130973_barcodes_filtered.tsv.gz"]: fetch(url("GSE130973",f),f"{W}/{f}")
    import scipy.io as sio
    X=sio.mmread(f"{W}/GSE130973_matrix_filtered.mtx.gz").tocsr().T.tocsr()
    g=pd.read_csv(f"{W}/GSE130973_genes_filtered.tsv.gz",sep="\t",header=None); b=pd.read_csv(f"{W}/GSE130973_barcodes_filtered.tsv.gz",sep="\t",header=None)
    A=sc.AnnData(X); A.var_names=g.iloc[:,1].astype(str).values; A.var_names_make_unique(); A.obs_names=b.iloc[:,0].astype(str).values
    A.obs["sample"]=[x.split("-")[-1] for x in A.obs_names]; print("skin",A.shape)
    df=panel_frame(A.X,A.var_names,A.obs_names)
    A.layers["counts"]=A.X.copy(); sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A); sc.pp.highly_variable_genes(A,n_top_genes=2000)
    sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A); sc.tl.leiden(A,resolution=1.0,key_added="cl")
    TYPES={"keratinocyte":["KRT14","KRT10","KRT5"],"fibroblast":["COL1A1","DCN"],"endothelial":["PECAM1","VWF"],"immune":["PTPRC","CD3E","LYZ","TPSAB1"],
           "melanocyte":["PMEL","MLANA"],"smooth muscle/pericyte":["ACTA2","RGS5"]}
    m=resolve(A.var_names); C=A.layers["counts"].tocsc()
    det=pd.DataFrame({gn:np.asarray((C[:,m[gn]].sum(axis=1)>0)).ravel() for t in TYPES.values() for gn in t if gn in m},index=A.obs_names)
    fr=det.groupby(A.obs.cl.values).mean()
    score=pd.DataFrame({t:fr[[x for x in gs if x in fr]].mean(axis=1) for t,gs in TYPES.items()})
    lab=score.idxmax(axis=1).where(score.max(axis=1)>0.3,"unassigned"); print("skin cluster labels:\n",score.round(2).assign(label=lab).to_string())
    M=pd.DataFrame({"compartment":A.obs.cl.map(lab).values,"subtype":"cl"+A.obs.cl.astype(str).values,"sample":A.obs["sample"].values},index=A.obs_names)
    save(df,"GSE130973 human skin",M)
except Exception as e: print("SKIN FAILED",repr(e)[:800])
