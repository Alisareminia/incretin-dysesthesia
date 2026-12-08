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

# ATL-01: human and mouse trigeminal ganglion (GSE197289), authors' labels. Panel genes exported from R.
for spn in ["human","mouse"]:
    try:
        meta=pd.read_csv(io.BytesIO(S.get(url("GSE197289",f"GSE197289_snRNA-seq_{spn}_barcode_meta.csv.gz"),timeout=600).content),compression="gzip")
        f=fetch(url("GSE197289",f"GSE197289_snRNA-seq_{spn}_raw_counts.RDS.gz"),f"{W}/tg_{spn}.RDS.gz")
        raw=f[:-3]
        with gzip.open(f,"rb") as fi, open(raw,"wb") as fo: shutil.copyfileobj(fi,fo,length=1<<22)
        print(spn,"magic bytes after gunzip:",open(raw,"rb").read(8))
        genes=",".join(f'"{g}"' for g in PANEL)+","+",".join(f'"{a}"' for v in MOUSE_ALIAS.values() for a in v)
        R=f'''suppressMessages(library(Matrix))
rd<-function(p){{x<-tryCatch(readRDS(p),error=function(e) NULL); if(is.null(x)) x<-tryCatch(readRDS(gzfile(p)),error=function(e) NULL); x}}
x<-rd("{raw}"); if(is.null(x)) x<-rd("{f}")
if(is.null(x)) {{ if(!requireNamespace("qs",quietly=TRUE)) install.packages("qs",repos="https://packagemanager.posit.co/cran/__linux__/noble/latest"); x<-qs::qread("{raw}") }}
cat("class",class(x),"\\n")
if(!inherits(x,"Matrix") && !is.matrix(x)) {{ if(requireNamespace("SeuratObject",quietly=TRUE)) x<-SeuratObject::LayerData(x[[1]],layer="counts") }}
cat("dim",dim(x),"\\n"); tot<-Matrix::colSums(x)
want<-toupper(c({genes})); keep<-which(toupper(rownames(x)) %in% want)
sub<-as.matrix(t(x[keep,,drop=FALSE])); df<-data.frame(sub,check.names=FALSE); df$total<-tot
write.csv(df,"{W}/tg_{spn}_panel.csv")'''
        open(f"{W}/tg.R","w").write(R)
        r=subprocess.run(["Rscript",f"{W}/tg.R"],capture_output=True,text=True); print(r.stdout[-1500:],r.stderr[-1500:])
        P=pd.read_csv(f"{W}/tg_{spn}_panel.csv",index_col=0); os.remove(f); os.remove(raw)
        # aggregate aliases / case to the human panel symbol
        tot=P.pop("total"); m=resolve(P.columns); df=pd.DataFrame({g:P.iloc[:,idx].sum(axis=1).astype(np.int32) for g,idx in m.items()},index=P.index); df["total"]=tot
        key="cellID"; bc=meta.columns[0]; meta=meta.set_index(bc)
        dup=meta.index.duplicated(keep=False)|False; print(spn,"duplicated meta barcodes dropped:",int(meta.index.duplicated(keep=False).sum()))
        meta=meta[~meta.index.duplicated(keep=False)]; df=df[~df.index.duplicated(keep=False)]
        common=df.index.intersection(meta.index); print(spn,"barcodes matched",len(common),"of",len(df))
        if spn=="mouse": common=common[(meta.loc[common,"model"].isin(["Naive","Control"])).values]   # untreated animals only
        mm=meta.loc[common]
        comp=np.where(mm["class"]!="neuron","non-neuronal",np.where(mm[key].isin(["PEP","NP","SST"]),"nociceptor",np.where(mm[key]=="TRPM8","TRPM8 neuron","other neuron")))
        M=pd.DataFrame({"compartment":comp,"subtype":mm["subtype"].astype(str).values,"sample":(mm["donor"] if "donor" in mm else mm["sample_name"]).astype(str).values},index=common)
        save(df.loc[common],f"GSE197289 {spn} TG",M)
    except Exception as e: print("TG",spn,"FAILED",repr(e)[:800])
