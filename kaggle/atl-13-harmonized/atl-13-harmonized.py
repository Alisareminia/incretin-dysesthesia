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

# ATL-13: Bhuiyan 2024 harmonized DRG neuron atlas (DEVIATIONS_ATLAS item 14). Panel genes + metadata exported from R,
# compartments by the prespecified label rule, then the unchanged atl-05 decision rule (appended below by build_13.sh).
import json, time
U="https://www.dropbox.com/scl/fo/x9c173p8p0wxze15c29ln/AIEbaG7XNg9HncmOubsPnJQ/DRG_neurons_release.Rds?rlkey=gsg6vcp5sm8e88s36ffml4uur&dl=1"
f=f"{W}/drg_neurons.Rds"; t0=time.time(); fetch(U,f); print("downloaded",os.path.getsize(f)/1e9,"GB in",round(time.time()-t0),"s")
genes=",".join(f'"{g}"' for g in PANEL)+","+",".join(f'"{a}"' for v in MOUSE_ALIAS.values() for a in v)
R=f'''options(HTTPUserAgent=sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
repo<-"https://packagemanager.posit.co/cran/__linux__/noble/latest"
for(p in c("SeuratObject")) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos=repo)
suppressMessages({{library(Matrix); library(SeuratObject)}})
x<-readRDS("{f}"); cat("class",class(x),"\\n"); print(x); gc()
md<-x@meta.data; cat("meta columns:\\n"); print(sapply(md,function(v) length(unique(v))))
for(cn in names(md)) if(length(unique(md[[cn]]))<=80) {{cat("==",cn,"\\n"); print(sort(table(md[[cn]]),decreasing=TRUE))}}
a<-"RNA"; cat("assays",Assays(x),"using",a,"\\n"); DefaultAssay(x)<-"RNA"; x[["integrated"]]<-NULL; gc(); A<-x[[a]]; cat("assay class",class(A),"\\n")
ly<-tryCatch(Layers(A,search="counts"),error=function(e) "counts"); cat("count layers",length(ly),"\\n")
cnt<-if(length(ly)<=1) GetAssayData(A,layer="counts") else do.call(cbind,lapply(ly,function(l) LayerData(A,layer=l))); rm(x); gc()
cnt<-cnt[,rownames(md)]; cat("counts dim",dim(cnt),"; genes head",head(rownames(cnt),15),"\\n")
cat("count value check (non-integer fraction of first 1e5 nonzeros):",mean(cnt@x[1:min(1e5,length(cnt@x))]%%1!=0),"\\n")
tot<-Matrix::colSums(cnt); want<-toupper(c({genes})); keep<-which(toupper(rownames(cnt)) %in% want)
sub<-as.matrix(t(cnt[keep,,drop=FALSE])); df<-data.frame(md,sub,check.names=FALSE); df$total<-tot
cat("panel genes found",length(keep),"\\n"); write.csv(df,gzfile("{W}/harmonized_drg_neurons_raw.csv.gz"),row.names=TRUE)'''
open(f"{W}/h.R","w").write(R)
r=subprocess.run(["Rscript",f"{W}/h.R"],capture_output=True,text=True); print(r.stdout[-12000:]); print("STDERR",r.stderr[-3000:]); os.remove(f)
P=pd.read_csv(f"{W}/harmonized_drg_neurons_raw.csv.gz",index_col=0,low_memory=False); print("raw table",P.shape)
pan=[c for c in P.columns if c.upper() in {g.upper() for g in PANEL} or c in [a for v in MOUSE_ALIAS.values() for a in v]]
meta=P.drop(columns=pan+["total"]); X=P[pan]
m=resolve(X.columns); df=pd.DataFrame({g:X.iloc[:,idx].sum(axis=1).astype(np.int32) for g,idx in m.items()},index=P.index); df["total"]=P["total"].values
# identify species / study / sample / label columns from the printed metadata (names unknown before the run)
def pick(pats,maxu=None):
    for c in meta.columns:
        if any(p in c.lower() for p in pats) and (maxu is None or meta[c].nunique()<=maxu): return c
lab=max([c for c in meta.columns if meta[c].nunique()<=60],key=lambda c: meta[c].astype(str).str.contains("Calca|Mrgprd|Trpm8",case=False).mean())
spc=pick(["species","organism"],20); study=pick(["study","dataset","atlas","paper","source"],80); smp=pick(["sample","orig.ident","donor","library"])
print("COLUMNS label",lab,"species",spc,"study",study,"sample",smp)
def comp(l):
    s=str(l).lower()
    if re.search("atf3|injur",s): return "excluded"
    if "trpm8" in s: return "TRPM8 neuron"
    if re.search(r"calca|mrgprd|mrgpra3|mrgprb4|sst(?!r)",s): return "nociceptor"
    return "other neuron"
mp={l:comp(l) for l in meta[lab].astype(str).unique()}; print("LABEL MAP:"); [print(f"  {k!r:45} -> {v}") for k,v in sorted(mp.items(),key=lambda kv:kv[1])]
M=pd.DataFrame({"compartment":meta[lab].astype(str).map(mp),"subtype":meta[lab].astype(str),"sample":meta[smp].astype(str) if smp else "all"},index=P.index)
keep=M.compartment!="excluded"; M,df,meta=M[keep],df[keep],meta[keep]
print("cells by species/study/compartment:"); print(pd.crosstab([meta[spc],meta[study]] if study else meta[spc],M.compartment).to_string())
for sp_,ix in meta.groupby(spc).groups.items():
    save(df.loc[ix],f"Harmonized {sp_} DRG",M.loc[ix])
    if "human" in str(sp_).lower() and study:
        for st,ix2 in meta.loc[ix].groupby(study).groups.items():
            if len(ix2)>=300: save(df.loc[ix2],f"Harmonized human {st}",M.loc[ix2])
os.remove(f"{W}/harmonized_drg_neurons_raw.csv.gz") if os.path.getsize(f"{W}/harmonized_drg_neurons_raw.csv.gz")>5e9 else None
# ===== atl-05 decision rule (unchanged), applied to the panels written above =====

# ATL-05: the PROTOCOL_ATLAS.md decision rule, applied identically to every panel file from atl-01..04.
#  adjusted detection: logistic detection ~ log(total counts) within the group, evaluated at the group's median depth
#  background: 95th percentile of the null panel (null genes detected in >10% of cells in any compartment of the dataset
#              are dropped as genuinely expressed there; DEVIATIONS_ATLAS item 4); call = adj > p95 AND >= 10 detecting cells
#  enrichment: among neurons, OR of nociceptor vs other neuron, adjusted for log depth, vs the null OR 95th percentile
import glob, warnings, numpy as np, pandas as pd, statsmodels.api as sm
warnings.filterwarnings("ignore")
TARGETS=["GLP1R","GIPR","GCGR","CALCR","RAMP1","RAMP2","RAMP3"]
NULL="ALB APOA1 APOC3 FGA FGB SERPINC1 CYP2E1 HP AHSG SFTPC SFTPB SFTPA1 SFTPA2 MYH6 MYH7 NPPA NPPB MYL7 ACTA1 MYH1 MYH2 CKM MYLPF INS GCG PRSS1 CPA1 CELA3A CTRB1 PNLIP TG TPO PRL GH1 LHB UMOD SLC34A1 NPHS1 NPHS2 GKN1 GKN2 LIPF PGA3 PRM1 PRM2 STATH HTN3 CSN2 LALBA KLK3 ".split()
SENS=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
def expit(z): return 1/(1+np.exp(-z))
def adj_det(y,lx,at):
    k=int(y.sum()); n=len(y)
    if k==0: return 0.0,k
    if k==n: return 1.0,k
    try:
        r=sm.GLM(y,sm.add_constant(lx),family=sm.families.Binomial()).fit()
        return float(expit(r.params[0]+r.params[1]*at)),k
    except Exception: return k/n,k
def firth(X,y,it=60,tol=1e-8):
    """Firth-penalized logistic regression (Jeffreys prior); finite estimates under separation. Returns coefficients."""
    b=np.zeros(X.shape[1])
    for _ in range(it):
        p=1/(1+np.exp(-X@b)); w=p*(1-p); I=X.T@(X*w[:,None])
        try: Ii=np.linalg.inv(I)
        except np.linalg.LinAlgError: Ii=np.linalg.pinv(I)
        h=w*np.einsum("ij,jk,ik->i",X,Ii,X); U=X.T@(y-p+h*(0.5-p)); step=Ii@U
        mx=np.abs(step).max()
        if mx>5: step=step*5/mx
        b=b+step
        if np.abs(step).max()<tol: break
    return b
def noc_or(y,lx,isn):
    """depth-adjusted nociceptor vs other-neuron odds ratio, Firth-penalized (DEVIATIONS_ATLAS item 5)."""
    if y.sum()<5 or y.sum()==len(y): return np.nan
    X=np.column_stack([np.ones(len(y)),lx-lx.mean(),isn.astype(float)])
    return float(np.exp(firth(X,y)[2]))
calls=[]; enr=[]; amy=[]; persample=[]
for f in sorted(glob.glob("/kaggle/working/panel_*.csv.gz")):
    D=pd.read_csv(f,index_col=0); ds=D.dataset.iloc[0]; genes=[g for g in TARGETS+NULL+SENS if g in D.columns]
    D=D[D.total>0]; lx_all=np.log(D.total.values)
    fr=D.groupby("compartment")[[g for g in NULL if g in D.columns]].apply(lambda t:(t>0).mean())
    null_ok=[g for g in fr.columns if fr[g].max()<=0.10]; dropped=[g for g in fr.columns if g not in null_ok]
    print(f"== {ds}: {len(D)} cells; null genes used {len(null_ok)} (dropped as expressed: {dropped})")
    groups=[("compartment",c,D.compartment==c) for c in D.compartment.unique()]
    groups+=[("subtype",s,D.subtype==s) for s,nn in D.subtype.value_counts().items() if nn>=50 and D.subtype.nunique()>1]
    for level,grp,mask in groups:
        T=D[mask.values]; lx=np.log(T.total.values); at=np.log(np.median(T.total.values)); res={}
        for g in genes:
            a,k=adj_det((T[g].values>0).astype(float),lx,at); res[g]=(a,k)
        nullv=np.array([res[g][0] for g in null_ok]); p95=float(np.percentile(nullv,95)) if len(nullv) else np.nan
        for g in genes:
            a,k=res[g]; cls="target" if g in TARGETS else ("null" if g in NULL else "sensitivity")
            calls.append(dict(dataset=ds,level=level,group=grp,gene=g,cls=cls,n=len(T),det=k,raw=k/len(T),adj=a,null_p95=p95,null_max=float(nullv.max()) if len(nullv) else np.nan,
                              null_n=len(nullv),median_total=float(np.median(T.total)),call=bool(a>p95 and k>=10)))
        if level=="compartment":
            c1=(T.get("CALCR",pd.Series(0,index=T.index))>0); cr=pd.Series(False,index=T.index)
            for r in ["RAMP1","RAMP2","RAMP3"]:
                if r in T: cr|=(T[r]>0)
            amy.append(dict(dataset=ds,group=grp,n=len(T),calcr=int(c1.sum()),calcr_ramp=int((c1&cr).sum()),frac_calcr_ramp=float((c1&cr).mean())))
    N=D[D.compartment.isin(["nociceptor","other neuron"])]
    if N.compartment.nunique()==2 and len(N)>200:
        isn=(N.compartment=="nociceptor").values; lx=np.log(N.total.values)
        ors={g:noc_or((N[g].values>0).astype(float),lx,isn) for g in genes}
        nullor=np.array([ors[g] for g in null_ok if np.isfinite(ors[g])]); p95=float(np.percentile(nullor,95)) if len(nullor)>=5 else np.nan
        for g in genes:
            enr.append(dict(dataset=ds,gene=g,cls="target" if g in TARGETS else ("null" if g in NULL else "sensitivity"),OR=ors[g],null_or_p95=p95,null_or_n=len(nullor),
                            det_noc=int((N.loc[isn,g]>0).sum()),enriched=bool(np.isfinite(ors[g]) and np.isfinite(p95) and ors[g]>p95 and (N.loc[isn,g]>0).sum()>=10)))
    if "nociceptor" in set(D.compartment):
        T=D[D.compartment=="nociceptor"]
        for smp,Ts in T.groupby("sample"):
            if len(Ts)<30: continue
            lx=np.log(Ts.total.values); at=np.log(np.median(Ts.total.values))
            nullv=np.array([adj_det((Ts[g].values>0).astype(float),lx,at)[0] for g in null_ok]); p95=float(np.percentile(nullv,95)) if len(nullv) else np.nan
            for g in [x for x in TARGETS if x in Ts.columns]:
                a,k=adj_det((Ts[g].values>0).astype(float),lx,at)
                persample.append(dict(dataset=ds,sample=smp,gene=g,n=len(Ts),det=k,adj=a,null_p95=p95,above=bool(a>p95)))
C=pd.DataFrame(calls); E=pd.DataFrame(enr); A=pd.DataFrame(amy); PS=pd.DataFrame(persample); PS.to_csv("atlas_persample_nociceptor.csv",index=False)
C.to_csv("atlas_calls.csv",index=False); E.to_csv("atlas_enrichment.csv",index=False); A.to_csv("atlas_amylin.csv",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_rows",500)
t=C[(C.level=="compartment")&(C.cls=="target")]
print(t.assign(adj_pct=(100*t.adj).round(3),p95_pct=(100*t.null_p95).round(3))[["dataset","group","gene","n","det","adj_pct","p95_pct","call"]].to_string())
print(E[E.cls=="target"].round(3).to_string()); print(A.to_string())
print("subtype-level calls (targets):"); print(C[(C.level=="subtype")&(C.cls=="target")&(C.call)][["dataset","group","gene","n","det","adj","null_p95"]].to_string())
