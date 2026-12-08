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

# atl-09-deep-human: deep robustness, human DRG (DEVIATIONS_ATLAS item 10).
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
DATASETS=[("GSE201586","GSE201586 Jung human DRG"),("GSE310000","GSE310000 human DRG"),("GSE168243","GSE168243 human DRG")]
# ===== ATLAS deep robustness core (DEVIATIONS_ATLAS item 10, criteria e-f + neuronal subtypes). DATASETS set above. =====
import glob, json, warnings, statsmodels.api as sm, h5py
from scipy import stats
warnings.filterwarnings("ignore")
T4=["GLP1R","GIPR","GCGR","CALCR"]
SUBM=["SCN10A","SCN11A","PRDM12","TRPV1","TRPA1","NTRK1","CALCA","TAC1","SST","NPPB","OSMR","MRGPRX1","MRGPRD","PIEZO2","TRPM8","PVALB","NTRK2",
      "NTRK3","KIT","ADRA2A","TAFA4","GFRA2","CHRNA3","CALB1","NEFH","RUNX3","TH","P2RX3","GFRA3","PTGIR","SNAP25","RBFOX3","CHRNA7","BMPR1B","OPRM1"]
GL=["MPZ","SOX10","FABP7","PTPRC","DCN","APOE","PECAM1","COL1A1"]
NEUM=["SNAP25","RBFOX3","PRDM12","SCN10A","NEFH","CALCA","TAC1","PVALB"]
GENES=list(dict.fromkeys(T4+NULL+SENS+SUBM+GL+NEUM+["SCN9A"]))
OUT={"calls":[],"ambient":[],"subtype_calls":[],"subtype_markers":[],"persample_sub":[]}
def flush():
    for k,v in OUT.items():
        if v: pd.DataFrame(v).to_csv(f"deep_{k}.csv",index=False)
def expit(z): return 1/(1+np.exp(-z))
def adj_det(y,lx,at):
    k=int(y.sum()); n=len(y)
    if k==0: return 0.0,k
    if k==n: return 1.0,k
    try:
        r=sm.GLM(y,sm.add_constant(lx),family=sm.families.Binomial()).fit(); return float(expit(r.params[0]+r.params[1]*at)),k
    except Exception: return k/n,k
def gidx(var):
    up={}
    for i,x in enumerate(map(str,var)): up.setdefault(x.upper(),[]).append(i)
    return {g:up[g] for g in GENES if g in up}
def frame(X,var,obs):
    X=X.tocsc() if sp.issparse(X) else sp.csc_matrix(X); m=gidx(var)
    df=pd.DataFrame({g:np.asarray(X[:,i].sum(axis=1)).ravel().astype(np.int32) for g,i in m.items()},index=obs)
    df["total"]=np.asarray(X.sum(axis=1)).ravel(); return df
def null_ok_of(D,compcol):
    nc=[g for g in NULL if g in D]; fr=D.groupby(compcol)[nc].apply(lambda t:(t>0).mean()); return [g for g in nc if fr[g].max()<=0.10]
def call_rows(D,groupcol,nullok,tag,ds,minn=50):
    rows=[]
    for grp,T in D.groupby(groupcol):
        if len(T)<minn: continue
        lx=np.log(T.total.values); at=np.log(np.median(T.total.values))
        nv=np.array([adj_det((T[g].values>0).astype(float),lx,at)[0] for g in nullok]); p95=float(np.percentile(nv,95)) if len(nv) else np.nan
        for g in [x for x in T4 if x in T]:
            a,k=adj_det((T[g].values>0).astype(float),lx,at)
            rows.append(dict(dataset=ds,tag=tag,group=grp,gene=g,n=len(T),det=k,adj=a,null_p95=p95,call=bool(a>p95 and k>=10),median_total=float(np.median(T.total))))
    return rows
def rule(df,cl):
    """npd-07 compartment rule on cluster labels cl (array), from counts frame df."""
    det=(df[[g for g in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA","APOE","FABP7","DCN","PTPRC","MPZ"] if g in df]]>0)
    fr=det.groupby(cl).mean(); neu=[g for g in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA"] if g in fr]; gl=[g for g in ["APOE","FABP7","DCN","PTPRC","MPZ"] if g in fr]
    neuronal=fr[neu].max(axis=1)>fr[gl].max(axis=1); noc=neuronal&(fr[[g for g in ["SCN10A","PRDM12"] if g in fr]].mean(axis=1)>0.3)
    s=pd.Series(cl,index=df.index); return np.where(s.map(noc).astype(bool),"nociceptor",np.where(s.map(neuronal).astype(bool),"other neuron","non-neuronal"))
def soup_from_raw(rawpath,filtered_bcs):
    """sum of counts of GENES over empty droplets (10-100 UMI, not called as cells) of one raw 10x h5 (CellRanger v3)."""
    with h5py.File(rawpath,"r") as f:
        g=f["matrix"]; bc=np.array(g["barcodes"][:]).astype(str); shape=tuple(g["shape"][:])
        X=sp.csc_matrix((g["data"][:],g["indices"][:],g["indptr"][:]),shape=shape)     # genes x barcodes
        names=np.array(g["features"]["name"][:]).astype(str)
    tot=np.asarray(X.sum(axis=0)).ravel(); empty=(tot>=10)&(tot<=100)&(~np.isin(bc,list(filtered_bcs)))
    E=X[:,np.where(empty)[0]]; m=gidx(names)
    s={gn:float(E[i,:].sum()) for gn,i in m.items()}; s["__total__"]=float(tot[empty].sum()); s["__n_empty__"]=int(empty.sum()); return s
def load(gse):
    """filtered matrices (h5 or mtx/csv) + paths of raw h5 per sample when present."""
    d=f"{W}/{gse}"; os.makedirs(d,exist_ok=True); t=fetch(url(gse,f"{gse}_RAW.tar"),f"{W}/{gse}.tar")
    with tarfile.open(t) as tf: tf.extractall(d)
    os.remove(t); fs=sorted(os.listdir(d)); ads=[]; raws={}
    for f in fs:
        if f.endswith(".h5") and "raw_feature" in f: raws[f[:10]]=os.path.join(d,f)
    for f in [f for f in fs if f.endswith(".h5") and "raw_feature" not in f]:
        a=sc.read_10x_h5(os.path.join(d,f)); a.var_names_make_unique(); a.obs["sample"]=f[:10]; a.obs["bc"]=a.obs_names.astype(str); sc.pp.filter_cells(a,min_genes=300); ads.append(a)
    if not ads:   # fall back to the atl-04 loader (mtx / csv)
        shutil.rmtree(d,ignore_errors=True); A=load_generic(gse); A.obs["bc"]=A.obs_names.astype(str); return A,{}
    A=sc.concat(ads,join="inner",index_unique="-"); print(gse,A.shape,"raw files",len(raws)); return A,raws
for gse,ds in DATASETS:
    try:
        A,raws=load(gse); sc.pp.filter_cells(A,min_genes=300)
        try:
            sc.pp.scrublet(A,batch_key="sample"); nd=int(A.obs.predicted_doublet.sum()); A=A[~A.obs.predicted_doublet.values].copy(); print(ds,"scrublet removed",nd)
        except Exception as e: print(ds,"scrublet failed",repr(e)[:200])
        df=frame(A.X,A.var_names,A.obs_names); A.layers["counts"]=A.X.copy()
        sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
        sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key="sample" if A.obs["sample"].nunique()>1 else None)
        sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A)
        comps={}
        for res in [0.5,1.0,2.0]:
            sc.tl.leiden(A,resolution=res,key_added=f"cl{res}"); comps[res]=rule(df,A.obs[f"cl{res}"].astype(str).values)
            D=df.assign(compartment=comps[res]); nok=null_ok_of(D,"compartment")
            OUT["calls"]+=call_rows(D,"compartment",nok,f"res{res}",ds); print(ds,"res",res,pd.Series(comps[res]).value_counts().to_dict(),flush=True)
        flush()
        D=df.assign(compartment=comps[1.0],sample=A.obs["sample"].values,bc=A.obs["bc"].values); nok=null_ok_of(D,"compartment")
        # (e) ambient from empty droplets, per sample
        for smp,rp in raws.items():
            try:
                Ds=D[D["sample"]==smp]; s=soup_from_raw(rp,set(Ds.bc)); os.remove(rp)
                if s["__total__"]<=0: continue
                for comp,T in Ds.groupby("compartment"):
                    ex=GL if comp!="non-neuronal" else NEUM
                    rho={m:(T[m].sum()/T.total.sum())/(s[m]/s["__total__"]) for m in ex if m in T and s.get(m,0)>0}
                    if not rho: continue
                    for rn,rh in [("rho_max",max(rho.values())),("rho_med",float(np.median(list(rho.values()))))]:
                        for g in [x for x in T4+nok if x in T and x in s]:
                            lam=rh*T.total.values*s[g]/s["__total__"]
                            OUT["ambient"].append(dict(dataset=ds,sample=smp,compartment=comp,gene=g,cls="target" if g in T4 else "null",n=len(T),obs=int((T[g]>0).sum()),
                                                       expected=float(np.sum(1-np.exp(-lam))),rho_kind=rn,rho=rh,soup_share=s[g]/s["__total__"],n_empty=s["__n_empty__"]))
            except Exception as e: print(ds,smp,"ambient failed",repr(e)[:300])
        flush()
        # neuronal subtypes
        neu=np.isin(comps[1.0],["nociceptor","other neuron"])
        N=A[neu].copy(); N.X=N.layers["counts"].copy(); sc.pp.normalize_total(N,target_sum=1e4); sc.pp.log1p(N)
        sc.pp.highly_variable_genes(N,n_top_genes=2000,batch_key="sample" if N.obs["sample"].nunique()>1 else None)
        sc.pp.pca(N,n_comps=30); sc.pp.neighbors(N); sc.tl.leiden(N,resolution=1.0,key_added="ncl")
        Dn=D[neu].assign(ncl="n"+N.obs.ncl.astype(str).values)
        OUT["subtype_calls"]+=call_rows(Dn,"ncl",nok,"neuron_subcluster",ds,minn=30)
        fr=(Dn[[g for g in SUBM+GL if g in Dn]]>0).groupby(Dn.ncl).mean()
        for c,r in fr.iterrows(): OUT["subtype_markers"].append(dict(dataset=ds,ncl=c,n=int((Dn.ncl==c).sum()),median_total=float(Dn[Dn.ncl==c].total.median()),**r.round(4).to_dict()))
        sc.tl.rank_genes_groups(N,"ncl",method="t-test",n_genes=25)
        top=pd.DataFrame(N.uns["rank_genes_groups"]["names"]); top.to_csv(f"deep_topmarkers_{gse}.csv",index=False)
        G=N.X.tocsc() if sp.issparse(N.X) else sp.csc_matrix(N.X); gl=pd.Series(N.obs.ncl.values)
        means={c:np.asarray(G[np.where(gl==c)[0],:].mean(axis=0)).ravel() for c in sorted(gl.unique(),key=int)}
        PB=pd.DataFrame(means,index=[v.upper() for v in N.var_names]); PB=PB[PB.max(axis=1)>0.05]; PB.columns=["n"+c for c in PB.columns]
        PB.to_csv(f"deep_pseudobulk_{gse}.csv.gz",compression="gzip")
        for c,Tc in Dn.groupby("ncl"):
            for smp,Ts in Tc.groupby("sample"):
                if len(Ts)<20: continue
                for g in ["GCGR","GIPR","GLP1R"]:
                    if g in Ts: OUT["persample_sub"].append(dict(dataset=ds,ncl=c,sample=smp,gene=g,n=len(Ts),det=int((Ts[g]>0).sum())))
        flush(); print(ds,"DONE",flush=True); del A,N
        shutil.rmtree(f"{W}/{gse}",ignore_errors=True)
    except Exception as e:
        import traceback; traceback.print_exc(); print(ds,"FAILED",repr(e)[:800]); flush()
