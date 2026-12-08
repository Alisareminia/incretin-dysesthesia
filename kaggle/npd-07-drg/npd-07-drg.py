# NPD-07: H5. Incretin receptor transcripts in human DRG nuclei (GSE168243 discovery; GSE201586 human, GSE310000 replication)
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","scanpy","leidenalg","igraph"],check=False)
import os, re, tarfile, io, gzip, requests, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
GENES=["GLP1R","GIPR","GCGR","RAMP3","CALCR","SCN10A","SCN9A","CALCA","TAC1","TRPV1","PRDM12","NEFH","PVALB","TRPM8","SST","MRGPRX1","APOE","FABP7","DCN","PTPRC","INS"]
def get(gse):
    d=f"/kaggle/working/{gse}"; os.makedirs(d,exist_ok=True)
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{gse}_RAW.tar"
    with S.get(url,stream=True,timeout=1200) as r:
        tf=tarfile.open(fileobj=io.BytesIO(r.content)); tf.extractall(d,members=[m for m in tf.getmembers() if "raw_feature" not in m.name])
    fs=sorted(os.listdir(d)); print(gse,len(fs),"files:",fs[:40]); return d,fs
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
                    nm=re.sub(r"^"+re.escape(p),"",f); 
                    if nm.startswith("genes"): nm=nm.replace("genes","features")
                    src=os.path.join(d,f); dst=os.path.join(sd,nm if nm.endswith(".gz") else nm+".gz")
                    if f.endswith(".gz"): os.replace(src,dst)
                    else: open(dst,"wb").write(gzip.compress(open(src,"rb").read()))
            ff=os.path.join(sd,"features.tsv.gz"); L=gzip.open(ff,"rt").readline().split("\t")
            if len(L)<3:   # old 2-column genes file -> add type column
                rows=[l.rstrip("\n")+"\tGene Expression\n" for l in gzip.open(ff,"rt")]; gzip.open(ff,"wt").writelines(rows)
            a=sc.read_10x_mtx(sd); a.var_names_make_unique(); a.obs["sample"]=p[:10]; ads.append(a)
    if not ads:
        for f in [f for f in fs if re.search(r"\.(csv|tsv|txt)(\.gz)?$",f)]:
            df=pd.read_csv(os.path.join(d,f),sep=None,engine="python",index_col=0)
            if df.shape[0]<df.shape[1]: df=df.T
            a=sc.AnnData(sp.csr_matrix(df.T.values.astype(float)) if df.index.str.match(r"^[A-Z0-9\-\.]+$").mean()>0.5 else sp.csr_matrix(df.values.astype(float)))
            a.obs_names=df.columns if df.index.str.match(r"^[A-Z0-9\-\.]+$").mean()>0.5 else df.index
            a.var_names=df.index if df.index.str.match(r"^[A-Z0-9\-\.]+$").mean()>0.5 else df.columns
            a.obs["sample"]=f[:10]; ads.append(a)
    A=sc.concat(ads,join="inner",index_unique="-"); A.obs["gse"]=gse; print(gse,A.shape); return A
def analyse(A,gse):
    sc.pp.filter_cells(A,min_genes=300); A.layers["counts"]=A.X.copy()
    sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key="sample" if A.obs["sample"].nunique()>1 else None)
    sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A); sc.tl.leiden(A,resolution=1.0,key_added="cl")
    g=[x for x in GENES if x in A.var_names]; C=A[:,g].layers["counts"]; C=C.toarray() if sp.issparse(C) else C
    det=pd.DataFrame(C>0,columns=g,index=A.obs_names); det["cl"]=A.obs.cl.values
    frac=det.groupby("cl").mean().round(3); frac["n"]=det.groupby("cl").size()
    # neuron vs non-neuron call per cluster by marker fractions
    neu_m=[x for x in ["SCN10A","SCN9A","NEFH","PRDM12","CALCA"] if x in g]; glia_m=[x for x in ["APOE","FABP7","DCN","PTPRC"] if x in g]
    frac["neuronal"]=frac[neu_m].max(axis=1)>frac[glia_m].max(axis=1)
    noc_m=[x for x in ["SCN10A","CALCA","TAC1","TRPV1","PRDM12"] if x in g]
    frac["nociceptor"]=frac.neuronal&(frac[[x for x in ["SCN10A","PRDM12"] if x in g]].mean(axis=1)>0.3)
    print(f"\n==== {gse}: {A.n_obs} nuclei, {A.obs['sample'].nunique()} samples"); print(frac.to_string())
    det["neuronal"]=det.cl.map(frac.neuronal); det["noc"]=det.cl.map(frac.nociceptor)
    out=[]
    for gene in [x for x in ["GLP1R","GIPR","GCGR","INS","SCN10A"] if x in g]:
        a=det.loc[det.neuronal,gene].sum(); b=det.neuronal.sum()-a; c_=det.loc[~det.neuronal,gene].sum(); d_=(~det.neuronal).sum()-c_
        o1,p1=stats.fisher_exact([[a,b],[c_,d_]]) if d_>0 else (np.nan,np.nan)
        e=det.loc[det.noc,gene].sum(); f_=det.noc.sum()-e; h=det.loc[det.neuronal&~det.noc,gene].sum(); k=(det.neuronal&~det.noc).sum()-h
        o2,p2=stats.fisher_exact([[e,f_],[h,k]])
        top=frac[frac.neuronal][gene].idxmax() if frac.neuronal.any() else None
        out.append(dict(gse=gse,gene=gene,frac_neuron=a/max(a+b,1),frac_nonneuron=c_/max(c_+d_,1),OR_neuron=o1,p_neuron=p1,
                        frac_noc=e/max(e+f_,1),frac_otherneuron=h/max(h+k,1),OR_noc=o2,p_noc=p2,top_cluster=top,top_frac=frac.loc[top,gene] if top is not None else np.nan))
    O=pd.DataFrame(out); print(O.round(4).to_string()); frac.to_csv(f"{gse}_cluster_fractions.csv"); return O
res=[]
for gse in ["GSE168243","GSE201586","GSE310000"]:
    try:
        d,fs=get(gse); A=load(d,fs,gse)
        if gse=="GSE201586":   # human samples only
            pass
        res.append(analyse(A,gse))
    except Exception as e: print(gse,"FAILED:",repr(e)[:400])
    os.system(f"rm -rf /kaggle/working/{gse}")
if res: pd.concat(res).to_csv("h5_receptor_expression.csv",index=False)
