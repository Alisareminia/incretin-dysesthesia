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
