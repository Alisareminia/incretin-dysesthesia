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
