# ATL-06: is mouse Glp1r capturable in droplet data? Mouse hindbrain incl. area postrema/NTS (GSE168737, snRNA-seq) and
# mouse islets (GSE313095 ZT2 multiome GEX). Cells clustered; the atlas rule is applied per cluster in atl-05.
def mouse_clusters(A,name):
    df=panel_frame(A.X,A.var_names,A.obs_names)
    A.layers["counts"]=A.X.copy(); sc.pp.normalize_total(A,target_sum=1e4); sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key="sample" if A.obs["sample"].nunique()>1 else None)
    sc.pp.pca(A,n_comps=30); sc.pp.neighbors(A); sc.tl.leiden(A,resolution=1.0,key_added="cl")
    M=pd.DataFrame({"compartment":"all cells","subtype":"cl"+A.obs.cl.astype(str).values,"sample":A.obs["sample"].values},index=A.obs_names)
    save(df,name,M)
try:
    d=f"{W}/hb"; os.makedirs(d,exist_ok=True); ads=[]
    for f in ["GSM5163373_nts-adlib1.h5","GSM5163374_nts-adlib2.h5","GSM5163375_nts-fast1.h5","GSM5163376_nts-fast2.h5"]:
        gsm=f.split("_")[0]; p=fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{f}",f"{d}/{f}")
        a=sc.read_10x_h5(p); a.var_names_make_unique(); a.obs["sample"]=gsm; sc.pp.filter_cells(a,min_genes=300); ads.append(a)
    A=sc.concat(ads,join="inner",index_unique="-"); print("hindbrain",A.shape); mouse_clusters(A,"GSE168737 mouse hindbrain"); shutil.rmtree(d,ignore_errors=True)
except Exception as e: print("HINDBRAIN FAILED",repr(e)[:800])
try:
    f="GSM9360824_ZT2_filtered_feature_bc_matrix.h5"; p=fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9360nnn/GSM9360824/suppl/{f}",f"{W}/{f}")
    A=sc.read_10x_h5(p,gex_only=True); A.var_names_make_unique(); A.obs["sample"]="ZT2"; sc.pp.filter_cells(A,min_genes=300); print("islet",A.shape)
    mouse_clusters(A,"GSE313095 mouse islet"); os.remove(p)
except Exception as e: print("MOUSE ISLET FAILED",repr(e)[:800])
