# ATL-07 (sensitivity, DEVIATIONS_ATLAS item 9): Jung non-human DRG series with Scrublet only, no depth-based cluster filter,
# so that clusters removed in atl-03 (probable nociceptors) are retained. Human GSE201586 omitted (no cluster removed there).
for gse,name in [("GSE201653","mouse DRG"),("GSE201585","macaque DRG"),("GSE201546","guinea pig DRG")]:
    try:
        A=load_h5_tar(gse)
        try:
            sc.pp.scrublet(A,batch_key="sample"); nd=int(A.obs.predicted_doublet.sum()); A=A[~A.obs.predicted_doublet.values].copy(); print(gse,"scrublet doublets removed",nd)
        except Exception as e: print(gse,"scrublet failed",repr(e)[:200])
        df=panel_frame(A.X,A.var_names,A.obs_names); M=leiden_compartments(A)
        print(gse,"cluster median depth:",df.total.groupby(M.subtype.values).median().round(0).to_dict())
        save(df,f"{gse} Jung {name} no depth filter",M); del A
    except Exception as e: print(gse,"FAILED",repr(e)[:800])
