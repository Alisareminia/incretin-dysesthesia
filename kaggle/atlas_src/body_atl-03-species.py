# ATL-03: same-lab, same-pipeline DRG series (Jung et al. 2023): human GSE201586, mouse GSE201653, macaque GSE201585,
# guinea pig GSE201546. Compartments by the npd-07 marker rule (case-insensitive markers).
for gse,name in [("GSE201653","mouse DRG"),("GSE201585","macaque DRG"),("GSE201546","guinea pig DRG"),("GSE201586","human DRG")]:
    try:
        A=load_h5_tar(gse)
        m=resolve(A.var_names); print(gse,"panel genes resolved",len(m),"of",len(PANEL),"| targets",[g for g in TARGETS if g in m],"| var head",list(A.var_names[:5]))
        # QC applied identically to all four species (DEVIATIONS_ATLAS item 6): Scrublet doublets removed per sample;
        # clusters whose median depth exceeds 5x the median of their class (neuronal/non-neuronal) are removed (item 7).
        try:
            sc.pp.scrublet(A,batch_key="sample"); nd=int(A.obs.predicted_doublet.sum()); A=A[~A.obs.predicted_doublet.values].copy(); print(gse,"scrublet doublets removed",nd)
        except Exception as e: print(gse,"scrublet failed",repr(e)[:200])
        df=panel_frame(A.X,A.var_names,A.obs_names); M=leiden_compartments(A)
        # DEVIATIONS_ATLAS item 7: depth filter is relative to the cluster's own class (neuronal vs non-neuronal),
        # because neuronal nuclei carry far more UMI than glia; a cluster is removed if its median depth > 5x its class median.
        cls=np.where(M.compartment.isin(["nociceptor","other neuron","TRPM8 neuron"]).values,"neuronal","non-neuronal")
        clsmed=df.total.groupby(cls).median(); cm=df.total.groupby(M.subtype.values).median()
        ccl=pd.Series(cls,index=df.index).groupby(M.subtype.values).agg(lambda x:x.mode().iloc[0])
        bad=[c for c in cm.index if cm[c]>5*clsmed[ccl[c]]]
        print(gse,"class medians",clsmed.to_dict(),"high-depth clusters removed",{c:(float(cm[c]),ccl[c]) for c in bad})
        keep=~M.subtype.isin(bad).values; df=df[keep]; M=M[keep]
        save(df,f"{gse} Jung {name}",M); del A
    except Exception as e: print(gse,"FAILED",repr(e)[:800])
