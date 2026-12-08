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
