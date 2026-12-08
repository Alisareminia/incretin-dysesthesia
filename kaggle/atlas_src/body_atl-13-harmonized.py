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
