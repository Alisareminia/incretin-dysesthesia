options(HTTPUserAgent=sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
repo<-"https://packagemanager.posit.co/cran/__linux__/noble/latest"
for(p in c("SeuratObject")) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos=repo)
suppressMessages({library(Matrix); library(SeuratObject)})
x<-readRDS("/kaggle/working/drg_neurons.Rds"); cat("class",class(x),"\n"); print(x); gc()
md<-x@meta.data; cat("meta columns:\n"); print(sapply(md,function(v) length(unique(v))))
for(cn in names(md)) if(length(unique(md[[cn]]))<=80) {cat("==",cn,"\n"); print(sort(table(md[[cn]]),decreasing=TRUE))}
a<-"RNA"; cat("assays",Assays(x),"using",a,"\n"); DefaultAssay(x)<-"RNA"; x[["integrated"]]<-NULL; gc(); A<-x[[a]]; cat("assay class",class(A),"\n")
ly<-tryCatch(Layers(A,search="counts"),error=function(e) "counts"); cat("count layers",length(ly),"\n")
cnt<-if(length(ly)<=1) GetAssayData(A,layer="counts") else do.call(cbind,lapply(ly,function(l) LayerData(A,layer=l))); rm(x); gc()
cnt<-cnt[,rownames(md)]; cat("counts dim",dim(cnt),"; genes head",head(rownames(cnt),15),"\n")
cat("count value check (non-integer fraction of first 1e5 nonzeros):",mean(cnt@x[1:min(1e5,length(cnt@x))]%%1!=0),"\n")
tot<-Matrix::colSums(cnt); want<-toupper(c("GLP1R","GIPR","GCGR","CALCR","RAMP1","RAMP2","RAMP3","ALB","APOA1","APOC3","FGA","FGB","SERPINC1","CYP2E1","HP","AHSG","SFTPC","SFTPB","SFTPA1","SFTPA2","MYH6","MYH7","NPPA","NPPB","MYL7","ACTA1","MYH1","MYH2","CKM","MYLPF","INS","GCG","PRSS1","CPA1","CELA3A","CTRB1","PNLIP","TG","TPO","PRL","GH1","LHB","UMOD","SLC34A1","NPHS1","NPHS2","GKN1","GKN2","LIPF","PGA3","PRM1","PRM2","STATH","HTN3","CSN2","LALBA","KLK3","OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR","SCN10A","SCN9A","NEFH","PRDM12","CALCA","TAC1","TRPV1","PVALB","SNAP25","RBFOX3","APOE","FABP7","DCN","PTPRC","MPZ","SOX10","KRT14","KRT10","KRT5","COL1A1","PECAM1","VWF","PMEL","MLANA","ACTA2","RGS5","CD3E","LYZ","TPSAB1","Ins1","Ins2","Gh","Pga5","Cela3a","Cela3b","Sftpa1","Prm1","Prm2")); keep<-which(toupper(rownames(cnt)) %in% want)
sub<-as.matrix(t(cnt[keep,,drop=FALSE])); df<-data.frame(md,sub,check.names=FALSE); df$total<-tot
cat("panel genes found",length(keep),"\n"); write.csv(df,gzfile("/kaggle/working/harmonized_drg_neurons_raw.csv.gz"),row.names=TRUE)