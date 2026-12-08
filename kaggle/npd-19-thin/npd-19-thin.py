# NPD-19: depth-matched positive control. Human islet nuclei (GSE202491, adult beta and alpha cells) binomially thinned to
# the median UMI depth of DRG neurons in each DRG dataset (npd-18), then GLP1R/GIPR/GCGR detection (>=1 UMI) recomputed.
# Answers: at DRG sequencing depth, how often would GLP1R be seen in a cell type known to express it?
import subprocess, sys
subprocess.run([sys.executable,"-m","pip","install","-q","scanpy"],check=False)
import os, gzip, shutil, requests, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
S=requests.Session(); S.headers["User-Agent"]="academic-research/0.1"
def h5(url,name):
    f=f"/kaggle/working/{name}.h5ad.gz"
    with S.get(url,stream=True,timeout=3600) as r:
        r.raise_for_status(); shutil.copyfileobj(r.raw,open(f,"wb"),length=1<<22)
    with gzip.open(f,"rb") as fi, open(f[:-3],"wb") as fo: shutil.copyfileobj(fi,fo,length=1<<22)
    os.remove(f); return f[:-3]
lab=sc.read_h5ad(h5("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202491/suppl/GSE202491_final_cluster.h5ad.gz","lab"),backed="r")
L=lab.obs[["anno","anno1"]].copy(); del lab
M=sc.read_h5ad(h5("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202491/suppl/GSE202491_raw.h5ad.gz","raw"))
M=M[M.obs_names.intersection(L.index)].copy(); M.obs["anno"]=L.loc[M.obs_names,"anno"].astype(str).values
X=M.X.tocsr() if sp.issparse(M.X) else sp.csr_matrix(M.X); tot=np.asarray(X.sum(1)).ravel()
genes=["GLP1R","GIPR","GCGR","ALB","SFTPC","INS"]; gi=[list(M.var_names).index(g) for g in genes]
DEPTH={"GSE310000":2063,"GSE201586":3491,"GSE168243":3923,"native":None}
rng=np.random.default_rng(20261203); rows=[]
for ct in ["beta","alpha","SC_beta"]:
    m=(M.obs.anno==ct).values; Xc=X[m][:,gi].toarray(); tc=tot[m]
    for ds,dep in DEPTH.items():
        for rep in range(20 if dep else 1):
            if dep: p=np.minimum(1.0,dep/np.maximum(tc,1)); Y=rng.binomial(Xc.astype(np.int64),p[:,None])
            else: Y=Xc
            for j,g in enumerate(genes):
                rows.append(dict(cell_type=ct,depth_of=ds,target_umi=dep if dep else float(np.median(tc)),rep=rep,gene=g,n=int(m.sum()),frac=float((Y[:,j]>=1).mean())))
R=pd.DataFrame(rows); A=R.groupby(["cell_type","depth_of","target_umi","gene","n"]).frac.agg(["mean","min","max"]).reset_index()
A.to_csv("islet_thinned_detection.csv",index=False); pd.set_option("display.width",200)
print(A.assign(pct=lambda d:(100*d["mean"]).round(2)).pivot_table(index=["cell_type","gene"],columns="depth_of",values="pct").to_string())
[os.remove(f"/kaggle/working/{n}.h5ad") for n in ["lab","raw"] if os.path.exists(f"/kaggle/working/{n}.h5ad")]
print("median UMI per nucleus by type:",{ct:float(np.median(tot[(M.obs.anno==ct).values])) for ct in ["beta","alpha","SC_beta"]})
