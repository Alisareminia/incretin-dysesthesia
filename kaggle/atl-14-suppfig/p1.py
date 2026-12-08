# ======================================================================= Supplemental Figure S1: harmonized DRG neuron atlas
NULLG="ALB APOA1 APOC3 FGA FGB SERPINC1 CYP2E1 HP AHSG SFTPC SFTPB SFTPA1 SFTPA2 MYH6 MYH7 NPPA NPPB MYL7 ACTA1 MYH1 MYH2 CKM MYLPF INS GCG PRSS1 CPA1 CELA3A CTRB1 PNLIP TG TPO PRL GH1 LHB UMOD SLC34A1 NPHS1 NPHS2 GKN1 GKN2 LIPF PGA3 PRM1 PRM2 STATH HTN3 CSN2 LALBA KLK3".split()
ROWS=[("Harmonized human Jung_2023","Human, GSE201586","snRNA-seq; also in main analysis","human"),
      ("Harmonized human Nguyen_2021","Human, GSE168243","snRNA-seq; also in main analysis","human"),
      ("Harmonized human Tavares-Ferreira_2022","Human, spatial","Visium barcodes; new","human"),
      ("Harmonized C. Macaque DRG","Cynomolgus macaque","snRNA-seq","macaque"),
      ("Harmonized R. Macaque DRG","Rhesus macaque","SMRT-seq / STRT-seq","macaque"),
      ("Harmonized Mouse DRG","Mouse","17 studies","mouse"),
      ("Harmonized Guinea pig DRG","Guinea pig","snRNA-seq","guinea pig"),
      ("Harmonized Rat DRG","Rat","GEXSCOPE","mouse")]
def figS1():
    C=pd.read_csv(find("atlas_calls.csv"),keep_default_na=False,na_values=[""]); E=pd.read_csv(find("atlas_enrichment.csv"),keep_default_na=False,na_values=["","nan","NaN"]); PS=rd("atlas_persample_nociceptor.csv")
    cc=C[C.level=="compartment"]
    # null genes used per dataset (same rule as atl-05: drop null genes detected in >10% of any compartment)
    used={ds:[g for g in NULLG if g in set(t.gene) and t[t.gene==g].raw.max()<=0.10] for ds,t in cc[cc.cls=="null"].groupby("dataset")}
    H=160; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H); nR=len(ROWS); yy=np.arange(nR)
    # ---------------- a composition
    letter(fig,"a",0,0,"Atlas neurons by dataset and compartment")
    ax=ax_mm(fig,33,9,30,58); CMP=[("nociceptor",RED),("other neuron",BLUE),("TRPM8 neuron",GOLD)]
    for i,(ds,lab,sub,_) in enumerate(ROWS):
        t=cc[(cc.dataset==ds)&(cc.gene=="GLP1R")].set_index("group").n; tot=t.sum(); x0=0
        for cmp,col in CMP:
            v=t.get(cmp,0)/tot*100; ax.barh(i,v,left=x0,height=0.62,color=col,alpha=0.85 if cmp=="nociceptor" else 0.6,lw=0); x0+=v
        ax.text(105,i,fmt(tot),va="center",ha="left",fontsize=5.0,color=INK2)
        if "spatial" in lab: ax.add_patch(Rectangle((-0.8,i-0.40),101.6,0.80,fill=False,ec=INK,lw=0.6,ls=(0,(2,1.2)),clip_on=False))
    ax.set_yticks(yy); ax.set_yticklabels([]); ax.set_ylim(nR-0.5,-0.5); ax.set_xlim(0,100); ax.set_xticks([0,50,100]); ax.set_xlabel("Neurons (%)")
    for i,(ds,lab,sub,_) in enumerate(ROWS):
        ax.text(-3,i-0.13,lab,ha="right",va="center",fontsize=5.4,fontweight="bold" if i<3 else "normal",color=INK,transform=ax.transData,clip_on=False)
        ax.text(-3,i+0.25,sub,ha="right",va="center",fontsize=4.5,color=INK2,clip_on=False)
    ax.text(105,-0.8,"n",fontsize=5,color=INK2,ha="left",clip_on=False)
    ax.legend(handles=[Rectangle((0,0),1,1,fc=c,alpha=0.85 if k=="nociceptor" else 0.6) for k,c in CMP],labels=["Nociceptor","Other neuron","TRPM8 neuron"],
              loc="upper left",bbox_to_anchor=(-0.95,-0.13),ncol=3,handlelength=0.9,columnspacing=0.8,fontsize=5)
    ax.axhline(2.5,color=MUTED,lw=0.4,ls=":",xmin=-1.1,clip_on=False)
    # ---------------- b detection in nociceptors
    letter(fig,"b",74,0,"Detection in nociceptors against the off-target panel")
    W=24; gap=3.6
    for j,g in enumerate(T4):
        a2=ax_mm(fig,79+j*(W+gap),9,W,58)
        for i,(ds,lab,sub,_) in enumerate(ROWS):
            t=cc[(cc.dataset==ds)&(cc.group=="nociceptor")].set_index("gene")
            nv=100*t.loc[[x for x in used[ds] if x in t.index],"adj"].values
            a2.scatter(np.sqrt(nv),i+RNG.uniform(-0.22,0.22,len(nv)),s=1.6,c=GREY,lw=0,zorder=2)
            p95=100*t.null_p95.iloc[0]; a2.plot([np.sqrt(p95)]*2,[i-0.34,i+0.34],color=INK,lw=0.9,zorder=3)
            r=t.loc[g]; v=100*r.adj; call=bool(r.call)
            a2.scatter([np.sqrt(v)],[i],s=13,marker="o",fc=RC[g] if call else "white",ec=RC[g],lw=0.8,zorder=4)
            a2.text(0.985,1-(i+0.5)/nR,f"{int(r.det)}/{fmt(r.n)}",transform=a2.transAxes,fontsize=4.3,va="center",ha="right",color=RC[g] if call else INK2,bbox=dict(fc="white",ec="none",pad=0.4),zorder=6)
        tk=[0,0.5,2,5,10]; a2.set_xticks(np.sqrt(tk)); a2.set_xticklabels([f"{x:g}" for x in tk]); a2.set_xlim(0,np.sqrt(19))
        a2.set_ylim(nR-0.5,-0.5); a2.set_yticks(yy); a2.set_yticklabels([]); a2.axhline(2.5,color=MUTED,lw=0.4,ls=":")
        a2.grid(axis="x",color=GRID,lw=0.45); a2.set_axisbelow(True)
        a2.set_title(g,color=RC[g],fontstyle="italic",loc="center",fontsize=6.4)
        if j==1: a2.set_xlabel("Depth-adjusted detection (%, square-root scale)",x=1.07)
    hs_=[Line2D([],[],marker="o",ls="",mfc=INK2,mec=INK2,ms=3.5),Line2D([],[],marker="o",ls="",mfc="white",mec=INK2,ms=3.5),
         Line2D([],[],marker="|",ls="",color=INK,ms=5,mew=0.9),Line2D([],[],marker="o",ls="",color=GREY,ms=1.8)]
    fig.legend(handles=hs_,labels=["Called (above threshold and \u226510 detecting cells)","Not called","Threshold: 95th percentile of off-target genes","Off-target genes"],
               loc="upper left",bbox_to_anchor=(79*MM/fig.get_figwidth(),1-74*MM/fig.get_figheight()),ncol=2,handletextpad=0.3,columnspacing=1.2,fontsize=4.9)
    # ---------------- c enrichment
    letter(fig,"c",0,86,"Nociceptor enrichment versus other neurons")
    for j,g in enumerate(T4):
        a3=ax_mm(fig,33+j*(26+3.5),95,26,52)
        for i,(ds,lab,sub,_) in enumerate(ROWS):
            t=E[E.dataset==ds].set_index("gene"); nv=t.loc[[x for x in used[ds] if x in t.index],"OR"].dropna().values
            a3.scatter(np.log10(np.clip(nv,0.01,100)),i+RNG.uniform(-0.22,0.22,len(nv)),s=1.6,c=GREY,lw=0,zorder=2)
            p=t.null_or_p95.iloc[0]
            if np.isfinite(p): a3.plot([np.log10(p)]*2,[i-0.34,i+0.34],color=INK,lw=0.9,zorder=3)
            o=t.loc[g,"OR"]; en=bool(t.loc[g,"enriched"])
            if np.isfinite(o): a3.scatter([np.log10(np.clip(o,0.01,100))],[i],s=13,fc=RC[g] if en else "white",ec=RC[g],lw=0.8,zorder=4)
            else: a3.text(-1.9,i,"n.e.",fontsize=4.4,color=MUTED,va="center")
        a3.axvline(0,color=MUTED,lw=0.5,zorder=1); a3.set_xlim(-2,2); a3.set_xticks([-1,0,1]); a3.set_xticklabels(["0.1","1","10"]); a3.set_xticks([-2,2],minor=True)
        a3.set_ylim(nR-0.5,-0.5); a3.set_yticks(yy); a3.set_yticklabels([lab for _,lab,_,_ in ROWS] if j==0 else [],fontsize=5); a3.axhline(2.5,color=MUTED,lw=0.4,ls=":")
        a3.grid(axis="x",color=GRID,lw=0.45); a3.set_axisbelow(True); a3.set_title(g,color=RC[g],fontstyle="italic",loc="center",fontsize=6.4)
        if j==1: a3.set_xlabel("Odds ratio, nociceptor vs other neuron (depth-adjusted)",x=1.08)
    # ---------------- d per-sample GCGR / GLP1R, human
    letter(fig,"d",150,86,"Human samples")
    a4=ax_mm(fig,158,97,23,50)
    hs=[("Harmonized human Jung_2023","GSE201586"),("Harmonized human Nguyen_2021","GSE168243"),("Harmonized human Tavares-Ferreira_2022","Spatial")]
    k=0; yl=[]; ylab=[]
    for ds,nm in hs:
        t=PS[(PS.dataset==ds)]
        for smp,u in t.groupby("sample",sort=False):
            gc=u[u.gene=="GCGR"].iloc[0]; gl=u[u.gene=="GLP1R"].iloc[0]
            a4.plot([np.sqrt(100*gc.null_p95)]*2,[k-0.38,k+0.38],color=INK,lw=0.8,zorder=3)
            a4.scatter([np.sqrt(100*gl.adj)],[k],s=8,marker="D",fc="white" if not gl.above else RC["GLP1R"],ec=RC["GLP1R"],lw=0.6,zorder=4)
            a4.scatter([np.sqrt(100*gc.adj)],[k],s=9,fc=RC["GCGR"] if gc.above else "white",ec=RC["GCGR"],lw=0.7,zorder=5)
            ylab.append(f"{int(gc.n)}"); k+=1
        a4.axhline(k-0.5,color=MUTED,lw=0.4,ls=":"); yl.append((k,nm))
    st=0
    for kk,nm in yl: a4.text(np.sqrt(22),(st+kk-1)/2,nm,rotation=270,va="center",ha="center",fontsize=4.8,color=INK2,clip_on=False); st=kk
    a4.set_ylim(k-0.5,-0.5); a4.set_yticks(range(k)); a4.set_yticklabels(ylab,fontsize=4.3); a4.set_ylabel("Nociceptors per sample",fontsize=5.2,labelpad=1)
    tk=[0,1,5,15]; a4.set_xticks(np.sqrt(tk)); a4.set_xticklabels([f"{x:g}" for x in tk]); a4.set_xlim(0,np.sqrt(20)); a4.set_xlabel("Detection (%)")
    a4.grid(axis="x",color=GRID,lw=0.45); a4.set_axisbelow(True)
    a4.legend(handles=[Line2D([],[],marker="o",ls="",mfc=RC["GCGR"],mec=RC["GCGR"],ms=3.2),Line2D([],[],marker="D",ls="",mfc="white",mec=RC["GLP1R"],ms=2.8)],
              labels=["GCGR","GLP1R"],loc="lower center",bbox_to_anchor=(0.45,1.0),ncol=2,handletextpad=0.1,columnspacing=0.6,fontsize=5,prop={"style":"italic","size":5})
    save(fig,"FigS1")
figS1()
