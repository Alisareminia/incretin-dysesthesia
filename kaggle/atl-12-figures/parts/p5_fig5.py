
# ======================================================================= Figure 5: robustness of positive calls
from scipy.cluster.hierarchy import linkage, leaves_list
def fig5():
    P=rd("f5_persample.csv"); PS=rd("f5_persample_subclusters.csv"); R=rd("f5_criteria.csv"); MK=rd("f5_subtype_markers.csv"); SC=rd("f5_subtype_calls.csv")
    H=150; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    # ---------------- a per-sample
    letter(fig,"a",0,0,"Per-sample detection of the strongest calls")
    ax=ax_mm(fig,14,9,74,36)
    calls=[("GIPR","GSE190442 human spinal cord","non-neuronal","GIPR\ncord\nnon-neuronal"),("GIPR","GSE190442 human spinal cord","dorsal-horn neuron","GIPR\ncord\ndorsal horn"),
           ("GCGR","GSE201585 Jung macaque DRG","nociceptor","GCGR\nmacaque DRG\nnociceptor"),("GCGR","GSE310000 human DRG","nociceptor","GCGR\nDRG 310000\nnociceptor"),
           ("GCGR","GSE168243 human DRG","nociceptor","GCGR\nDRG 168243\nnociceptor")]
    lab=[]
    for i,(g,ds,cp,l) in enumerate(calls):
        t=P[(P.gene==g)&(P.dataset==ds)&(P.compartment==cp)].reset_index(drop=True)
        ax.axvspan(i-0.45,i+0.45,color=PAPER,lw=0,zorder=0)
        xs=i+(np.linspace(-0.3,0.3,len(t)) if len(t)>1 else np.zeros(1))
        for x,r in zip(xs,t.itertuples()):
            ax.plot([x-0.05,x+0.05],[100*r.p95]*2,color=INK2,lw=0.8,zorder=2); ax.plot([x,x],[100*r.p95,100*r.adj],color=RC[g],lw=0.5,alpha=0.5,zorder=2)
            ax.scatter([x],[100*r.adj],s=5+np.sqrt(r.n)*0.35,facecolor=RC[g] if r.above else "white",edgecolor=RC[g],lw=0.7,zorder=3)
        lab.append(l+f"\n{int(t.above.sum())}/{len(t)} above")
    ax.set_xticks(range(len(calls))); ax.set_xticklabels(lab,fontsize=4.8,linespacing=1.05); ax.tick_params(axis="x",length=0)
    ax.set_ylabel("Detected per sample (%)"); ax.set_ylim(-1,34); ax.set_xlim(-0.55,len(calls)-0.45); ax.grid(axis="y",color=GRID,lw=0.45); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=INK2,mec=INK2,ms=3.3,label="above its own threshold"),Line2D([],[],marker="o",ls="",mfc="white",mec=INK2,ms=3.3,label="below"),
                       Line2D([],[],marker="_",ls="",color=INK2,ms=5,mew=0.8,label="sample threshold")],loc="upper right",fontsize=4.8,handletextpad=0.3)
    # ---------------- macaque subclusters: shared column order for b and c
    mk=MK[MK.dataset=="GSE201585 Jung macaque DRG"].set_index("ncl")
    MARK=["SCN10A","PRDM12","TRPV1","TRPA1","CALCA","TAC1","NTRK1","SST","OSMR","NPPB","TRPM8","PIEZO2","NTRK2","NTRK3","PVALB","NEFH","TH","P2RX3"]
    MARK=[g for g in MARK if g in mk.columns and mk[g].notna().all()]
    Z=mk[MARK].fillna(0).values; order=[mk.index[i] for i in leaves_list(linkage(Z,"average",metric="correlation"))]
    nc=len(order); X0,W=100,80
    letter(fig,"b",92,0,"Macaque GCGR by library and neuronal subcluster")
    mq=PS[(PS.dataset.str.contains("macaque"))&(PS.gene=="GCGR")]
    libs=sorted(mq["sample"].unique()); hb=ax_mm(fig,X0,12,W,30)
    M=np.full((len(libs),nc),np.nan)
    for i,lb in enumerate(libs):
        for j,c in enumerate(order):
            r=mq[(mq["sample"]==lb)&(mq.ncl==c)]
            if len(r) and r.n.sum()>=8: M[i,j]=100*r.det.sum()/r.n.sum()
    cm=mpl.colors.LinearSegmentedColormap.from_list("tl",["#ffffff","#cfe9e4","#5fb8aa",TEAL,"#00473f"])
    hb.add_patch(Rectangle((-0.5,-0.5),nc,len(libs),fc="#f1eee8",hatch="////",ec="#ddd7cb",lw=0,zorder=-1))
    im=hb.imshow(np.ma.masked_invalid(M),cmap=cm,vmin=0,vmax=100,aspect="auto",interpolation="nearest",zorder=1)
    for i in range(len(libs)+1): hb.axhline(i-0.5,color="white",lw=0.6)
    for j in range(nc+1): hb.axvline(j-0.5,color="white",lw=0.6)
    hb.set_yticks(range(len(libs))); hb.set_yticklabels([l.replace("GSM6068","…") for l in libs],fontsize=4.8); hb.set_xticks([]); hb.tick_params(length=0)
    for s in hb.spines.values(): s.set_visible(False)
    allp=mq.groupby("sample").agg(n=("n","sum"),det=("det","sum"))
    for i,lb in enumerate(libs):
        v=100*allp.det[lb]/allp.n[lb]; hb.text(nc-0.2,i,f"{v:.1f}%",fontsize=4.7,va="center",ha="left",color=TEAL if v>5 else INK2,fontweight="bold" if v>5 else "normal")
    hb.text(nc-0.2,-0.9,"all neurons",fontsize=4.5,ha="left",va="bottom",color=INK2); hb.set_xlim(-0.5,nc-0.5)
    hb.set_ylabel("Library (GSM6068…)",fontsize=5.2)
    j7=order.index("n7") if "n7" in order else None
    cax=ax_mm(fig,X0,4.5,22,1.8); cb=fig.colorbar(im,cax=cax,orientation="horizontal"); cb.set_ticks([0,50,100]); cb.ax.tick_params(labelsize=4.5,length=1.2,pad=0.8)
    cb.outline.set_linewidth(0.3); bg.text(X0+23.5,5.4,"% of neurons with GCGR   (hatched: <8 neurons of that subcluster in the library)",fontsize=4.5,va="center",color=INK2)
    # ---------------- c subtype identity (same columns)
    letter(fig,"c",92,48,"Identity of macaque neuronal subclusters")
    dp=ax_mm(fig,X0,57,W,74)
    rows=MARK+["","GLP1R","GIPR","GCGR"]; ny=len(rows)
    for j,c in enumerate(order):
        for i,g in enumerate(rows):
            if g=="": continue
            if g in T4:
                r=SC[(SC.dataset=="GSE201585 Jung macaque DRG")&(SC.group==c)&(SC.gene==g)]
                if not len(r): continue
                r=r.iloc[0]; v=r.adj; col=RC[g]; s=4+90*np.sqrt(min(v,0.6)/0.6)
                dp.scatter([j],[i],s=s,color=col,alpha=0.9,edgecolor=INK if r.call else "none",lw=0.6,zorder=3)
            else:
                v=mk.loc[c,g]; dp.scatter([j],[i],s=2+38*v,color=mpl.cm.Greys(0.25+0.65*v),lw=0,zorder=3)
    dp.set_xlim(-0.5,nc-0.5); dp.set_ylim(ny-0.5,-0.5)
    dp.set_yticks([i for i,g in enumerate(rows) if g]); dp.set_yticklabels([g for g in rows if g],fontsize=4.8,style="italic"); dp.tick_params(length=0)
    dp.set_xticks(range(nc)); dp.set_xticklabels([f"{c}\n{int(mk.loc[c,'n'])}" for c in order],fontsize=4.2,linespacing=1.0)
    for s in dp.spines.values(): s.set_visible(False)
    dp.axhline(len(MARK),color="#cfc8ba",lw=0.5)
    for j in range(nc):
        if j%2==0: dp.axvspan(j-0.5,j+0.5,color=PAPER,lw=0,zorder=0)
    if j7 is not None:
        for a_ in (hb,dp): a_.add_patch(Rectangle((j7-0.5,-0.5),1,(len(libs) if a_ is hb else ny),fill=False,ec=RED,lw=0.9,zorder=6))
        bg.text(X0+(j7+0.5)/nc*W+1.2,54.2,f"{order[j7]}: SST+ OSMR+ TRPA1+ itch-type subcluster; GCGR in 165 of 311 neurons",fontsize=4.8,color=RED,va="center",ha="left" if j7<nc/2 else "right")
    bg.text(X0+W/2,H-9.5,"Subcluster and number of neurons",fontsize=5.2,ha="center",color=INK2)
    bg.text(X0+W+0.8,57+(len(MARK)+2.5)/ny*74,"detection\n(outline:\ncalled)",fontsize=4.4,color=INK2,va="center")
    bg.text(X0+W+0.8,57+(len(MARK)/2)/ny*74,"fraction\nexpressing\nmarker",fontsize=4.4,color=INK2,va="center")
    # ---------------- d ambient RNA
    letter(fig,"d",0,58,"Observed against ambient RNA (empty droplets)")
    ax=ax_mm(fig,40,68,46,24)
    rr=R.dropna(subset=["e2_exp"]); rr=rr[~rr.dataset.str.contains("no depth")].reset_index(drop=True)
    labs=[f"{r.gene} · {'macaque' if 'macaque' in r.dataset else 'DRG '+r.dataset.split(' ')[0][3:]} · {r.compartment}" for r in rr.itertuples()]
    yy=np.arange(len(rr))[::-1]
    for y,r in zip(yy,rr.itertuples()):
        ax.plot([r.e2_exp,r.e2_obs],[y,y],color="#d8d2c6",lw=2.2,solid_capstyle="round",zorder=1)
        ax.scatter([r.e2_exp],[y],s=22,color="white",edgecolor=XC,lw=0.8,zorder=2); ax.scatter([r.e2_obs],[y],s=24,color=RC[r.gene],edgecolor="white",lw=0.5,zorder=3)
        ax.text(max(r.e2_obs,r.e2_exp)*1.25,y,f"×{r.e2_obs/r.e2_exp:.2f}",fontsize=4.9,va="center",color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(labs,fontsize=4.9); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xscale("log"); ax.set_xlim(20,4000); ax.set_xticks([30,100,300,1000,3000]); ax.set_xticklabels(["30","100","300","1,000","3,000"]); ax.set_xlabel("Detecting cells",fontsize=5.4)
    ax.set_ylim(-0.6,len(rr)-0.4); clean(ax,left=False)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=INK2,mec="white",ms=3.6,label="observed"),Line2D([],[],marker="o",ls="",mfc="white",mec=XC,ms=3.4,label="expected from ambient RNA, worst case")],
              loc="lower left",bbox_to_anchor=(-0.75,1.0),ncol=2,fontsize=4.8,handletextpad=0.2)
    # ---------------- e clustering resolution
    letter(fig,"e",0,102,"Calls at three clustering resolutions")
    ax=ax_mm(fig,46,111,24,34)
    DC=rdall("deep_calls.csv"); DC=DC[~DC.dataset.str.contains("no depth")]; DC["res"]=DC.tag.str.replace("res","")
    hit=DC[DC.call&DC.gene.isin(["GIPR","GCGR","CALCR"])][["dataset","group","gene"]].drop_duplicates()
    hit=hit.sort_values(["gene","dataset","group"]).reset_index(drop=True)
    labs=[f"{r.gene} · {'macaque' if 'macaque' in r.dataset else 'DRG '+r.dataset.split(' ')[0][3:]} · {r.group}" for r in hit.itertuples()]
    yy=np.arange(len(hit))[::-1]; RES=["0.5","1.0","2.0"]
    for y,r in zip(yy,hit.itertuples()):
        k_=0
        for k,res in enumerate(RES):
            q=DC[(DC.dataset==r.dataset)&(DC.group==r.group)&(DC.gene==r.gene)&(DC.res==res)]
            if not len(q): ax.text(k,y,"·",ha="center",va="center",color=MUTED,fontsize=6); continue
            ok=bool(q.call.iloc[0]); k_+=ok
            ax.scatter([k],[y],s=22,color=RC[r.gene] if ok else "white",edgecolor=RC[r.gene] if ok else "#bdb6a8",lw=0.6,zorder=3)
    g=DC[DC.gene=="GLP1R"]; ax.text(-0.5,len(hit)+0.1,f"GLP1R: called in {int(g.call.sum())} of {len(g)} compartment × resolution tests",fontsize=4.9,color=RED,fontweight="bold",va="bottom")
    ax.set_yticks(yy); ax.set_yticklabels(labs,fontsize=4.7); ax.tick_params(length=0); ax.set_xticks([0,1,2]); ax.set_xticklabels(RES)
    ax.set_xlim(-0.5,2.5); ax.set_ylim(-0.6,len(hit)+0.9); ax.set_xlabel("Leiden resolution",fontsize=5.4)
    for s_ in ax.spines.values(): s_.set_visible(False)
    for j in range(3): ax.axvspan(j-0.4,j+0.4,color=PAPER,lw=0,zorder=0)
    save(fig,"Fig5")
