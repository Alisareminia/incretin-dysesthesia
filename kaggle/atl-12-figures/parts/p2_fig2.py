
# ======================================================================= Figure 2: human nociceptors
NEG=["ALB","SFTPC","MYH6","TG","PRL"]
GPCR=["OPRM1","OPRD1","OPRK1","CNR1","ADRA2A","ADRA2C","SSTR2","NPY2R","MRGPRX1","MRGPRD","HRH1","F2RL1","TACR1","P2RY1","CHRM2","CCKAR"]
def fig2():
    D=rd("f2_panel.csv"); T=rd("f2_islet_thinned.csv"); Hd=rd("f2_hidden.csv").set_index("dataset"); SC=rd("f5_subtype_calls.csv")
    SETS=[("GSE168243","GSE168243","snRNA-seq","nociceptors"),("GSE201586","GSE201586","snRNA-seq","nociceptors"),("GSE310000","GSE310000","snRNA-seq","nociceptors"),
          ("GSE249746 deep single-soma","GSE249746","single-soma","SCN10A/PRDM12-positive neurons")]
    FLOOR=0.01; H=146
    fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    # ---------------- a
    letter(fig,"a",0,0,"Nociceptor detection against off-target background and known receptors")
    ax=ax_mm(fig,24,8,86,50)
    for i,(ds,lab,kind,grp) in enumerate(SETS):
        y=len(SETS)-1-i; t=D[(D.dataset==ds)&(D.group==grp)].set_index("gene")
        neg=100*t.loc[[g for g in NEG if g in t.index],"frac1"]; pos=100*t.loc[[g for g in GPCR if g in t.index],"frac1"]
        ax.axhspan(y-0.48,y+0.48,color=PAPER if i%2==0 else "white",zorder=0,lw=0)
        nz=neg[neg>0]; ax.fill_betweenx([y-0.40,y+0.40],nz.min(),nz.max(),color="#e3ded3",lw=0,zorder=1)
        ax.plot([nz.min()]*2,[y-0.40,y+0.40],color="#cfc8ba",lw=0.4,zorder=1.1); ax.plot([nz.max()]*2,[y-0.40,y+0.40],color="#cfc8ba",lw=0.4,zorder=1.1)
        jy=np.linspace(-0.3,0.3,len(neg)); ax.scatter(np.where(neg.values>0,neg.values,FLOOR),y+jy,s=11,marker="x",color=XC,lw=0.65,zorder=2)
        jp=np.linspace(-0.22,0.22,len(pos)); RNG.shuffle(jp)
        ax.scatter(np.where(pos.values>0,pos.values,FLOOR),y+jp,s=8,color=BLUE,alpha=0.85,edgecolor="white",lw=0.3,zorder=3)
        if i==0:
            for g,dy in [("OPRD1",-0.62),("CNR1",-0.62),("MRGPRX1",-0.62)]:
                v=100*t.loc[g,"frac1"]; yy=y+jp[list(pos.index).index(g)]
                ax.annotate(g,xy=(v,yy),xytext=(v,y+0.78 if g!="CNR1" else y+0.62),fontsize=4.6,style="italic",color=BLUE,ha="center",
                            arrowprops=dict(arrowstyle="-",lw=0.3,color=BLUE,shrinkA=0,shrinkB=1.2))
        for g,c,dy,mk in [("GIPR",GOLD,-0.27,"D"),("GCGR",TEAL,0.27,"D")]:
            v=max(100*t.loc[g,"frac1"],FLOOR); ax.scatter([v],[y+dy],s=14,marker=mk,color=c,edgecolor="white",lw=0.5,zorder=5)
        v=100*t.loc["GLP1R","frac1"]; lo,hi=100*t.loc["GLP1R","lo1"],100*t.loc["GLP1R","hi1"]
        ax.plot([max(lo,FLOOR),hi],[y,y],color=RED,lw=1.3,solid_capstyle="round",zorder=5.5,alpha=0.55)
        ax.scatter([max(v,FLOOR)],[y],s=34,color=RED,edgecolor="white",lw=0.7,zorder=6)
        unit=("neurons","reads") if "soma" in ds else ("nuclei","UMI")
        tr=mpl.transforms.blended_transform_factory(ax.transAxes,ax.transData)
        ax.text(1.02,y+0.24,f"GLP1R {v:.2f}%",transform=tr,fontsize=5.0,color=RED,va="center",fontweight="bold")
        ax.text(1.02,y-0.02,f"{int(t['n'].iloc[0]):,} {unit[0]}",transform=tr,fontsize=4.8,color=INK,va="center")
        ax.text(1.02,y-0.26,f"{int(t['median_umi'].iloc[0]):,} {unit[1]}/cell",transform=tr,fontsize=4.6,color=INK2,va="center")
        ax.text(-0.02,y+0.12,lab,transform=tr,fontsize=5.8,ha="right",va="center",fontweight="bold"); ax.text(-0.02,y-0.18,kind,transform=tr,fontsize=5.0,ha="right",va="center",color=INK2)
    ax.set_yticks([]); ax.set_ylim(-0.55,len(SETS)-0.42)
    ax.set_xscale("log"); ax.set_xlim(0.007,120); ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0","0.1","1","10","100"])
    ax.set_xlabel("Nociceptors with ≥1 transcript (%, log scale)"); ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True); ax.spines["left"].set_visible(False)
    ax.axvline(0.0135,color="white",lw=2.5,zorder=0.5)
    ax.legend(handles=[Line2D([],[],marker="o",ls="-",color=RED,ms=4,mec="white",lw=1.1,alpha=1,label="GLP1R (95% CI)"),Line2D([],[],marker="D",ls="",color=GOLD,ms=3,label="GIPR"),
                       Line2D([],[],marker="D",ls="",color=TEAL,ms=3,label="GCGR"),Line2D([],[],marker="o",ls="",color=BLUE,ms=2.8,label="16 known DRG GPCRs"),
                       Line2D([],[],marker="x",ls="",color=XC,ms=3.6,label="off-target genes"),Rectangle((0,0),1,1,fc="#e3ded3",label="off-target range")],
              loc="upper center",bbox_to_anchor=(0.45,-0.16),ncol=6,fontsize=5.0,handletextpad=0.3,columnspacing=0.9)
    # ---------------- b islet positive control
    letter(fig,"b",124,0,"Positive control at DRG depth")
    ax=ax_mm(fig,138,9,42,38)
    depths=[("native","native"),("GSE168243","3,923"),("GSE201586","3,491"),("GSE310000","2,063")]; x=np.arange(len(depths))
    for ct,c,mk,lab in [("SC_beta","#F08A73","s","stem cell-derived β"),("beta",RED,"o","adult β"),("alpha",GREY,"^","adult α")]:
        q=T[(T.cell_type==ct)&(T.gene=="GLP1R")].set_index("depth_of")
        v=np.array([100*q.loc[d,"mean"] for d,_ in depths]); lo=np.array([100*q.loc[d,"min"] for d,_ in depths]); hi=np.array([100*q.loc[d,"max"] for d,_ in depths])
        ax.fill_between(x,lo,hi,color=c,alpha=0.22,lw=0); ax.plot(x,v,marker=mk,color=c,lw=1.0,ms=3.4,mec="white",mew=0.5,label=lab)
    dr=[100*D[(D.dataset==d)&(D.group=="nociceptors")&(D.gene=="GLP1R")]["frac1"].iloc[0] for d,_ in depths[1:]]
    al=[100*T[(T.cell_type=="beta")&(T.depth_of==d)&(T.gene=="ALB")]["mean"].iloc[0] for d,_ in depths[1:]]
    ax.scatter(x[1:],al,marker="x",s=12,color=XC,lw=0.6,zorder=4,label="ALB in thinned β cells")
    ax.scatter(x[1:],dr,marker="*",s=42,color=INK,edgecolor="white",lw=0.3,zorder=5,label="GLP1R in DRG nociceptors")
    for xi,b,d in zip(x[1:],[3.45,3.14,2.22],dr):
        ax.plot([xi-0.09]*2,[b*0.82,d*1.25],color=INK2,lw=0.4,ls=(0,(1.2,1.0)))
        ax.text(xi-0.13,np.sqrt(b*d),f"×{b/d:.0f}",fontsize=4.8,color=INK2,ha="right",va="center")
    ax.set_yscale("log"); ax.set_ylim(0.05,200); ax.set_yticks([0.1,1,10,100]); ax.set_yticklabels(["0.1","1","10","100"])
    ax.set_xticks(x); ax.set_xticklabels([l for _,l in depths],fontsize=5.4); ax.set_xlabel("Islet nuclei thinned to DRG depth (UMI per nucleus)",fontsize=5.4)
    ax.set_ylabel("GLP1R detected (%)"); clean(ax)
    ax.legend(loc="upper center",bbox_to_anchor=(0.45,-0.22),ncol=2,fontsize=4.8,handlelength=1.4,labelspacing=0.3,columnspacing=0.8)
    # ---------------- c depth-explained excess
    letter(fig,"c",0,78,"Nociceptor excess against depth")
    ax=ax_mm(fig,20,88,46,48)
    t=D[D.dataset=="GSE201586"].pivot_table(index="gene",columns="group",values="frac1")
    genes=["GCGR","GIPR","GLP1R","SFTPC","ALB","MYH6","PRL","TG"]; genes=[g for g in genes if g in t.index and t.loc[g,"other neurons"]>0 and t.loc[g,"nociceptors"]>0]
    r=(t.loc[genes,"nociceptors"]/t.loc[genes,"other neurons"]).values; yy=np.arange(len(genes))[::-1]
    off=[g for g in genes if g not in T4]; ro=r[[genes.index(g) for g in off]]
    ax.axvspan(ro.min(),ro.max(),color="#e3ded3",lw=0); ax.axvline(1,color=MUTED,lw=0.5,ls=(0,(2,2)))
    for yi,g,v in zip(yy,genes,r):
        c=RC.get(g,XC); ax.plot([1,v],[yi,yi],color=c,lw=1.0,alpha=0.7); ax.scatter([v],[yi],s=24 if g in T4 else 14,color=c,marker="o" if g in T4 else "x",lw=0.8 if g not in T4 else 0.5,edgecolor="white" if g in T4 else None,zorder=4)
        ax.text(v+0.8,yi,f"{v:.1f}",va="center",fontsize=4.9,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(genes,style="italic",fontsize=5.6); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xlim(0,27); ax.set_xlabel("Nociceptor / other-neuron detection ratio\n(GSE201586)",fontsize=5.6); clean(ax,left=False)
    ax.text((ro.min()+ro.max())/2,yy[0]+0.9,f"off-target\n{ro.min():.1f}–{ro.max():.1f}",ha="center",fontsize=4.6,color=XC,va="bottom")
    ax.set_ylim(-0.6,len(genes)+0.6)
    # ---------------- d largest undetected fraction
    letter(fig,"d",72,78,"How many nociceptors could hide GLP1R?")
    ax=ax_mm(fig,92,96,38,40)
    order=["GSE168243","GSE201586","GSE310000","pooled"]; yy=np.arange(len(order))[::-1]
    v=100*Hd.loc[order,"max_hidden"].values; q=100*Hd.loc[order,"capture_q"].values; u=v*q/100
    ax.barh(yy,100,color="#f1eee8",height=0.62,lw=0)
    ax.barh(yy,v,color=[RED if o!="pooled" else INK for o in order],height=0.62,alpha=0.9)
    for yi,vi,ui,qi in zip(yy,v,u,q):
        ax.text(vi+1.5,yi+0.08,f"{vi:.1f}%",va="center",fontsize=5.4,color=INK,fontweight="bold")
        ax.text(vi+1.5,yi-0.22,f"{ui:.2f} / {qi:.2f}",va="center",fontsize=4.5,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(order,fontsize=5.6); ax.set_xlim(0,100); ax.set_xticks([0,25,50,75,100])
    ax.set_xlabel("Largest fraction of nociceptors with β-cell-level\nGLP1R that could escape detection (%)",fontsize=5.4); clean(ax,left=False)
    ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    bg.text(80,85.5,r"$f_{\max} = u\,/\,q$",fontsize=7.5,ha="left",va="center",color=INK)
    bg.text(100,84.2,"u  upper 95% bound of nociceptor detection",fontsize=4.7,color=INK2,va="center")
    bg.text(100,87.4,"q  detection in β cells at the same depth",fontsize=4.7,color=INK2,va="center")
    bg.text(130.5,91.8,"u / q (%)",fontsize=4.5,color=INK2,ha="right")
    # ---------------- e neuronal subclusters
    letter(fig,"e",136,78,"Every neuronal subcluster")
    ax=ax_mm(fig,158,88,22,48)
    sets=[("GSE168243 human DRG","GSE168243"),("GSE201586 Jung human DRG","GSE201586"),("GSE310000 human DRG","GSE310000")]
    tot={};
    for i,(ds,lab) in enumerate(sets):
        for j,g in enumerate(["GLP1R","GIPR","GCGR"]):
            s=SC[(SC.dataset==ds)&(SC.gene==g)]; y=(len(sets)-1-i)*3.6+(2-j)*1.0
            r=np.clip(np.log2((s.adj+2e-4)/(s.null_p95+2e-4)),-6,3); jit=RNG.uniform(-0.28,0.28,len(s))
            ax.scatter(r,y+jit,s=np.sqrt(s.n)*0.55,color=RC[g],alpha=0.75,edgecolor=np.where(s.call,INK,"white"),lw=np.where(s.call,0.6,0.25),zorder=3)
            tot[g]=tot.get(g,[0,0]); tot[g][0]+=int(s.call.sum()); tot[g][1]+=len(s)
        ax.axhspan((len(sets)-1-i)*3.6-0.6,(len(sets)-1-i)*3.6+2.6,color=PAPER if i%2==0 else "white",lw=0,zorder=0)
        ax.text(-7.6,(len(sets)-1-i)*3.6+1.0,lab,fontsize=5.0,fontweight="bold",va="center",ha="right")
    ax.axvline(0,color=INK,lw=0.7); ax.text(0.15,10.6,"threshold",fontsize=4.5,va="bottom")
    ax.set_xlim(-6.6,3.2); ax.set_ylim(-0.9,10.6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("log$_2$(detection / threshold)",fontsize=5.4); ax.set_xticks([-6,-3,0,2]); ax.set_xticklabels(["≤−6","−3","0","2"])
    hl=[Line2D([],[],marker="o",ls="",color=RC[g],ms=3.4,label=f"{g}: {tot[g][0]} of {tot[g][1]} called") for g in ["GLP1R","GIPR","GCGR"]]
    ax.legend(handles=hl,loc="upper center",bbox_to_anchor=(0.1,-0.2),fontsize=4.8,handletextpad=0.2,labelspacing=0.3)
    save(fig,"Fig2")
