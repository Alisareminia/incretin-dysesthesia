
# ======================================================================= Figure 4: species and positive controls
def fig4():
    S=rd("f4_species_targets.csv"); SE=rd("f4_species_sens.csv"); C=rd("f4_controls.csv"); MH=rd("f4_hidden.csv"); P=rd("f3_map.csv")
    SP=["human","macaque","mouse","guinea pig"]; DSN={"human":"GSE201586 Jung human DRG","macaque":"GSE201585 Jung macaque DRG","mouse":"GSE201653 Jung mouse DRG","guinea pig":"GSE201546 Jung guinea pig DRG"}
    H=140; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    letter(fig,"a",0,0,"GLP1R in DRG nociceptors of four species, one pipeline")
    top,hh=13,40; yc=lambda i: top+(i+0.5)*hh/4
    # phylogeny ((human, macaque), (mouse, guinea pig))
    x0,x1,x2=2,8.5,12
    for a_,b_ in [(0,1),(2,3)]:
        bg.plot([x1,x1],[yc(a_),yc(b_)],color=INK2,lw=0.6); bg.plot([x1,x2],[yc(a_)]*2,color=INK2,lw=0.6); bg.plot([x1,x2],[yc(b_)]*2,color=INK2,lw=0.6)
    bg.plot([x0,x0],[(yc(0)+yc(1))/2,(yc(2)+yc(3))/2],color=INK2,lw=0.6)
    for a_,b_ in [(0,1),(2,3)]: bg.plot([x0,x1],[(yc(a_)+yc(b_))/2]*2,color=INK2,lw=0.6)
    bg.text(5.0,(yc(0)+yc(1))/2-1.0,"primates",fontsize=4.4,color=INK2,ha="center",va="bottom")
    bg.text(5.0,(yc(2)+yc(3))/2-1.0,"rodents",fontsize=4.4,color=INK2,ha="center",va="bottom")
    for i,sp in enumerate(SP):
        bg.add_patch(Circle((x2+1.4,yc(i)),1.1,fc=SPC[sp],ec="white",lw=0.3)); bg.text(x2+3.3,yc(i),sp,fontsize=6.0,fontweight="bold",va="center")
        if i%2==0: bg.add_patch(Rectangle((2,yc(i)-hh/8),179,hh/4,fc=PAPER,ec="none",zorder=-6))
    # a: detection vs threshold
    ax=ax_mm(fig,40,top,62,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for flt,dy,mk,fc in [("class-relative",0.14,"o",RED),("none",-0.14,"s","white")]:
            r=S[(S.species==sp)&(S["filter"]==flt)&(S.group=="nociceptor")&(S.gene=="GLP1R")]
            if not len(r): continue
            r=r.iloc[0]; thr=100*r.null_p95; v=max(100*r.adj,0.002)
            ax.plot([v,thr],[y+dy]*2,color="#e2d9cd",lw=2.6,solid_capstyle="round",zorder=1)
            ax.plot([thr]*2,[y+dy-0.11,y+dy+0.11],color=INK,lw=1.0,zorder=3)
            ax.scatter([v],[y+dy],marker=mk,s=20,facecolor=fc,edgecolor=RED,lw=0.8,zorder=4)
            ax.text(40,y+dy,f"{int(r.det)}/{int(r.n):,}",fontsize=4.7,va="center",ha="right",color=INK2)
    ax.set_xscale("log"); ax.set_xlim(0.0015,45); ax.set_ylim(-0.5,3.5); ax.set_yticks([])
    ax.set_xticks([0.002,0.01,0.1,1,10]); ax.set_xticklabels(["0","0.01","0.1","1","10"]); ax.set_xlabel("Depth-adjusted GLP1R detection (%, log)")
    ax.spines["left"].set_visible(False); ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True)
    ax.text(40,3.58,"detecting/nuclei",fontsize=4.5,ha="right",va="bottom",color=INK2)
    ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc=RED,mec=RED,ms=3.8,label="primary (depth filter)"),Line2D([],[],marker="s",ls="",mfc="white",mec=RED,ms=3.6,label="no depth filter"),
                       Line2D([],[],marker="|",ls="",color=INK,ms=6,mew=1.0,label="background threshold")],loc="upper center",bbox_to_anchor=(0.45,-0.2),ncol=3,fontsize=5.0,columnspacing=1.0,handletextpad=0.3)
    # b: reference GPCRs called
    letter(fig,"b",104,0,"Sensitivity"); ax=ax_mm(fig,110,top,24,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for flt,dy,al in [("class-relative",0.14,0.95),("none",-0.14,0.45)]:
            g=SE[(SE.species==sp)&(SE["filter"]==flt)]
            if not len(g): continue
            k,n=int(g.call.sum()),len(g)
            ax.barh(y+dy,n,height=0.24,color="white",edgecolor="#cfc8ba",lw=0.4); ax.barh(y+dy,k,height=0.24,color=SPC[sp],alpha=al,lw=0)
            ax.text(n+0.6,y+dy,f"{k}/{n}",va="center",fontsize=4.7,color=INK2)
    ax.set_xlim(0,21); ax.set_ylim(-0.5,3.5); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Known DRG GPCRs called\nin nociceptors",fontsize=5.6); ax.set_xticks([0,8,16])
    # c: largest undetected fraction
    letter(fig,"c",140,0,"Upper bound"); ax=ax_mm(fig,146,top,34,hh); ax.patch.set_alpha(0)
    for i,sp in enumerate(SP):
        y=3-i
        for suf,dy,mk,fc in [("",0.14,"o",SPC[sp]),(" no depth filter",-0.14,"s","white")]:
            r=MH[(MH.dataset==DSN[sp]+suf)&(MH.compartment=="nociceptor")]
            if not len(r): continue
            v=100*r.max_hidden_fraction.iloc[0]
            ax.plot([0.03,v],[y+dy]*2,color=SPC[sp],lw=1.0,alpha=0.6); ax.scatter([v],[y+dy],marker=mk,s=20,facecolor=fc,edgecolor=SPC[sp],lw=0.8,zorder=3)
            ax.text(v*1.8,y+dy,f"{v:.2g}%",va="center",fontsize=4.8,color=INK2)
    ax.set_xscale("log"); ax.set_xlim(0.03,200); ax.set_ylim(-0.5,3.5); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([0.1,1,10,100]); ax.set_xticklabels(["0.1","1","10","100"]); ax.set_xlabel("Nociceptors that could hide\nβ-cell-level GLP1R (%, log)",fontsize=5.6)
    ax.grid(axis="x",color=GRID,lw=0.45); ax.set_axisbelow(True)
    # d: mouse hindbrain clusters
    letter(fig,"d",0,72,"Positive control: Glp1r in mouse hindbrain clusters")
    ax=ax_mm(fig,14,82,100,40)
    hb=C[(C.dataset=="GSE168737 mouse hindbrain")&(C.level=="subtype")].copy(); hb=hb.sort_values("adj",ascending=False).reset_index(drop=True)
    xs=np.arange(len(hb))
    for x,r in hb.iterrows():
        c=RED if r.call else "#cfc8ba"
        ax.plot([x,x],[0,100*r.adj],color=c,lw=1.2,zorder=2); ax.scatter([x],[100*r.adj],s=6+np.sqrt(r.n)*1.2,color=c,edgecolor="white",lw=0.4,zorder=3)
        ax.plot([x-0.35,x+0.35],[100*r.null_p95]*2,color=INK,lw=0.9,zorder=4)
    ax.set_xticks(xs); ax.set_xticklabels([g.replace("cl","") for g in hb.group],fontsize=4.6); ax.set_xlabel("Hindbrain cluster (ordered by detection)",fontsize=5.6)
    ax.set_ylabel("Glp1r detected (%)"); ax.set_xlim(-0.8,len(hb)-0.2); clean(ax)
    top_=hb.iloc[0]; ax.annotate(f"{100*top_.adj:.1f}% of {int(top_.n)} nuclei\nthreshold {100*top_.null_p95:.2f}%",xy=(0.3,100*top_.adj),xytext=(2.2,100*top_.adj-1.2),fontsize=5.0,va="top",
                                arrowprops=dict(arrowstyle="-",lw=0.4,color=INK2))
    ax.text(len(hb)-1,100*hb.adj.max()*0.98,f"{int(hb.call.sum())} of {len(hb)} clusters called",fontsize=5.2,ha="right",va="top",color=RED,fontweight="bold")
    ax.legend(handles=[Line2D([],[],marker="o",ls="",color=RED,ms=3.5,label="called"),Line2D([],[],marker="o",ls="",color="#cfc8ba",ms=3.5,label="not called"),
                       Line2D([],[],marker="_",ls="",color=INK,ms=6,mew=1,label="threshold"),Line2D([],[],marker="o",ls="",color="#cfc8ba",ms=2,label="size: nuclei")],
              loc="center right",bbox_to_anchor=(1.0,0.55),fontsize=5.0)
    # e: control ladder
    letter(fig,"e",122,72,"Controls and ganglia, same rule"); ax=ax_mm(fig,146,82,34,40)
    items=[("human islet β","GSE202491 human islet","beta",True),("human islet δ","GSE202491 human islet","delta",True),("mouse islet","GSE313095 mouse islet","all cells",True),
           ("mouse hindbrain cl25","GSE168737 mouse hindbrain","cl25",True),("mouse nodose","GSE185173 mouse nodose","vagal sensory neuron",False),
           ("mouse TG noc.","GSE197289 mouse TG","nociceptor",False),("human TG noc.","GSE197289 human TG","nociceptor",False)]
    yy=np.arange(len(items))[::-1]
    for y,(lab,ds,grp,ctl) in zip(yy,items):
        r=C[(C.dataset==ds)&(C.group==grp)]
        if not len(r): r=P[(P.dataset==ds)&(P.group==grp)&(P.gene=="GLP1R")]
        r=r.iloc[0]; v=max(100*r.adj,0.003); t=100*r.null_p95; c=RED if bool(r.call) else "#cfc8ba"
        ax.plot([0.003,v],[y,y],color=c,lw=2.4,solid_capstyle="butt"); ax.plot([t,t],[y-0.32,y+0.32],color=INK,lw=0.9)
        ax.text(max(v,t)*1.6,y,f"{100*r.adj:.2f}%",va="center",fontsize=4.8,color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels([i[0] for i in items],fontsize=5.3); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    ax.set_xscale("log"); ax.set_xlim(0.003,400); ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0.01","0.1","1","10","100"]); ax.set_xlabel("GLP1R detected (%, log)",fontsize=5.6)
    ax.axhline(2.5,color="#cfc8ba",lw=0.5,ls=(0,(2,1.5))); ax.text(0.0035,2.40,"positive controls ↑",fontsize=4.5,ha="left",va="top",color=INK2)
    save(fig,"Fig4")
