# ===== FIGURE 2 v2 — pharmacovigilance =====
fig=plt.figure(figsize=(183*MM,222*MM))
# a: dumbbell RORs (dysesthesia vs nausea control)
R=rd("fig2a_ror.csv"); order=["semaglutide","tirzepatide","liraglutide","dulaglutide","exenatide","SGLT2i","DPP4i","phentermine","naltrexone_bupropion","orlistat"]
nice={"naltrexone_bupropion":"naltrexone–bupropion","SGLT2i":"SGLT2 inhibitors","DPP4i":"DPP-4 inhibitors"}
ax=fig.add_axes([0.14,0.745,0.20,0.225]); letter(ax,"a",-0.68,1.02); title_icon(fig,ax,"Disproportionality vs all FAERS reports","form",x=-0.6,y=1.02)
n=len(order); zebra(ax,n)
for i,dn in enumerate(order):
    y=n-1-i; d=R[(R.drug==dn)&(R.outcome=="dys")].iloc[0]; q=R[(R.drug==dn)&(R.outcome=="nau")].iloc[0]
    ax.plot([d.ROR,q.ROR],[y,y],color=GRID,lw=2.2,zorder=1,solid_capstyle="round")
    ax.plot([d.lo,d.hi],[y,y],color=C.get(dn,INK),lw=0.8,zorder=2); ax.scatter([d.ROR],[y],s=20,color=C.get(dn,INK),zorder=3,edgecolor="white",lw=0.4)
    ax.scatter([q.ROR],[y],s=16,color="white",edgecolor=MUTED,lw=0.8,zorder=3)
    ax.text(-0.04,y,nice.get(dn,dn),ha="right",va="center",fontsize=6.0,transform=rail(ax))
    ax.text(1.03,y,f"{int(d.a):,}",ha="left",va="center",fontsize=5.5,color=INK2,transform=rail(ax))
ax.text(1.03,n-0.2,"reports",fontsize=5.2,color=INK2,transform=rail(ax),fontweight="bold")
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); logax(ax,0.05,10,"Reporting odds ratio (log)",[0.1,0.3,1,3,10]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6,n+0.2)
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=INK,ms=4,label="dysesthesia cluster"),Line2D([],[],marker="o",ls="",mfc="white",mec=MUTED,ms=4,label="nausea (control)")],
          loc="upper center",bbox_to_anchor=(0.5,-0.21),ncol=2,borderaxespad=0)
# b: forest-table of sensitivity analyses
B=rd("fig2b_sens.csv"); ax=fig.add_axes([0.745,0.745,0.135,0.225]); letter(ax,"b",-2.55,1.02); title_icon(fig,ax,"Tirzepatide vs semaglutide, all sensitivity analyses","filter",x=-2.45,y=1.02)
n=len(B); zebra(ax,n)
for i,r in enumerate(B.itertuples()):
    y=n-1-i; c=C["tirzepatide"] if r.kind=="faers" else INK
    ax.plot([r.lo,r.hi],[y,y],color=c,lw=0.8); ax.scatter([r.OR],[y],s=14,marker="o" if r.kind=="faers" else "s",color=c,zorder=3)
    ax.text(-2.45,y,r.label,ha="left",va="center",fontsize=5.6,transform=rail(ax))
    cs=str(r.counts).split(" vs ")
    if len(cs)==2: ax.text(-0.60,y,cs[0],ha="right",va="center",fontsize=5.2,color=C["semaglutide"],transform=rail(ax)); ax.text(-0.05,y,cs[1],ha="right",va="center",fontsize=5.2,color=C["tirzepatide"],transform=rail(ax))
    else: ax.text(-0.05,y,r.counts,ha="right",va="center",fontsize=5.2,color=INK2,transform=rail(ax))
    ax.text(1.03,y,f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})",ha="left",va="center",fontsize=5.4,color=INK2,transform=rail(ax))
ax.text(-0.60,n-0.25,"semaglutide",ha="right",fontsize=5.2,fontweight="bold",color=C["semaglutide"],transform=rail(ax)); ax.text(-0.05,n-0.25,"tirzepatide",ha="right",fontsize=5.2,fontweight="bold",color=C["tirzepatide"],transform=rail(ax))
ax.axhline(1.5,color=INK2,lw=0.5); ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); logax(ax,0.008,2,"OR (log)",[0.01,0.1,1]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6,n+0.3)
# c: time to onset ECDF + rug + medians
E=rd("fig2c_ecdf.csv"); ax=fig.add_axes([0.09,0.43,0.36,0.22]); letter(ax,"c",-0.16,1.02); title_icon(fig,ax,"Time to onset (core terms, no injection-site report)","clock",x=-0.05,y=1.02)
for k,dn in enumerate(["semaglutide","tirzepatide"]):
    d=E[E.drug==dn]; t=TXT[f"tto_{dn}"]; ax.step(d.days_plus1,d.cum,where="post",color=C[dn],lw=1.2)
    ax.plot(d.days_plus1,np.full(len(d),-0.04-0.035*k),"|",color=C[dn],ms=3,alpha=0.35,mew=0.5)
    med=t["median"]+1; ax.plot([med,med],[0,0.5],color=C[dn],lw=0.6,ls=(0,(2,2))); ax.plot([1,med],[0.5,0.5],color=C[dn],lw=0.4,ls=(0,(1,2)))
    ax.text(60,0.30-0.09*k,f"{dn}: median {t['median']:.0f} d (n={t['n']})",fontsize=5.8,color=C[dn],va="center",bbox=dict(fc="white",ec="none",pad=0.4))
ax.set_xscale("log"); ax.set_xlim(0.9,1500); ax.set_ylim(-0.11,1.02); ax.set_yticks([0,0.25,0.5,0.75,1]); ax.set_xticks([1,8,31,91,366]); ax.set_xticklabels(["0","1 wk","1 mo","3 mo","1 yr"])
ax.set_xlabel("Time to onset (log)"); ax.set_ylabel("Cumulative proportion of reports"); ax.grid(color=GRID,lw=0.5); ax.set_axisbelow(True)
# d: dose ladder (lollipops, log y) with count table
D=rd("fig2d_dose.csv"); ax=fig.add_axes([0.58,0.455,0.40,0.195]); letter(ax,"d",-0.13,1.06); title_icon(fig,ax,"Semaglutide reports with a dysesthesia term, by dose","pen",x=-0.02,y=1.06)
D["x"]=np.arange(len(D))+0.8*D.oral
for r in D.itertuples():
    c=C["semaglutide"]; ax.plot([r.x,r.x],[0.1,r.rate],color=c,lw=0.9,alpha=0.35 if r.oral else 0.6)
    ax.plot([r.x,r.x],[r.lo,r.hi],color=INK,lw=0.7); ax.scatter([r.x],[r.rate],s=22,marker="s" if r.oral else "o",color=c,zorder=3,edgecolor="white",lw=0.5)
    ax.text(r.x+0.16,r.rate,f"{r.rate:.1f}%",ha="left",va="center",fontsize=5.2,color=INK)
    ax.text(r.x,0.052,f"{int(r.events)}",ha="center",fontsize=5.0,color=INK2,transform=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes)) if False else None
ax.set_yscale("log"); ax.set_ylim(0.1,60); ax.set_xticks(D.x); ax.set_xticklabels(D.label); ax.set_ylabel("Reports (%)")
ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
tr=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes)
for r in D.itertuples(): ax.text(r.x,-0.20,f"{int(r.events)}",ha="center",fontsize=5.0,color=INK2,transform=tr); ax.text(r.x,-0.29,f"{int(r.n):,}",ha="center",fontsize=5.0,color=INK2,transform=tr)
ax.text(-0.6,-0.20,"events",ha="right",fontsize=5.0,color=INK2,transform=tr); ax.text(-0.6,-0.29,"reports",ha="right",fontsize=5.0,color=INK2,transform=tr)
xs=D[~D.oral].x; xo=D[D.oral].x
for xx,lab in [(xs.mean(),"subcutaneous, weekly (mg)"),(xo.mean(),"oral, daily (mg)")]: ax.text(xx,-0.40,lab,ha="center",fontsize=6,transform=tr)
ax.axvline((xs.max()+xo.min())/2,color=GRID,lw=0.8)
# e: notoriety — OR per year (top) + reporting proportions (bottom, aligned)
Y=rd("fig2e_year.csv")
ax=fig.add_axes([0.09,0.155,0.36,0.135]); letter(ax,"e",-0.16,1.06); title_icon(fig,ax,"Stimulated reporting in 2023–24, stable effect after","calendar",x=-0.05,y=1.06)
ax.fill_between([2023-0.4,2024+0.4],0.02,3,color="#f3e9e4",lw=0)
ax.text(2023.5,2.0,"media/label attention",ha="center",fontsize=5.3,color=BAD)
ax.plot(Y.year,Y.OR,color=C["tirzepatide"],lw=0.9)
for r in Y.itertuples(): ax.plot([r.year,r.year],[r.lo,r.hi],color=C["tirzepatide"],lw=0.8); ax.scatter([r.year],[r.OR],s=16,color=C["tirzepatide"],zorder=3)
ax.axhline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); ax.set_yscale("log"); ax.set_ylim(0.04,3); ax.set_ylabel("OR, tirz. vs sema."); ax.set_xticks(Y.year); ax.set_xticklabels([])
ax.set_yticks([0.05,0.1,0.2,0.5,1,2]); ax.set_yticklabels(["0.05","0.1","0.2","0.5","1","2"]); ax.grid(axis="y",color=GRID,lw=0.5); ax.set_xlim(2021.5,2026.5)
ax2=fig.add_axes([0.09,0.05,0.36,0.09],sharex=ax); w=0.34
ax2.bar(Y.year-w/2,100*Y.sema_rate,width=w,color=C["semaglutide"]); ax2.bar(Y.year+w/2,100*Y.tirz_rate,width=w,color=C["tirzepatide"])
ax2.fill_between([2023-0.4,2024+0.4],0,7.4,color="#f3e9e4",lw=0,zorder=0)
for r in Y.itertuples(): ax2.text(r.year-w/2,100*r.sema_rate+0.15,f"{100*r.sema_rate:.1f}",ha="center",fontsize=5.0,color=INK2)
ax2.set_ylim(0,7.4); ax2.set_ylabel("Reports with\nterm (%)"); ax2.set_xticks(Y.year); ax2.set_xlabel("Year FAERS received the report")
ax2.legend(handles=[mpl.patches.Patch(color=C["semaglutide"],label="semaglutide"),mpl.patches.Patch(color=C["tirzepatide"],label="tirzepatide")],loc="upper right",ncol=2,fontsize=5.4)
# f: cross-database forest
X=rd("fig2f_xdb.csv").fillna({"note":""}); ax=fig.add_axes([0.74,0.05,0.16,0.24]); letter(ax,"f",-1.25,1.02); title_icon(fig,ax,"All sources, one contrast","db",x=-1.18,y=1.02)
n=len(X); zebra(ax,n)
for i,r in enumerate(X.itertuples()):
    y=n-1-i; c=C["tirzepatide"] if r.kind=="pv" else INK
    ax.text(-1.18,y,r.label,ha="left",va="center",fontsize=5.7,transform=rail(ax))
    if np.isfinite(r.OR):
        ax.plot([r.lo,r.hi],[y,y],color=c,lw=0.8); ax.scatter([r.OR],[y],s=16,marker="o" if r.kind=="pv" else "s",color=c,zorder=3)
        ax.text(1.03,y,f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})",ha="left",va="center",fontsize=5.4,color=INK2,transform=rail(ax))
    else: ax.text(1.03,y,"not estimable ("+r.note.split("(")[-1],ha="left",va="center",fontsize=5.2,color=INK2,transform=rail(ax)); ax.text(1,y,"—",ha="center",va="center",color=MUTED)
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); logax(ax,0.01,60,"OR (log)",[0.01,0.1,1,10]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6,n-0.4)
qa(fig,"Figure 2"); save(fig,"Figure2_v2"); plt.show()
