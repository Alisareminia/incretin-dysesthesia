# ===== FIGURE 3 v2 — human DRG: anatomy + receptor atlas =====
Q=rd("fig3_drg.csv"); genes=["GLP1R","GIPR","GCGR","SCN10A","CALCA","INS"]; sets=["GSE168243","GSE201586","GSE310000"]; comps=["nociceptor","other neuron","non-neuronal"]
CC={"nociceptor":C["semaglutide"],"other neuron":"#8491B4","non-neuronal":"#C9B79C"}
fig=plt.figure(figsize=(183*MM,118*MM))
# a: textured schematic DRG with the three compartments
ax=fig.add_axes([0.0,0.04,0.28,0.92]); ax.set_xlim(0,50); ax.set_ylim(0,80); ax.set_aspect("equal"); ax.axis("off"); ax.text(1,78,"a",fontsize=9.5,fontweight="bold",va="top")
ax.add_patch(PathPatch(Path([(9,48),(4,50.5),(0.5,53)],[1,3,2]),fc="none",ec="#8e8a82",lw=2.4,zorder=1)); ax.add_patch(PathPatch(Path([(43,44),(47,41.5),(49.5,38)],[1,3,2]),fc="none",ec="#8e8a82",lw=2.4,zorder=1))
ax.text(0.5,55.0,"dorsal root",fontsize=4.6,color=INK2); ax.text(49.8,33.2,"spinal nerve",fontsize=4.6,color=INK2,ha="right")
ax.add_patch(Ellipse((26,46),36,27.5,fc="none",ec="#b9a98f",lw=0.7,ls=(0,(2,1)),zorder=2))
grad(ax,Ellipse((26,46),34,25.5,ec=INK2,lw=0.8),"#f4ead9","#e3d3b8",z=2)
stipple(ax,26,46,16,11.8,800,"#cdbb9b",0.25,3,2.5)
ax.plot(26+np.linspace(-13,13,80),46+9.6+1.0*np.sin(np.linspace(0,14,80)),color="#c0504d",lw=0.6,zorder=3,alpha=0.85)
ax.plot(26+np.linspace(-12,12,80),46-10.2+0.8*np.sin(np.linspace(1,13,80)),color="#c0504d",lw=0.45,zorder=3,alpha=0.7)
rng=np.random.default_rng(3); placed=[]
def free(x,y,r):
    return all((x-a)**2+(y-b)**2>(r+c_+0.5)**2 for a,b,c_ in placed)
for kind,n_,rad in [("other neuron",8,2.2),("nociceptor",16,1.15)]:
    k_=0; tries=0
    while k_<n_ and tries<4000:
        tries+=1; x,y=rng.uniform(11,41),rng.uniform(35.5,56.5)
        if ((x-26)/15.0)**2+((y-46)/10.6)**2>1 or not free(x,y,rad+0.6): continue
        placed.append((x,y,rad+0.6)); k_+=1
        ax.add_patch(Circle((x,y),rad+0.55,fc="#efe4cf",ec=CC["non-neuronal"],lw=1.1,zorder=4))
        grad(ax,Circle((x,y),rad,ec="none"),CC[kind],"#e8edf6",z=5); ax.add_patch(Circle((x+rad*0.25,y+rad*0.2),rad*0.28,fc="white",alpha=0.55,ec="none",zorder=6))
        if kind=="other neuron" and k_<=4:
            ax.plot([x,x+0.4],[y-rad,y-rad-2.2],color="#6f6b63",lw=0.5,zorder=3); ax.plot([x-2.2,x+2.8],[y-rad-2.2,y-rad-2.2],color="#6f6b63",lw=0.5,zorder=3)
T0=ax.text(20,64.5,"Dorsal root ganglion",ha="center",fontsize=6.3,fontweight="bold")
for i,(c_,txt) in enumerate([("nociceptor","Nociceptor\n(SCN10A+, PRDM12+)"),("other neuron","Other neuron\n(mechano-/proprioceptor)"),("non-neuronal","Non-neuronal\n(satellite glia, fibroblast, immune)")]):
    y=26-i*7.8; ax.add_patch(Circle((5.5,y),2.55,fc="#efe4cf",ec=CC["non-neuronal"],lw=1.0,zorder=4)); grad(ax,Circle((5.5,y),2.0,ec="none"),CC[c_],"#eef1f7",z=5)
    ax.text(9.5,y,txt,va="center",fontsize=5.6,linespacing=1.15)
ax.text(25,3.0,"Compartments assigned by marker genes\nper Leiden cluster (unsupervised)",ha="center",fontsize=5.2,color=INK2,linespacing=1.2)
# b: receptor atlas (dot heatmap; single-hue sequential by log %)
ax=fig.add_axes([0.36,0.27,0.37,0.58]); letter(ax,"b",-0.16,1.13)
cols=[(g_,c_) for g_ in sets for c_ in comps]; cmap=mpl.colormaps["Blues"]; norm=mpl.colors.LogNorm(0.05,100)
for j,(g_,c_) in enumerate(cols):
    for i,gene in enumerate(genes):
        v=Q[(Q.gse==g_)&(Q.comp==c_)&(Q.gene==gene)].pct.iloc[0]; y=len(genes)-1-i
        ax.scatter([j],[y],s=8+np.sqrt(max(v,0))*26,color=cmap(norm(max(v,0.05))),edgecolor=INK2 if gene in ("GLP1R","GIPR","GCGR") else "none",lw=0.4,zorder=3)
        ax.text(j,y-0.40,(f"{v:.1f}" if v>=1 else f"{v:.2f}"),ha="center",va="top",fontsize=4.9,color=INK2)
for j,(g_,c_) in enumerate(cols): ax.add_patch(Rectangle((j-0.45,len(genes)-0.35),0.9,0.22,color=CC[c_],lw=0,clip_on=False))
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c_ for _,c_ in cols],rotation=45,ha="right",fontsize=5.6)
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes[::-1],fontstyle="italic"); ax.set_xlim(-0.6,len(cols)-0.4); ax.set_ylim(-0.85,len(genes)-0.1)
ax.axhspan(2.5,5.6,color="#f6f5f1",zorder=0); ax.text(-0.55,5.45,"incretin receptors",fontsize=5.2,color=INK2,va="top")
for k_ in [2.5,5.5]: ax.axvline(k_,color=GRID,lw=0.7)
for k_,g_ in enumerate(sets): ax.text(3*k_+1,len(genes)+0.2,g_,ha="center",va="bottom",fontsize=6,fontweight="bold")
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False); ax.tick_params(length=0)
cax=fig.add_axes([0.40,0.06,0.18,0.022]); cb=mpl.colorbar.ColorbarBase(cax,cmap=cmap,norm=norm,orientation="horizontal"); cb.set_ticks([0.1,1,10,100]); cb.set_ticklabels(["0.1","1","10","100"])
cb.set_label("% of nuclei with ≥1 UMI (colour and area)",fontsize=5.6); cb.outline.set_linewidth(0.4); cax.tick_params(labelsize=5.4)
# c: CI strip
ax=fig.add_axes([0.80,0.27,0.19,0.58]); letter(ax,"c",-0.40,1.13); mk={"GSE168243":"o","GSE201586":"s","GSE310000":"^"}
gs_=["GLP1R","GIPR","GCGR","SCN10A"]
for i,gene in enumerate(gs_):
    for j,c_ in enumerate(comps):
        for k_,g_ in enumerate(sets):
            r=Q[(Q.gse==g_)&(Q.comp==c_)&(Q.gene==gene)].iloc[0]; y=(len(gs_)-1-i)*4+(2-j)+(k_-1)*0.22
            ax.plot([max(r.lo,0.005),max(r.hi,0.005)],[y,y],color=CC[c_],lw=0.7); ax.scatter([max(r.pct,0.005)],[y],marker=mk[g_],s=9,color=CC[c_],zorder=3,edgecolor="white",lw=0.3)
    ax.text(0.0035,(len(gs_)-1-i)*4+1,gene,ha="right",va="center",fontsize=6,fontstyle="italic",transform=mpl.transforms.blended_transform_factory(ax.transData,ax.transData))
for k_ in [3,7,11]: ax.axhline(k_,color=GRID,lw=0.6)
logax(ax,0.004,100,"% nuclei (Wilson 95% CI, log)",[0.01,0.1,1,10,100]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.7,15)
ax.axvspan(0.004,0.5,color="#f9eeee",zorder=0,lw=0); ax.text(0.006,14.6,"below 0.5%",fontsize=5.0,color=BAD,va="top")
hh=[Line2D([],[],marker=mk[g_],ls="",color=INK2,ms=3.5,label=g_) for g_ in sets]
ax.legend(handles=hh,loc="upper left",bbox_to_anchor=(-0.05,-0.12),fontsize=5.3,ncol=1,handletextpad=0.1)
qa(fig,"Figure 3"); save(fig,"Figure3_v2"); plt.show()
