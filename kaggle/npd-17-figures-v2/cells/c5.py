# ===== FIGURE 4 v2 — randomized dose contrasts + dechallenge/rechallenge =====
P=rd("fig4a_contrasts.csv"); B2=rd("fig4b_dechal.csv"); nnh=TXT["nnh"]
fig=plt.figure(figsize=(183*MM,128*MM))
ax=fig.add_axes([0.37,0.13,0.21,0.81]); letter(ax,"a",-1.70,1.0); title_icon(fig,ax,"Within-trial randomized comparisons","rct",x=-1.62,y=1.0)
blocks=[("semaglutide","dose","Semaglutide, higher vs lower dose"),("semaglutide","any dose vs placebo","Semaglutide vs placebo"),
        ("tirzepatide","dose","Tirzepatide, higher vs lower dose"),("tirzepatide","any dose vs placebo","Tirzepatide vs placebo")]
rows=[]
for mol,kind,ttl in blocks:
    rows.append(dict(label=ttl,style="head",mol=mol))
    for r in P[(P.mol==mol)&(P.kind==kind)&~P.label.str.contains(r"\(1 trials")].itertuples():
        nct,_,rest=r.label.partition("  "); rows.append(dict(label=r.label.strip() if r.row=="pooled" else nct,contrast=rest,RR=r.RR,lo=r.lo,hi=r.hi,counts=r.counts,style=r.row,mol=mol))
R=pd.DataFrame(rows); n=len(R); zebra(ax,n)
for i,r in enumerate(R.itertuples()):
    y=n-1-i; c=C[r.mol]; tr=rail(ax)
    if r.style=="head": ax.text(-1.62,y,r.label,ha="left",va="center",fontsize=6.1,fontweight="bold",color=c,transform=tr); continue
    if r.style=="pooled": ax.fill([r.lo,r.RR,r.hi,r.RR],[y,y+0.3,y,y-0.3],color=c,zorder=3)
    else: ax.plot([r.lo,r.hi],[y,y],color=c,lw=0.7); ax.scatter([r.RR],[y],s=12,marker="s",color=c,zorder=3)
    lab=r.label.rstrip(")")+f", {r.counts})" if r.style=="pooled" else r.label
    ax.text(-1.55,y,lab,ha="left",va="center",fontsize=5.6,transform=tr,fontweight="bold" if r.style=="pooled" else "normal")
    if r.style=="trial":
        ax.text(-1.02,y,str(r.contrast).replace("vs placebo",""),ha="left",va="center",fontsize=5.4,color=INK2,transform=tr)
        hi_,lo_=str(r.counts).split(" vs "); ax.text(-0.30,y,hi_,ha="right",va="center",fontsize=5.3,transform=tr); ax.text(-0.04,y,lo_,ha="right",va="center",fontsize=5.3,color=INK2,transform=tr)
    est=f"{r.RR:.2f} ({r.lo:.2f}–{r.hi:.2f})"
    ax.text(1.03,y,est,ha="left",va="center",fontsize=5.3,color=INK2 if r.style=="trial" else INK,transform=tr)
ax.text(-0.30,n+0.05,"Higher\ndose",ha="right",va="bottom",fontsize=5.0,fontweight="bold",linespacing=1.0,transform=rail(ax)); ax.text(-0.04,n+0.05,"Lower\nor PBO",ha="right",va="bottom",fontsize=5.0,fontweight="bold",color=INK2,linespacing=1.0,transform=rail(ax))
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); logax(ax,0.01,200,"Risk ratio (log)",[0.01,0.1,1,10,100]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6,n+1.3)
# NNH callout
ax.text(-1.62,-3.6,f"Semaglutide 7.2 vs 2.4 mg (2 trials): +{nnh['RD']:.1f} per 100 treated ({nnh['RD_lo']:.1f}–{nnh['RD_hi']:.1f}); number needed to harm {nnh['NNH']:.0f} ({nnh['NNH_lo'] if 'NNH_lo' in nnh else nnh['lo']:.0f}–{nnh['hi']:.0f})",
        fontsize=6.0,transform=rail(ax),color=INK,fontweight="bold")
# NNH icon array: 17 people, 1 highlighted
axi=fig.add_axes([0.70,0.74,0.29,0.19]); axi.set_xlim(0,18); axi.set_ylim(0,6); axi.axis("off"); letter(axi,"b",-0.12,1.0)
k_=int(round(nnh["NNH"]))
axi.set_aspect("equal")
for j in range(k_): person3(axi,0.8+j*1.0,2.4,0.40,C["semaglutide"] if j==k_-1 else "#a19e96")
axi.text(0.3,5.5,f"Move {k_} people from 2.4 → 7.2 mg:",fontsize=5.9,va="top"); axi.text(0.3,0.5,"one extra develops dysesthesia",fontsize=5.9,color=C["semaglutide"])
# c: dechallenge / rechallenge as 100% stacked bars
ax=fig.add_axes([0.835,0.13,0.155,0.48]); letter(ax,"c",-0.80,1.06); title_icon(fig,ax,"Stop and restart","restart",x=-0.62,y=1.06)
rows=[]
for ev,evl in [("dys","Dysesthesia"),("nau","Nausea")]:
    for fld,fl in [("dechal","stopped → abated"),("rechal","restarted → recurred")]:
        for dn in ["semaglutide","tirzepatide"]:
            r=B2[(B2.event==ev)&(B2.field==fld)&(B2.drug==dn)].iloc[0]; rows.append((evl,fl,dn,r.positive,r.informative,r.lo,r.hi))
yy=0; ticks=[]; tl=[]
for k,(evl,fl,dn,pos,inf,lo,hi) in enumerate(rows[::-1]):
    p=100*pos/inf; c=C[dn]; alpha=1 if evl=="Dysesthesia" else 0.45
    ax.barh(yy,p,height=0.75,color=c,alpha=alpha,lw=0); ax.barh(yy,100-p,left=p,height=0.75,color="#ecebe6",lw=0)
    ax.plot([lo,hi],[yy,yy],color=INK,lw=0.6); ax.text(2,yy,f"{p:.0f}%  {pos:,}/{inf:,}",va="center",fontsize=4.9,color="white",fontweight="bold")
    ticks.append(yy); tl.append(fl if dn=="semaglutide" else ""); yy+=1+(0.6 if k%2==1 else 0)+(0.8 if k==3 else 0)
ax.set_yticks([]); ax.set_xlim(0,100); ax.set_xticks([0,50,100]); ax.set_xlabel("% of informative reports"); ax.spines["left"].set_visible(False)
grp=[(np.mean(ticks[0:2]),"restarted → recurred"),(np.mean(ticks[2:4]),"stopped → abated"),(np.mean(ticks[4:6]),"restarted → recurred"),(np.mean(ticks[6:8]),"stopped → abated")]
for y,t in grp: ax.text(-2,y,t,ha="right",va="center",fontsize=5.3)
ax.text(-2,ticks[7]+1.0,"Dysesthesia",ha="right",fontsize=5.8,fontweight="bold"); ax.text(-2,ticks[3]+1.0,"Nausea (reference)",ha="right",fontsize=5.8,fontweight="bold",color=INK2)
qa(fig,"Figure 4"); save(fig,"Figure4_v2"); plt.show()
