
# ======================================================================= Figure 3: human pathway map
def glyph(a,kind,x,y):
    if kind=="skin":
        a.add_patch(Rectangle((x-4,y-3),8,6,fc="#f6ebe1",ec="#c7b29d",lw=0.35)); a.add_patch(Rectangle((x-4,y-3),8,2.2,fc="#f1dccb",ec="none"))
        for k in range(4): a.add_patch(Ellipse((x-3+2*k,y-0.8),1.3,0.6,fc="#e9c6ad",ec="none"))
        a.plot([x-1,x-0.6,x+0.2],[y+3,y+0.5,y-2.4],color=RED,lw=0.4)
    elif kind=="drg":
        a.add_patch(Ellipse((x,y),8,5.4,fc="#efe4d0",ec="#8c7f68",lw=0.4))
        for dx,dy,r,c in [(-2,-0.6,0.8,RED),(0.6,0.9,1.1,BLUE),(2.2,-0.9,0.7,RED),(-0.3,-1.6,0.6,RED)]: a.add_patch(Circle((x+dx,y+dy),r,fc=c,ec="white",lw=0.2))
    elif kind=="soma":
        a.add_patch(Circle((x,y),2.1,fc=RED,ec="white",lw=0.3)); a.plot([x+2,x+4],[y,y],color=RED,lw=0.5)
        a.add_patch(Circle((x-0.1,y-0.1),0.7,fc="white",alpha=0.4,ec="none")); a.text(x,y+3.6,"picked",fontsize=3.8,ha="center",color=INK2)
    elif kind=="tg":
        th=np.linspace(np.pi*0.95,np.pi*2.05,30); o=[(x+4.3*np.cos(t),y+2.6*np.sin(t)+1.2) for t in th]; i=[(x+2.8*np.cos(t),y+0.8*np.sin(t)+1.2) for t in th[::-1]]
        a.add_patch(Polygon(o+i,closed=True,fc="#efe4d0",ec="#8c7f68",lw=0.4))
        for dx in (-2.4,0,2.4): a.add_patch(Circle((x+dx,y-0.4+abs(dx)*0.3),0.55,fc=RED,ec="white",lw=0.2))
    elif kind=="cord":
        a.add_patch(Ellipse((x,y),8.2,6.4,fc="#f5f0e7",ec="#8c7f68",lw=0.4))
        a.add_patch(Polygon(butterfly(x,y,0.36),closed=True,fc="#e4d6bd",ec="#a9977a",lw=0.3))
        for sx in (-1,1): a.add_patch(Circle((x+sx*1.4,y-2.4),0.35,fc=GOLD,ec="none"))
    elif kind=="islet":
        a.add_patch(Circle((x,y),3.2,fc="#fbf3ee",ec="#b97a66",lw=0.4))
        for ang in np.linspace(0,2*np.pi,9)[:-1]: a.add_patch(Circle((x+2.2*np.cos(ang),y+2.2*np.sin(ang)),0.5,fc=GREY,ec="none"))
        for dx,dy in [(0,0),(-1,0.6),(1,-0.5),(0.4,1.1),(-0.6,-1.0)]: a.add_patch(Circle((x+dx,y+dy),0.5,fc=RED,ec="none"))

def fig3():
    m=rd("f3_map.csv"); AC=rd("atlas_calls.csv"); AM=rd("atlas_amylin.csv"); R=rd("f5_criteria.csv")
    ROWS=[("skin","Skin","GSE130973",["keratinocyte","fibroblast","smooth muscle/pericyte","melanocyte"]),
          ("drg","DRG","GSE168243",["nociceptor","other neuron","non-neuronal"]),("drg","DRG","GSE201586",["nociceptor","other neuron","non-neuronal"]),
          ("drg","DRG","GSE310000",["nociceptor","other neuron","non-neuronal"]),("soma","DRG single-soma","GSE249746 (soma)",["nociceptor","other neuron"]),
          ("tg","Trigeminal ganglion","GSE197289",["nociceptor","TRPM8 neuron","other neuron","non-neuronal"]),
          ("cord","Spinal cord","GSE190442",["dorsal-horn neuron","other neuron","non-neuronal"]),("islet","Islet (control)","GSE202491",["beta","alpha","delta","gamma"])]
    full={d:f for f,d in m[["dataset","ds"]].drop_duplicates().values}
    rows=[]; y=0; groups=[]
    for kind,t,d,gs in ROWS:
        y0=y
        for g in gs: rows.append((kind,t,d,g,y)); y+=1
        groups.append((kind,t,d,y0,y-1)); y+=0.55
    ymax=y-0.55
    H=150; fig=plt.figure(figsize=(183*MM,H*MM)); bg=canvas(fig,H)
    letter(fig,"a",0,0,"Receptor detection along the human pain pathway")
    top,hh=17,112; ax=ax_mm(fig,62,top,54,hh)
    cols=list(range(4))+[4.6,5.85]
    cmap=mpl.colors.LinearSegmentedColormap.from_list("bg2",["#ffffff","#efece4","#f2c9b8","#D6492F","#6e1a0d"]); norm=mpl.colors.TwoSlopeNorm(vmin=-6,vcenter=0,vmax=4)
    for j in range(4): ax.axvspan(j-0.5,j+0.5,color=PAPER if j%2==0 else "white",lw=0,zorder=0)
    ax.axvspan(4.0,6.35,color="#f4f2ec",lw=0,zorder=0)
    for kind,t,d,g,yy in rows:
        for j,gene in enumerate(T4):
            r=m[(m.ds==d)&(m.group==g)&(m.gene==gene)]
            if not len(r): continue
            r=r.iloc[0]; z=r.log2_ratio if r.adj>0 else -6; pct=100*r.adj
            s=3+40*np.sqrt(min(pct,16)/16)
            ax.scatter([j],[yy],s=s,color=cmap(norm(np.clip(z,-6,4))),edgecolor="#cfc8ba" if z<-1 else "none",lw=0.3,zorder=3)
            if bool(r.call):
                rob=r.robust_a_to_e; solid=(rob==rob and bool(rob)); ctl=rob!=rob
                ax.add_patch(Rectangle((j-0.40,yy-0.38),0.80,0.76,fill=False,ec=INK2 if ctl else INK,lw=0.9 if solid else 0.6,ls="-" if (solid or ctl) else (0,(2,1.1)),zorder=4))
        # amylin co-detection and reference GPCRs
        am=AM[(AM.dataset==full[d])&(AM.group==g)]
        if len(am): ax.text(4.6,yy,f"{100*am.frac_calcr_ramp.iloc[0]:.2f}",ha="center",va="center",fontsize=4.8,color=INK2)
        sc=AC[(AC.dataset==full[d])&(AC.group==g)&(AC.level=="compartment")&(AC.cls=="sensitivity")]
        if len(sc):
            k,n=int(sc.call.sum()),len(sc); ax.add_patch(Rectangle((5.2,yy-0.2),1.1,0.4,fc="white",ec="#cfc8ba",lw=0.3,zorder=2))
            ax.add_patch(Rectangle((5.2,yy-0.2),1.1*k/n,0.4,fc=BLUE,ec="none",alpha=0.8,zorder=3)); ax.text(6.36,yy,f"{k}/{n}",fontsize=4.3,va="center",ha="left",color=INK2)
    ax.set_xlim(-0.55,6.4); ax.set_ylim(ymax+0.6,-0.6); ax.axis("off")
    for j,gene in enumerate(T4): ax.text(j,-1.0,gene,ha="center",va="bottom",fontsize=6.0,style="italic",fontweight="bold",color=RC[gene])
    ax.text(4.6,-1.0,"CALCR+\nRAMP, %",ha="center",va="bottom",fontsize=4.8,color=INK2,linespacing=1.0)
    ax.text(5.95,-1.0,"GPCRs\ncalled",ha="center",va="bottom",fontsize=4.8,color=INK2,linespacing=1.0)
    ymm=lambda yy: top+(yy+0.6)/(ymax+1.2)*hh
    for kind,t,d,g,yy in rows: bg.text(60.5,ymm(yy),g,ha="right",va="center",fontsize=5.3,color=INK)
    for kind,t,d,y0,y1 in groups:
        c=(ymm(y0)+ymm(y1))/2; glyph(bg,kind,7,c)
        bg.text(13,c-1.3,t,fontsize=5.5,fontweight="bold",va="center"); bg.text(13,c+1.4,d.replace(" (soma)",""),fontsize=5.0,color=INK2,va="center")
        bg.plot([38.5,38.5],[ymm(y0)-1.1,ymm(y1)+1.1],color="#b9b3a7",lw=0.5)
        if kind!="skin": bg.plot([2,118],[ymm(y0)-1.95]*2,color="#e6e2d9",lw=0.4,zorder=-1)
    # legends: colour and size
    cax=ax_mm(fig,64,134.5,34,2.2); cb=fig.colorbar(mpl.cm.ScalarMappable(norm,cmap),cax=cax,orientation="horizontal"); cb.set_ticks([-6,-3,0,2,4]); cb.ax.tick_params(labelsize=4.8,length=1.4,pad=1)
    cb.set_label("log$_2$(detection / background threshold)",fontsize=5.0,labelpad=1.5); cb.outline.set_linewidth(0.35)
    for k,p in enumerate([0.1,1,5,15]):
        bg.scatter([105+k*4.4],[135.6],s=3+40*np.sqrt(min(p,16)/16),color="#d8d2c6",lw=0); bg.text(105+k*4.4,139.2,f"{p:g}",fontsize=4.6,ha="center",color=INK2)
    bg.text(111.5,142.4,"% of cells detecting",fontsize=4.8,ha="center",color=INK2)
    bg.add_patch(Rectangle((64,144.2),2.6,2.6,fill=False,ec=INK,lw=0.9)); bg.text(67.6,145.5,"call, robust",fontsize=4.8,va="center",color=INK2)
    bg.add_patch(Rectangle((84,144.2),2.6,2.6,fill=False,ec=INK,lw=0.6,ls=(0,(2,1.1)))); bg.text(87.6,145.5,"call, not robust",fontsize=4.8,va="center",color=INK2)
    bg.add_patch(Rectangle((107,144.2),2.6,2.6,fill=False,ec=INK2,lw=0.6)); bg.text(110.6,145.5,"control tissue",fontsize=4.8,va="center",color=INK2)
    # ---------------- b robustness of human calls
    letter(fig,"b",122,0,"Robustness of every human call")
    K=R[R.dataset.str.contains("human")&~R.dataset.str.contains("no depth")].copy()
    cr=[("a_2umi","a"),("b_p99","b"),("c_leave_organ_out","c"),("d_ok","d"),("e_ambient_ok","e")]
    K["npass"]=K[[c for c,_ in cr]].fillna(False).astype(bool).sum(1)
    K["fres"]=np.where(K.f_res_n==K.f_res_n,(K.f_res_called==K.f_res_n),np.nan)
    K=K.sort_values(["npass","gene"],ascending=[False,True]).reset_index(drop=True)
    short={"GSE130973 human skin":"skin","GSE197289 human TG":"TG","GSE190442 human spinal cord":"cord","GSE201586 Jung human DRG":"DRG 201586",
           "GSE168243 human DRG":"DRG 168243","GSE310000 human DRG":"DRG 310000","GSE249746 human DRG single-soma":"DRG soma"}
    bx=ax_mm(fig,152,17,29,96); n=len(K)
    for i,r in K.iterrows():
        for j,(c,l) in enumerate(cr+[("fres","f")]):
            v=r[c]; ok=None if v!=v else bool(v)
            if ok is None: bx.text(j,i,"·",ha="center",va="center",fontsize=6,color=MUTED)
            else: bx.scatter([j],[i],s=26,color=TEAL if ok else "white",edgecolor=TEAL if ok else "#bdb6a8",lw=0.6,zorder=3)
        allok=bool(r.robust_a_to_e)
        bx.text(6.3,i,"robust" if allok else "–",fontsize=4.8,va="center",color=TEAL if allok else MUTED,fontweight="bold" if allok else "normal")
        if i%2==0: bx.axhspan(i-0.5,i+0.5,xmin=0,xmax=1,color=PAPER,lw=0,zorder=0)
        bg.text(150.5,17+(i+0.5)/n*96,f"{r.gene} · {short[r.dataset]} · {r.compartment}",ha="right",va="center",fontsize=4.8,color=INK)
    bx.set_xlim(-0.6,7.6); bx.set_ylim(n-0.5,-0.5); bx.axis("off")
    for j,l in enumerate([l for _,l in cr]+["f"]): bx.text(j,-0.9,l,ha="center",va="bottom",fontsize=6,fontweight="bold",color=TEAL)
    leg=[("a","call with ≥2 UMI per cell"),("b","above the 99th percentile"),("c","call with each organ group left out"),("d","above threshold in ≥half of samples"),
         ("e","more cells than ambient RNA predicts"),("f","call at 3 cluster resolutions (DRG)")]
    for k,(l,t) in enumerate(leg):
        bg.text(126,118+4.0*k,l,fontsize=5.4,fontweight="bold",color=TEAL,va="center"); bg.text(129,118+4.0*k,t,fontsize=5.0,color=INK2,va="center")
    bg.scatter([127],[142.5],s=22,color=TEAL,lw=0); bg.text(129,142.5,"pass",fontsize=5.0,va="center",color=INK2)
    bg.scatter([139],[142.5],s=22,color="white",edgecolor="#bdb6a8",lw=0.6); bg.text(141,142.5,"fail",fontsize=5.0,va="center",color=INK2)
    bg.text(149,142.5,"·  not applicable",fontsize=5.0,va="center",color=INK2)
    save(fig,"Fig3")
