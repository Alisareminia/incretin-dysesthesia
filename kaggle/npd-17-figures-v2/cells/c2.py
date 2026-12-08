# ===== FIGURE 1 v2 — illustrated study schematic + trial evidence =====
from matplotlib.colors import LinearSegmentedColormap, to_rgb
def grad(ax,patch,c1,c2,vertical=True,alpha=1.0,z=1):
    ax.add_patch(patch); patch.set_facecolor("none"); patch.set_zorder(z+0.1)
    x0,y0,x1,y1=patch.get_extents().transformed(ax.transData.inverted()).bounds; x1+=x0; y1+=y0
    g=np.linspace(0,1,64).reshape(-1,1) if vertical else np.linspace(0,1,64).reshape(1,-1)
    im=ax.imshow(g,extent=[x0,x1,y0,y1],origin="lower",cmap=LinearSegmentedColormap.from_list("g",[c1,c2]),aspect="auto",alpha=alpha,zorder=z,interpolation="bicubic")
    im.set_clip_path(patch); return patch
def stipple(ax,cx,cy,rx,ry,n,c,s=0.6,seed=0,z=3):
    r=np.random.default_rng(seed); t=r.uniform(0,2*np.pi,n); rr=np.sqrt(r.uniform(0,1,n))
    ax.scatter(cx+rx*rr*np.cos(t),cy+ry*rr*np.sin(t),s=s,color=c,lw=0,zorder=z)
def person2(ax,x,y,s,c):
    ax.add_patch(Circle((x,y+2.05*s),0.62*s,fc=c,ec="white",lw=0.3,zorder=4))
    ax.add_patch(Wedge((x,y),1.25*s,0,180,fc=c,ec="white",lw=0.3,zorder=4)); ax.add_patch(Rectangle((x-1.25*s,y-0.55*s),2.5*s,0.55*s,fc=c,ec="none",zorder=4))
def pen2(ax,x,y,L,band,dose):
    body=FancyBboxPatch((x,y-0.9),L,1.8,boxstyle="round,pad=0,rounding_size=0.85",ec=INK2,lw=0.5); grad(ax,body,"#ffffff","#d9d7d0",z=4)
    ax.add_patch(Rectangle((x+L*0.55,y-0.9),L*0.13,1.8,fc=band,ec="none",zorder=5))
    ax.add_patch(FancyBboxPatch((x+L*0.14,y-0.55),L*0.32,1.1,boxstyle="round,pad=0,rounding_size=0.25",fc="white",ec=INK2,lw=0.35,zorder=5))
    ax.text(x+L*0.30,y,dose,fontsize=3.6,ha="center",va="center",zorder=6,color=INK)
    cap=FancyBboxPatch((x+L,y-0.75),2.6,1.5,boxstyle="round,pad=0,rounding_size=0.5",ec=INK2,lw=0.5); grad(ax,cap,band,"#ffffff",z=4)
    ax.plot([x-2.2,x],[y,y],color=INK2,lw=0.45,zorder=4); ax.add_patch(Rectangle((x-0.5,y-0.45),0.5,0.9,fc=INK2,ec="none",zorder=5))
def form(ax,x,y,w,h,head,seed=0,check=True):
    ax.add_patch(Rectangle((x+0.8,y-0.8),w,h,fc="#d8d6cf",ec="none",zorder=2))
    ax.add_patch(Rectangle((x,y),w,h,fc="white",ec="#bdbbb4",lw=0.5,zorder=3)); ax.add_patch(Rectangle((x,y+h-1.6),w,1.6,fc=head,ec="none",zorder=4))
    r=np.random.default_rng(seed)
    for j in range(6):
        yy=y+h-3.0-j*1.45; ax.add_patch(Rectangle((x+0.9,yy-0.35),0.7,0.7,fc="white",ec="#9b9993",lw=0.35,zorder=4))
        if check and j in (1,3): ax.plot([x+1.0,x+1.25,x+1.55],[yy,yy-0.3,yy+0.35],color=BAD,lw=0.6,zorder=5)
        ax.plot([x+2.2,x+2.2+r.uniform(0.35,0.85)*(w-3.2)],[yy,yy],color="#c9c7c0",lw=0.7,zorder=4)
fig=plt.figure(figsize=(183*MM,200*MM))
ax=fig.add_axes([0.0,0.62,1.0,0.375]); ax.set_xlim(0,183); ax.set_ylim(0,75); ax.set_aspect("equal"); ax.axis("off")
ax.text(1,74,"a",fontsize=9.5,fontweight="bold",va="top")
RNG=np.random.default_rng(11)
def paper(ax,patch,z=0):
    ax.add_patch(patch); patch.set_zorder(z+0.2)
    x0,y0,w,h=patch.get_extents().transformed(ax.transData.inverted()).bounds
    tex=RNG.normal(0,1,(140,140)); tex=np.clip((tex-tex.min())/np.ptp(tex),0,1)
    im=ax.imshow(tex,extent=[x0,x0+w,y0,y0+h],cmap=LinearSegmentedColormap.from_list("p",["#f1eee7","#fdfcf9"]),alpha=0.95,zorder=z,interpolation="bilinear"); im.set_clip_path(patch)
TXTS=[]; SHAPES=[]
def T(x,y,s,maxw=None,**k):
    t=ax.text(x,y,s,**k); TXTS.append((t,k.get("_card")))
    if maxw:
        fig.canvas.draw_idle(); r=fig.canvas.get_renderer()
        for _ in range(12):
            bb=t.get_window_extent(r).transformed(ax.transData.inverted())
            if bb.width<=maxw: break
            t.set_fontsize(t.get_fontsize()*0.93)
    return t
cards=[(3,"Randomized trials","ClinicalTrials.gov posted results"),(64,"Spontaneous reports","FAERS · Canada Vigilance · JADER"),(125,"Prespecified tests","protocol fixed before analysis")]
for x0,t,sub in cards:
    ax.add_patch(FancyBboxPatch((x0+0.6,0.9),56,68,boxstyle="round,pad=0,rounding_size=3",fc="#d9d6ce",ec="none",zorder=0))
    paper(ax,FancyBboxPatch((x0,1.5),56,68,boxstyle="round,pad=0,rounding_size=3",fc="none",ec="#cfccc3",lw=0.7),z=0.3)
    T(x0+3,67,t,fontsize=7,fontweight="bold",va="top",color=INK); T(x0+3,62.6,sub,fontsize=5.4,va="top",color=INK2)
# ---------------- column 1: randomized trial ----------------
def person3(ax,x,y,s,c):
    lt=tuple(min(1,v*1.25) for v in to_rgb(c))
    grad(ax,Circle((x,y+2.05*s),0.66*s,ec="white",lw=0.3),c,lt,z=4)
    grad(ax,FancyBboxPatch((x-1.25*s,y-0.55*s),2.5*s,1.9*s,boxstyle=f"round,pad=0,rounding_size={1.1*s}",ec="white",lw=0.3),c,lt,z=4)
pal=["#7d7a73","#8f8c85","#a19e96","#6c6963"]
for i in range(5):
    for j in range(4): person3(ax,8+i*3.3+(j%2)*1.6,42+j*4.4,0.72,pal[(i*3+j)%4])
for yy in [44,48.5,53]: ax.annotate("",xy=(27.2,51),xytext=(24.5,yy),arrowprops=dict(arrowstyle="-",lw=0.45,color=MUTED,connectionstyle="arc3,rad=-0.2"))
grad(ax,Circle((30,51),3.0,ec=INK,lw=0.8),"#ffffff","#e9e7e1",z=5); ax.add_patch(Circle((30,51),3.9,fc="none",ec=MUTED,lw=0.4,ls=(0,(1.5,1.5)),zorder=5))
T(30,51,"R",ha="center",va="center",fontsize=8,fontweight="bold",zorder=6)
def pen3(ax,x,y,L,band,dose):
    grad(ax,FancyBboxPatch((x,y-0.95),L,1.9,boxstyle="round,pad=0,rounding_size=0.9",ec=INK2,lw=0.5),"#ffffff","#cfccc4",z=4)
    ax.plot([x+0.6,x+L-0.6],[y+0.55,y+0.55],color="white",lw=0.6,alpha=0.9,zorder=6)          # highlight
    for g_ in np.linspace(x+L*0.74,x+L*0.92,5): ax.plot([g_,g_],[y-0.7,y+0.25],color="#bdbab2",lw=0.35,zorder=6)  # grip
    ax.add_patch(Rectangle((x+L*0.55,y-0.95),L*0.13,1.9,fc=band,ec="none",zorder=5))
    ax.add_patch(FancyBboxPatch((x+L*0.12,y-0.6),L*0.34,1.2,boxstyle="round,pad=0,rounding_size=0.3",fc="#fbfbf7",ec=INK2,lw=0.35,zorder=5))
    T(x+L*0.29,y-0.02,dose,ha="center",va="center",fontsize=3.7,zorder=7,maxw=L*0.30)
    grad(ax,FancyBboxPatch((x+L,y-0.8),2.6,1.6,boxstyle="round,pad=0,rounding_size=0.55",ec=INK2,lw=0.5),band,"#ffffff",z=4)
    ax.add_patch(Circle((x+L+3.1,y),0.5,fc="#e6e3dc",ec=INK2,lw=0.4,zorder=5))                  # dose dial
    ax.plot([x-2.2,x],[y,y],color=INK2,lw=0.45,zorder=4); ax.add_patch(Rectangle((x-0.5,y-0.45),0.5,0.9,fc=INK2,ec="none",zorder=5))
arms=[(58.0,"semaglutide 7.2 mg",C["semaglutide"],"7.2"),(51.5,"semaglutide 2.4 mg","#8491B4","2.4"),(45.0,"placebo",C["placebo"],"0")]
for yy,lab,band,dose in arms:
    ax.add_patch(FancyArrowPatch((33.2,51),(37.6,yy),arrowstyle="-",lw=0.6,color=INK,zorder=4)); pen3(ax,39.8,yy,11.5,band,dose)
    T(39.8,yy+1.9,lab,fontsize=5.0,color=INK2,va="bottom",maxw=17)
ax.annotate("",xy=(57,36.6),xytext=(37.5,36.6),arrowprops=dict(arrowstyle="-|>",lw=0.5,color=INK2))
for xx,lab in [(38,"wk 0"),(45.5,"16"),(55.5,"72")]: ax.plot([xx,xx],[36.0,37.2],color=INK2,lw=0.5); T(xx,34.6,lab,fontsize=4.4,ha="center",color=INK2)
st=[(38,0),(40,0.6),(42,1.2),(44,1.8),(45.5,2.4)]
for (x1,h_),(x2,_) in zip(st,st[1:]+[(55.5,2.4)]): ax.plot([x1,x2],[37.6+h_]*2,color=C["semaglutide"],lw=0.8); ax.plot([x2,x2],[37.6+h_,37.6+min(h_+0.6,2.4)],color=C["semaglutide"],lw=0.8)
T(50.5,40.6,"dose escalation",fontsize=4.3,ha="center",color=C["semaglutide"])
sa=rd("fig1b_arms.csv"); su=sa[sa.nct=="NCT05646706"]
def rate(d): r=su[(su.dose_mg==d)] if d else su[su.molecule=="placebo"]; return f"{100*r.dys_max.iloc[0]/r.N.iloc[0]:.1f}%" if len(r) else "–"
sheet=Polygon([(7,6),(56,6),(56,29),(52.5,32.5),(7,32.5)],closed=True,fc="white",ec="#cfcdc6",lw=0.6,zorder=3); ax.add_patch(Polygon([(7.6,5.4),(56.6,5.4),(56.6,29),(7.6,29)],fc="#dedbd3",ec="none",zorder=2)); ax.add_patch(sheet)
ax.add_patch(Polygon([(52.5,32.5),(52.5,29),(56,29)],closed=True,fc="#eeece6",ec="#cfcdc6",lw=0.5,zorder=4))
T(9,30.6,"Posted adverse-event table (NCT05646706)",fontsize=4.8,va="top",color=INK2,fontweight="bold",maxw=42)
hdr=["Preferred term","7.2 mg","2.4 mg","Placebo"]; xs=[9,31,39.5,47.5]
for k,hh in enumerate(hdr): T(xs[k],26.0,hh,fontsize=4.6,va="center",color=INK2,fontweight="bold")
ax.plot([9,54],[24.7,24.7],color="#cfcdc6",lw=0.5)
# posted STEP UP table (NCT05646706): sensitive skin 71/1,004, 0/201, 0/201; hyperaesthesia 55/1,004, 1/201, 1/201
rows=[("Nausea","…","…","…"),("Sensitive skin","7.1%","0.0%","0.0%"),("Hyperaesthesia","5.5%","0.5%","0.5%"),("Vomiting","…","…","…")]
HL={"Sensitive skin","Hyperaesthesia"}
for k,rw in enumerate(rows):
    yy=22.4-k*3.6
    if rw[0] in HL: ax.add_patch(Rectangle((8.2,yy-1.5),46.6,3.0,fc="#e3e9f5",ec="none",zorder=3.5))
    for m_,v in enumerate(rw): T(xs[m_],yy,v,fontsize=4.8,va="center",color=INK if rw[0] in HL else MUTED,fontweight="bold" if rw[0] in HL and m_>0 else "normal",zorder=5)
T(31,3.3,"509 trials · 1,741 arms · 5 dose-randomized",fontsize=4.9,color=INK2,ha="center",maxw=50)
# ---------------- column 2: reports ----------------
def form3(ax,x,y,w,h,head,seed=0,front=True,stamp=None):
    ax.add_patch(Rectangle((x+0.8,y-0.8),w,h,fc="#d3d0c8",ec="none",zorder=2))
    ax.add_patch(Polygon([(x,y),(x+w,y),(x+w,y+h-1.8),(x+w-1.8,y+h),(x,y+h)],closed=True,fc="white",ec="#bdbbb4",lw=0.5,zorder=3))
    ax.add_patch(Rectangle((x,y+h-1.7),w-1.8,1.7,fc=head,ec="none",zorder=4))
    if not front: return
    r=np.random.default_rng(seed)
    for j_ in range(6):
        yy=y+h-3.1-j_*1.4; ax.add_patch(Rectangle((x+0.9,yy-0.33),0.66,0.66,fc="white",ec="#9b9993",lw=0.35,zorder=4))
        if j_ in (1,3): ax.plot([x+1.0,x+1.25,x+1.52],[yy,yy-0.28,yy+0.33],color=BAD,lw=0.6,zorder=5)
        ax.plot([x+2.1,x+2.1+r.uniform(0.35,0.85)*(w-3.3)],[yy,yy],color="#c9c7c0",lw=0.7,zorder=4)
    for b_ in range(14): ax.plot([x+1+b_*0.32]*2,[y+0.5,y+1.6],color=INK2,lw=r.choice([0.25,0.5]),zorder=4)   # barcode
    if stamp: ax.add_patch(Circle((x+w-2.4,y+2.2),1.5,fc="none",ec=BAD,lw=0.6,zorder=5)); T(x+w-2.4,y+2.2,stamp,fontsize=3.2,ha="center",va="center",color=BAD,rotation=18,zorder=6)
for k,(xx,yy,head,lab,num) in enumerate([(69,40,"#3C5488","FAERS (USA)","12.67 M reports"),(86,43,"#7E6148","Canada Vigilance","extract to 2024-11"),(103,40,"#B23B2B","JADER (Japan)","1.07 M cases")]):
    for d_ in range(3)[::-1]: form3(ax,xx+d_*0.9,yy+d_*0.9,12.5,15,head,seed=k*3+d_,front=(d_==0),stamp="ADR" if d_==0 else None)
    T(xx+6.5,yy-2.6,lab,fontsize=5.0,ha="center",color=INK,fontweight="bold",maxw=15); T(xx+6.5,yy-5.0,num,fontsize=4.7,ha="center",color=INK2,maxw=15)
tiers=[(29.6,52,42,"12.67 million deduplicated reports","#dfe4ef"),(21.4,42,32,"179,561 single-incretin,\nprimary-suspect reports","#c3cce2"),(13.2,32,24,"with a dysesthesia term:\n1,401 semaglutide\n1,035 tirzepatide","#97a6cb")]
for k,(yy,wt,wb,txt,c) in enumerate(tiers):
    cx=92; hh_=3.9; poly=[(cx-wt/2,yy+hh_),(cx+wt/2,yy+hh_),(cx+wb/2,yy-hh_),(cx-wb/2,yy-hh_)]
    ax.add_patch(Polygon([(px+0.5,py-0.5) for px,py in poly],closed=True,fc="#d3d0c8",ec="none",zorder=1.5))
    grad(ax,Polygon(poly,closed=True,ec="white",lw=0.9),c,"#ffffff",z=2)
    ax.add_patch(Polygon([poly[0],(poly[0][0]+2.0,poly[0][1]),(poly[3][0]+1.2,poly[3][1]),poly[3]],closed=True,fc="white",alpha=0.35,ec="none",zorder=2.6))
    T(cx,yy-0.1,txt,ha="center",va="center",fontsize=4.7,color=INK,zorder=5,maxw=wb-3.0,linespacing=1.12)
T(92,3.0,"adjusted case/non-case model",fontsize=4.9,color=INK2,ha="center",maxw=50)
# ---------------- column 3: prespecified tests ----------------
def pill(x,y,txt,col):
    w=len(txt)*0.95+2.2
    ax.add_patch(FancyBboxPatch((x-w,y-1.25),w,2.5,boxstyle="round,pad=0,rounding_size=1.2",fc=col,ec="none",alpha=0.14,zorder=4))
    T(x-w/2,y,txt,fontsize=4.4,ha="center",va="center",color=col,fontweight="bold",zorder=5)
T(128,57.8,"Fixed sequence",fontsize=5.2,fontweight="bold",color=INK,va="center")
seq=[("H1","Dose–response,\nsemaglutide","supported",OK),("H2","Class beyond\nweight loss","not supported",BAD),
     ("H3","Tirzepatide\nvs semaglutide, trials","nominal",NOM),("H4","Tirzepatide\nvs semaglutide, FAERS","nominal",NOM)]
for k,(h,t,st,col) in enumerate(seq):
    y=51.0-k*10.0
    grad(ax,FancyBboxPatch((128,y-3.8),51,7.6,boxstyle="round,pad=0,rounding_size=1.4",ec="#c9c6bd",lw=0.5),"#ffffff","#f1efe9",z=3)
    ax.add_patch(Circle((131.6,y),2.1,fc=col,ec="none",alpha=0.9,zorder=4)); T(131.6,y,h,fontsize=4.8,ha="center",va="center",color="white",fontweight="bold",zorder=5)
    T(135.0,y,t,fontsize=4.6,va="center",color=INK,linespacing=1.1,zorder=5)
    pill(177.6,y,st,col)
    if k<3:
        ls="-" if k==0 else (0,(1.5,1.2))
        ax.add_patch(FancyArrowPatch((131.6,y-3.9),(131.6,y-6.1),arrowstyle="-|>",mutation_scale=5,lw=0.6,color=INK2 if k==0 else MUTED,ls=ls,zorder=4))
T(134.0,36.0,"H2 failed: H3 and H4 are reported as nominal",fontsize=3.9,color=BAD,va="center",zorder=5)
T(128,13.0,"Outside the sequence",fontsize=5.2,fontweight="bold",color=INK,va="center")
side=[("H6–H7","replication: Japan, Canada","not replicated",BAD),("H8","publicity bias","supported",OK),
      ("B1–B2","dose contrast; rechallenge","post hoc",NOM)]
for k,(h,t,st,col) in enumerate(side):
    y=9.6-k*3.0
    T(128.2,y,h,fontsize=4.4,va="center",color=INK,fontweight="bold"); T(138.0,y,t,fontsize=4.3,va="center",color=INK2)
    T(178.6,y,st,fontsize=4.3,va="center",ha="right",color=col,fontweight="bold")
# ---- QA: every label inside its card and no label-label overlap ----
fig.canvas.draw(); R_=fig.canvas.get_renderer(); inv=ax.transData.inverted()
boxes=[(t,t.get_window_extent(R_).transformed(inv)) for t,_ in TXTS]+[(a,a.get_window_extent(R_).transformed(inv)) for a in ax.texts if a not in [t for t,_ in TXTS] and a.get_text()]
bad=0
for t,bb in boxes:
    if t.get_text()=="a": continue
    inside=any(x0+0.4<=bb.x0 and bb.x1<=x0+55.6 and 1.8<=bb.y0 and bb.y1<=69 for x0,_,_ in cards)
    if not inside: print("OUTSIDE CARD:",repr(t.get_text())); bad+=1
for i_,(t1,b1) in enumerate(boxes):
    for t2,b2 in boxes[i_+1:]:
        if t1.get_text() in ("a",) or t2.get_text() in ("a",): continue
        ox=min(b1.x1,b2.x1)-max(b1.x0,b2.x0); oy=min(b1.y1,b2.y1)-max(b1.y0,b2.y0)
        if ox>0.15 and oy>0.15: print("OVERLAP:",repr(t1.get_text()),"<->",repr(t2.get_text())); bad+=1
print("panel a label QA issues:",bad)
# ---------- b: semaglutide dose ladders ----------
s=rd("fig1b_arms.csv"); g=rd("fig1b_pooled.csv"); h1=TXT["h1"]
axb=fig.add_axes([0.075,0.335,0.34,0.225]); axo=fig.add_axes([0.425,0.335,0.10,0.225],sharey=axb)
LBL={"6065":(1.16,0.0,"left"),"6706":(1.16,0.0,"left"),"9137":(1.16,0.0,"left"),"6013":(1.0,0.55,"center"),"2757":(1.16,-0.22,"left")}
tiers_sc={0:0.12,1:0.5,2:1,3:2.4,4:7.2,5:16}; tiers_or={0:1.0,3:14,5:50}
for ax_,oral,tmap in [(axb,False,tiers_sc),(axo,True,tiers_or)]:
    p=g[g.oral==oral]
    for r_ in p.itertuples():
        if r_.tier in tmap:
            x=tmap[r_.tier]; ax_.fill_between([x/1.22,x*1.22],r_.lo,r_.hi,color=C["semaglutide"],alpha=0.10,lw=0,zorder=0); ax_.plot([x/1.22,x*1.22],[r_.rate]*2,color=C["semaglutide"],lw=1.0,alpha=0.6,zorder=1)
    d=s[s.oral==oral].copy(); d["x"]=np.where(d.molecule=="placebo",0.12 if not oral else 1.0,d.dose_mg)
    for nct,t in d.groupby("nct"):
        t=t.sort_values("x"); ax_.plot(t.x,t.inc,color="#8f8c85",lw=0.7,zorder=2)
        if not oral and len(t)>1:
            dx,dy,ha_=LBL.get(nct[-4:],(1.18,0.0,"left")); ax_.text(t.x.iloc[-1]*dx,t.inc.iloc[-1]+dy,nct[-4:],fontsize=4.4,color=MUTED,va="center",ha=ha_,bbox=dict(fc="white",ec="none",pad=0.3,alpha=0.85),zorder=4)
    ax_.scatter(d.x,d.inc,s=(6+np.sqrt(d.N)*1.5)*(0.55 if oral else 1),c=np.where(d.molecule=="placebo",C["placebo"],C["semaglutide"]),marker="s" if oral else "o",edgecolor="white",lw=0.6,zorder=3)
    ax_.set_xscale("log"); ax_.grid(axis="y",color=GRID,lw=0.5); ax_.set_axisbelow(True); ax_.xaxis.set_minor_locator(mpl.ticker.NullLocator())
axb.set_xlim(0.08,32); axb.set_xticks([0.12,0.5,1,2.4,7.2,16]); axb.set_xticklabels(["PBO","0.5","1","2.4","7.2","16"]); axb.set_xlabel("Subcutaneous dose (mg, log)")
axo.set_xlim(0.6,90); axo.set_xticks([1,14,50]); axo.set_xticklabels(["PBO","14","50"]); axo.set_xlabel("Oral (mg)"); plt.setp(axo.get_yticklabels(),visible=False); axo.spines["left"].set_visible(False); axo.tick_params(axis="y",length=0)
axb.set_ylabel("Participants with a dysesthesia-cluster event (%)"); axb.set_ylim(-0.4,9.5)
letter(axb,"b",-0.24,1.03); title(axb,"Semaglutide dose ladders",y=1.03,x=0.02)
axb.text(0.03,0.97,f"OR per dose tier {h1['OR']:.2f} ({h1['lo']:.2f}–{h1['hi']:.2f}), {pfmt(h1['p'])}",transform=axb.transAxes,va="top",fontsize=5.9)
axb.legend(handles=[Line2D([],[],color="#8f8c85",lw=0.7,marker="o",mfc=C["semaglutide"],mec="white",ms=4,label="arms of one trial (last 4 NCT digits)"),
                    mpl.patches.Patch(color=C["semaglutide"],alpha=0.25,label="pooled rate per tier (Wilson 95% CI)")],loc="upper left",bbox_to_anchor=(0.0,0.90),fontsize=5.2)
# ---------- c: weight loss vs incidence with risk gap ----------
h=rd("fig1c_points.csv"); cv=rd("fig1c_curves.csv")
ax=fig.add_axes([0.65,0.335,0.33,0.225]); letter(ax,"c",-0.2,1.03); title(ax,"Same weight loss, different risk",y=1.03,x=0.0)
ax.fill_between(cv.wl_pct,cv.tirz,cv.glp1,color=C["semaglutide"],alpha=0.07,lw=0,hatch="////",edgecolor=(0.24,0.33,0.53,0.25),zorder=0)
ax.plot(cv.wl_pct,cv.glp1,color=C["semaglutide"],lw=1.2,zorder=2); ax.plot(cv.wl_pct,cv.tirz,color=C["tirzepatide"],lw=1.2,zorder=2)
for mol,d in h.groupby("molecule"):
    ax.scatter(d.wl_pct,d.inc,s=6+np.sqrt(d.N)*1.3,color=C.get(mol,C["other"]),marker=MK.get(mol,"o"),edgecolor="white",lw=0.6,zorder=3)
ax.text(20.3,5.3,"risk gap at\nequal weight loss\nOR 0.06 (0.01–0.22)",fontsize=4.6,color=INK2,ha="center",va="center",bbox=dict(fc="white",ec="#d9d7d0",lw=0.4,pad=1.2,alpha=1.0),zorder=6)
ax.set_xlim(0,23); ax.set_ylim(-0.4,11.6); ax.set_yticks(range(0,11,2)); ax.set_xlabel("Weight loss in arm (%)"); ax.set_ylabel("Participants with event (%)")
ax.grid(axis="y",color=GRID,lw=0.5); ax.set_axisbelow(True)
hd=[Line2D([],[],marker=MK.get(m,"o"),ls="",color=C[m],ms=3.6,label=m) for m in ["semaglutide","tirzepatide","retatrutide","orforglipron","mazdutide","dulaglutide"] if m in set(h.molecule)]+[Line2D([],[],color=C["semaglutide"],lw=1.2,label="model: GLP-1 mono-agonist"),Line2D([],[],color=C["tirzepatide"],lw=1.2,label="model: tirzepatide")]
ax.legend(handles=hd,loc="upper left",ncol=2,fontsize=5.2,handletextpad=0.2,borderaxespad=0.2,labelspacing=0.2,columnspacing=0.8)
# ---------- d: forest with section chips ----------
F=rd("fig1d_forest.csv"); ax=fig.add_axes([0.43,0.035,0.38,0.215]); letter(ax,"d",-0.90,1.03); title(ax,"Trial-model estimates",x=-0.86,y=1.03)
F["sec"]=[0,0,0,0,1,1,2,2,3,3,3,3]; secs={0:("Dose–response",C["semaglutide"]),1:("Class vs weight",BAD),2:("Tirzepatide",C["tirzepatide"]),3:("Exploratory",MUTED)}
n=len(F); zebra(ax,n)
for i,r in enumerate(F.itertuples()):
    y=n-1-i; c=secs[r.sec][1]
    ax.plot([r.lo,r.hi],[y,y],color=c,lw=0.9,solid_capstyle="round"); ax.scatter([r.OR],[y],s=18,marker="s" if r.prereg else "D",color=c if r.prereg else "white",edgecolor=c,lw=0.8,zorder=3)
    ax.text(-0.05,y,r.label.strip(),ha="right",va="center",fontsize=5.6,transform=rail(ax)); ax.text(1.03,y,f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})",ha="left",va="center",fontsize=5.4,color=INK2,transform=rail(ax))
for k_,(lab,c) in secs.items():
    ys=[n-1-i for i in range(n) if F.sec.iloc[i]==k_]; tr=rail(ax)
    ax.add_patch(FancyBboxPatch((-0.86,min(ys)-0.38),0.025,max(ys)-min(ys)+0.76,boxstyle="round,pad=0,rounding_size=0.01",transform=tr,fc=c,ec="none",clip_on=False))
    ax.text(-0.82,max(ys),lab,ha="left",va="center",fontsize=5.3,color=c,transform=tr,fontweight="bold")
ax.axvline(1,color=MUTED,lw=0.6,ls=(0,(2,2))); logax(ax,0.01,10,"Odds ratio (log)",[0.01,0.1,1,10]); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6,n-0.4)
tr=mpl.transforms.blended_transform_factory(ax.transData,ax.transAxes)
ax.annotate("",xy=(0.02,-0.15),xytext=(0.6,-0.15),xycoords=tr,textcoords=tr,arrowprops=dict(arrowstyle="-|>",lw=0.5,color=INK2)); ax.text(0.11,-0.20,"lower risk",fontsize=5.2,color=INK2,ha="center",transform=tr)
ax.annotate("",xy=(9,-0.15),xytext=(1.6,-0.15),xycoords=tr,textcoords=tr,arrowprops=dict(arrowstyle="-|>",lw=0.5,color=INK2)); ax.text(3.8,-0.20,"higher risk",fontsize=5.2,color=INK2,ha="center",transform=tr)
ax.xaxis.set_label_coords(0.5,-0.27)
qa(fig,"Figure 1"); save(fig,"Figure1_v2"); plt.show()
