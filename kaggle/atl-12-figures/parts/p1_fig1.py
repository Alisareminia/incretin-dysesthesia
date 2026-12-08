
# ======================================================================= Figure 1: design (detailed schematic)
def draw_skin(a,x0,y0,w,h):
    ep=13.5
    derm=Rectangle((x0,y0+ep-2.0),w,h-ep+2.0,fc="#f6ebe1",ec="none",zorder=1); a.add_patch(derm)
    for _ in range(46):  # collagen bundles
        sx=RNG.uniform(x0-4,x0+w); sy=RNG.uniform(y0+ep+1,y0+h-1); L=RNG.uniform(5,11); ang=RNG.uniform(-0.5,0.5)
        p=bez((sx,sy),(sx+L*0.33,sy+RNG.uniform(-1.6,1.6)),(sx+L*0.66,sy+RNG.uniform(-1.6,1.6)),(sx+L*np.cos(ang),sy+L*np.sin(ang)),20)
        ln,=a.plot(p[:,0],p[:,1],color="#e2ccb6",lw=RNG.uniform(0.35,0.8),alpha=0.9,zorder=1.2); ln.set_clip_path(derm)
    for _ in range(7):  # fibroblasts
        fx,fy=RNG.uniform(x0+3,x0+w-3),RNG.uniform(y0+ep+5,y0+h-3)
        a.add_patch(Ellipse((fx,fy),3.2,0.75,angle=RNG.uniform(-25,25),fc="#d9b99c",ec="#b98f6e",lw=0.3,zorder=1.5))
    # capillary loop into a papilla
    cx=x0+0.89*w; loop=bez((cx-1.4,y0+h),(cx-1.6,y0+ep+2),(cx+1.6,y0+ep+2),(cx+1.4,y0+h),40)
    a.plot(loop[:,0],loop[:,1],color="#c9624f",lw=1.5,alpha=0.35,zorder=1.6,solid_capstyle="round"); a.plot(loop[:,0],loop[:,1],color="#c9624f",lw=0.35,zorder=1.7)
    # epidermis: basal column cells, spinous polygons, granular, corneum
    dej=lambda x: y0+ep-0.7+0.9*np.cos(2*np.pi*(x-x0-1.0)/6.0)
    xx_=np.linspace(x0,x0+w,160)
    epi=Polygon(np.r_[[[x0,y0],[x0+w,y0]],np.c_[xx_[::-1],dej(xx_[::-1])]],closed=True,fc="#f1dccb",ec="none",zorder=2); a.add_patch(epi)
    xs=np.arange(x0+0.8,x0+w,1.25)
    for i,x in enumerate(xs):
        if i%9==4: # melanocyte with dendrites
            yb=dej(x)-1.0; a.add_patch(Circle((x,yb),0.65,fc="#6e4a35",ec="none",zorder=3.2))
            for ang in (-60,-100,-130): a.plot([x,x+2.2*np.cos(np.radians(ang))],[yb,yb+2.2*np.sin(np.radians(ang))],color="#6e4a35",lw=0.4,zorder=3.1)
        else:
            yb=dej(x)-1.1; sl=np.degrees(np.arctan((dej(x+0.05)-dej(x-0.05))/0.1))
            a.add_patch(Ellipse((x,yb),1.05,2.1,angle=sl,fc="#e9c6ad",ec="#d5a88a",lw=0.25,zorder=3))
            a.add_patch(Ellipse((x,yb+0.15),0.45,0.8,angle=sl,fc="#b48a70",ec="none",alpha=0.6,zorder=3.05))
    for row,yy in enumerate(np.arange(y0+ep-3.4,y0+3.6,-1.85)):
        sh=0.9 if row%2 else 0
        for x in np.arange(x0+0.4+sh,x0+w,1.9):
            hw=0.95+0.06*row; hh=0.85-0.045*row
            pts=[(x+hw*np.cos(t)+RNG.uniform(-0.1,0.1),yy+hh*np.sin(t)+RNG.uniform(-0.08,0.08)) for t in np.linspace(0,2*np.pi,7)[:-1]]
            pg=Polygon(pts,closed=True,fc="#f3e0d0" if row<4 else "#efd7c6",ec="#d9b8a0",lw=0.25,zorder=3); a.add_patch(pg); pg.set_clip_path(epi)
            if row<4: a.add_patch(Circle((x,yy),0.23,fc="#b98f74",ec="none",zorder=3.1))
            elif row==4:
                for k in range(3): a.add_patch(Circle((x+RNG.uniform(-.5,.5),yy+RNG.uniform(-.3,.3)),0.09,fc="#8a6a55",ec="none",zorder=3.1))
    for k in range(6): a.plot([x0,x0+w],[y0+0.35+0.45*k]*2,color="#dcbfa8" if k%2 else "#e8d2c0",lw=0.5,zorder=3.3)
    a.plot(np.linspace(x0,x0+w,80),y0+0.1*np.sin(np.linspace(0,30,80)),color="#c9a589",lw=0.4,zorder=3.4)
    a.plot(xx_,dej(xx_),color="#cfa98c",lw=0.4,zorder=3.3)
    # hair follicle with sebaceous gland; lanceolate endings palisade the follicle below the gland
    fx,fy=x0+0.40*w,y0; bx,by=x0+0.28*w,y0+h-6.5; L=np.hypot(bx-fx,by-fy); u=np.array([bx-fx,by-fy])/L; nr=np.array([-u[1],u[0]])
    P=lambda s_,o: np.array([fx,fy])+u*s_+nr*o; ss=np.linspace(0,L-1.2,30)
    band=lambda o1,o2,**kw: a.add_patch(Polygon([P(t,o1) for t in ss]+[P(t,o2) for t in ss[::-1]],closed=True,**kw))
    band(-1.25,1.25,fc="#ecd0bb",ec="#cfa184",lw=0.3,zorder=3.45); band(-0.65,0.65,fc="#f5e5d4",ec="none",zorder=3.46)
    a.add_patch(Ellipse(P(L-0.6,0),2.9,2.5,angle=np.degrees(np.arctan2(u[1],u[0])),fc="#e0b496",ec="#b98668",lw=0.35,zorder=3.47))
    a.add_patch(Ellipse(P(L-0.2,0),1.1,0.9,fc="#f1cdbf",ec="#c58f7b",lw=0.25,zorder=3.48))
    a.add_patch(Polygon([P(-1.2,-0.3),P(L-1.2,-0.3),P(L-1.2,0.3),P(-1.2,0.3)],closed=True,fc="#5a3d2c",ec="none",zorder=3.49))
    q_=np.array([P(0.53*L,-1.3),P(0.53*L,-1.25)-nr*0.5]); a.plot(*np.array([P(0.54*L,-1.2),P(0.55*L,-1.9)]).T,color="#c9a96a",lw=1.0,zorder=3.43)
    sg=Ellipse(P(0.56*L,-2.3),2.6,1.8,angle=np.degrees(np.arctan2(u[1],u[0])),fc="#f4e6bd",ec="#c9a96a",lw=0.35,zorder=3.44); a.add_patch(sg)
    for _ in range(6): a.add_patch(Circle(P(0.56*L,-2.3)+RNG.uniform(-0.8,0.8,2),0.26,fc="#fffaf0",ec="#dcc58f",lw=0.18,zorder=3.445)).set_clip_path(sg)
    for t in np.linspace(0.68*L,0.82*L,4):
        for o in (-1.45,1.45): q=np.array([P(t-0.7,o),P(t+0.7,o)]); a.plot(q[:,0],q[:,1],color=BLUE,lw=0.5,zorder=3.6,solid_capstyle="round")
    a.add_patch(Rectangle((x0,y0),w,h,fill=False,ec="#c7b29d",lw=0.4,zorder=3.5))
    # free nerve endings (C fibres) and an encapsulated A-beta ending
    trunk=bez((x0+w*0.70,y0+h),(x0+w*0.67,y0+h-6),(x0+w*0.75,y0+ep+4),(x0+w*0.70,y0+ep+1),30)
    a.plot(trunk[:,0],trunk[:,1],color=RED,lw=0.75,zorder=4)
    tx,ty=trunk[-1]
    for dx,top in [(-3.6,y0+4.4),(-1.2,y0+3.7),(1.2,y0+4.6),(3.2,y0+4.0)]:
        br=bez((tx,ty),(tx+dx*0.3,ty-3),(tx+dx*0.8,top+3),(tx+dx,top),20); a.plot(br[:,0],br[:,1],color=RED,lw=0.45,zorder=4.1)
        for f in (0.55,0.78): a.add_patch(Circle(br[int(f*19)],0.15,fc=RED,ec="none",zorder=4.15))
        a.add_patch(Circle((tx+dx,top),0.26,fc=RED,ec="none",zorder=4.2))
    ab=bez((x0+w*0.46,y0+h),(x0+w*0.44,y0+h-6),P(0.86*L,2.6)+np.array([1.2,1.5]),P(0.84*L,1.5),30)
    myelin_fibre(a,ab,BLUE,lw=0.55,width=0.55)
    return trunk,ab,P(0.74*L,1.45)

def draw_drg(a,cx,cy,w,h):
    cap=Ellipse((cx,cy),w,h,fc="#efe4d0",ec="#8c7f68",lw=0.7,zorder=2); a.add_patch(cap)
    a.add_patch(Ellipse((cx,cy),w+1.3,h+1.3,fill=False,ec="#b9ab90",lw=0.35,ls=(0,(1.5,1)),zorder=2))
    stipple(a,cap,520,(cx-w/2,cx+w/2,cy-h/2,cy+h/2),"#d3c3a4",s=0.22)
    # fibre tract along the lower half
    for k,dy in enumerate(np.linspace(2.2,4.6,4)):
        p=bez((cx-w/2-1,cy+dy),(cx-w/4,cy+dy+0.6),(cx+w/4,cy+dy-0.4),(cx+w/2+1,cy+dy-0.8),30)
        a.plot(p[:,0],p[:,1],color="#cdbb98",lw=0.5,zorder=2.5)
    neur=[(-8.5,-2.2,1.55,RED),(-4.5,-4.6,1.35,RED),(-1.5,-1.0,2.6,BLUE),(3.6,-4.2,1.5,RED),(6.6,-1.0,1.4,RED),(9.3,-3.8,2.2,BLUE),
          (-6.4,1.6,1.25,RED),(0.6,-5.6,1.2,RED),(4.2,1.1,1.3,RED),(-10.2,1.4,1.9,BLUE)]
    for dx,dy,r,c in neur: soma(a,cx+dx,cy+dy,r,c)
    # T-junction of one nociceptor
    sx,sy=cx+3.6,cy-4.2+1.5; a.plot([sx,sx+0.3],[sy,cy+3.0],color=RED,lw=0.55,zorder=4.5)
    return cap

def butterfly(cx,cy,s=1.0):
    P=[(0,-1.0),(-1.0,-1.8),(-2.6,-4.6),(-3.6,-7.2),(-4.7,-7.7),(-4.5,-5.8),(-3.7,-3.0),(-4.3,-0.8),(-6.2,1.0),(-7.1,3.2),(-6.4,5.6),(-4.0,6.3),
       (-2.1,4.3),(-1.0,1.8),(0,1.6)]
    full=P+[(-x,y) for x,y in P[::-1]][1:]
    return [(cx+s*x,cy+s*y) for x,y in full]

def draw_cord(a,cx,cy):
    wm=Ellipse((cx,cy),31,24,fc="#f5f0e7",ec="#8c7f68",lw=0.7,zorder=2); a.add_patch(wm)
    stipple(a,wm,1400,(cx-16,cx+16,cy-12,cy+12),"#d9cfbd",s=0.18)
    a.add_patch(Ellipse((cx,cy),32.4,25.4,fill=False,ec="#cbb9a0",lw=0.35,zorder=2))
    g=Polygon(butterfly(cx,cy,1.25),closed=True,fc="#e4d6bd",ec="#a9977a",lw=0.45,zorder=3,joinstyle="round"); a.add_patch(g)
    stipple(a,g,300,(cx-10,cx+10,cy-10,cy+9),"#cbb994",s=0.3,z=3.1)
    for sx in (-1,1):
        lam=Ellipse((cx+sx*5.2,cy-9.4),5.0,4.4,angle=sx*-30,fc="#f0cf86",ec="none",alpha=0.85,zorder=3.2); a.add_patch(lam); lam.set_clip_path(g)
        for k in range(4): a.add_patch(Circle((cx+sx*(4.0+0.55*k)+RNG.uniform(-.3,.3),cy-7.6-0.3*k),0.5,fc=GOLD,ec="white",lw=0.25,zorder=3.4))
    for sx in (-1,1):
        for ww,hh in [(8.0,7.0),(10.6,9.4)]:
            ar=Ellipse((cx+sx*5.2,cy-9.2),ww,hh,angle=sx*-30,fill=False,ec="#b5a07a",lw=0.3,ls=(0,(1.6,1.2)),zorder=3.15); a.add_patch(ar); ar.set_clip_path(g)
        for dx,dy,r in [(6.6,4.4,0.8),(7.6,2.7,0.7),(5.4,5.8,0.7)]: soma(a,cx+sx*dx,cy+dy,r,BLUE,glia=False,z=3.4)
    a.plot([cx,cx],[cy-12,cy-1.6],color="#c2b398",lw=0.4,zorder=3)
    a.add_patch(Circle((cx,cy+0.1),0.55,fc="white",ec="#a9977a",lw=0.4,zorder=3.5))
    a.plot([cx,cx],[cy+8,cy+12],color="#c2b398",lw=0.5,zorder=3)  # ventral fissure
    return g

def draw_tg(a,cx,cy):
    th=np.linspace(np.pi*0.95,np.pi*2.05,60); outer=[(cx+13*np.cos(t),cy+6.5*np.sin(t)+2.5) for t in th]
    inner=[(cx+8.5*np.cos(t),cy+2.2*np.sin(t)+2.5) for t in th[::-1]]
    tg=Polygon(outer+inner,closed=True,fc="#efe4d0",ec="#8c7f68",lw=0.6,zorder=2); a.add_patch(tg)
    stipple(a,tg,260,(cx-14,cx+14,cy-6,cy+4),"#d3c3a4",s=0.22)
    for dx,dy,r,c in [(-9,-0.2,1.0,RED),(-5.5,-2.6,1.2,BLUE),(-1.5,-3.4,1.0,RED),(2.5,-3.3,1.25,RED),(6.2,-2.5,1.0,BLUE),(9.6,-0.6,1.0,RED)]:
        soma(a,cx+dx,cy+dy,r,c)
    for k,(ex,ey,lab) in enumerate([(-9.0,-0.5,"V1"),(-7.0,2.6,"V2"),(-3.2,4.4,"V3")]):
        x1,y1=cx-11.6+1.6*k,cy+2.2+0.9*k; br=bez((x1,y1),(x1-2,y1+0.5),(x1+ex*0.6,y1+ey*0.6),(x1+ex,y1+ey),20)
        a.plot(br[:,0],br[:,1],color="#cdbb98",lw=1.6,zorder=1.8,solid_capstyle="round"); a.plot(br[:,0],br[:,1],color=RED,lw=0.4,zorder=1.9)
        a.text(x1+ex-0.6,y1+ey+0.2,lab,fontsize=4.6,color=INK2,ha="right",va="center")
    return tg

def draw_hindbrain(a,x0,y0):
    # sagittal mouse hindbrain: cerebellum with folia over the brainstem; dorsal vagal complex at the obex
    cb=Ellipse((x0+12,y0+7),20,13,fc="#efe6d8",ec="#8c7f68",lw=0.6,zorder=2); a.add_patch(cb)
    for ang in np.linspace(196,344,16):  # folia along the rim
        t=np.radians(ang); a.add_patch(Circle((x0+12+8.6*np.cos(t),y0+7+5.6*np.sin(t)),1.15,fc="#efe6d8",ec="#b9a888",lw=0.35,zorder=1.95))
    for k in range(9): a.plot([x0+12,x0+12+8.6*np.cos(np.radians(195+18*k))],[y0+8,y0+8+5.9*np.sin(np.radians(195+18*k))],color="#d8c9ae",lw=0.45,zorder=2.1)
    bs=[(x0-2,y0+12),(x0+8,y0+12.2),(x0+16,y0+13.4),(x0+24,y0+16.2),(x0+28,y0+19),(x0+27,y0+23),(x0+18,y0+22.6),(x0+8,y0+21.5),(x0-2,y0+21)]
    bp=Polygon(bs,closed=True,fc="#f3ece1",ec="#8c7f68",lw=0.6,zorder=1.9,joinstyle="round"); a.add_patch(bp)
    stipple(a,bp,380,(x0-2,x0+28,y0+12,y0+23),"#d9cfbd",s=0.2,z=2)
    a.plot([x0+6,x0+14,x0+21],[y0+13.0,y0+13.6,y0+15.4],color="white",lw=1.3,zorder=2.3)  # fourth ventricle
    dvc=Ellipse((x0+22.5,y0+17.1),5.6,2.6,angle=24,fc="#9fd3c9",ec=TEAL,lw=0.5,zorder=3); a.add_patch(dvc)
    for k in range(5): a.add_patch(Circle((x0+20.6+0.9*k,y0+16.3+0.42*k+RNG.uniform(-.3,.3)),0.42,fc=TEAL,ec="white",lw=0.2,zorder=3.2))
    return dvc

def draw_medulla(a,cx,cy,W=12.0,Hh=9.0):
    """mouse caudal medulla, coronal, at the level of the area postrema (dorsal up)"""
    t=np.linspace(0,2*np.pi,200)
    ux=W*np.sign(np.cos(t))*np.abs(np.cos(t))**0.8; vy=Hh*np.sign(np.sin(t))*np.abs(np.sin(t))**0.9
    vy=vy+1.0*np.exp(-(ux/2.0)**2)*(np.sin(t)<0)
    med=Polygon(np.c_[cx+ux,cy+vy],closed=True,fc="#f5f0e7",ec="#8c7f68",lw=0.7,zorder=2,joinstyle="round"); a.add_patch(med)
    stipple(a,med,900,(cx-W,cx+W,cy-Hh,cy+Hh),"#d9cfbd",s=0.18)
    a.add_patch(Ellipse((cx,cy),2*W+1.3,2*Hh+1.3,fill=False,ec="#cbb9a0",lw=0.3,zorder=1.9))
    a.add_patch(Polygon([(cx-0.55,cy+Hh+0.2),(cx,cy+Hh-2.2),(cx+0.55,cy+Hh+0.2)],closed=True,fc="white",ec="#c2b398",lw=0.4,zorder=2.2))
    a.plot([cx,cx],[cy-Hh+3.0,cy+Hh-2.2],color="#d2c5ac",lw=0.35,zorder=2.1)
    for sx in (-1,1):
        a.add_patch(Ellipse((cx+sx*2.1,cy+6.6),3.4,2.4,fc="#efe8da",ec="#c4b394",lw=0.35,zorder=2.2))       # pyramid
        ox=np.linspace(0,3.4,50); a.plot(cx+sx*(1.5+ox),cy+3.6+0.4*np.sin(ox*6.5),color="#b5a07a",lw=0.5,zorder=2.25)   # inferior olive
        a.add_patch(Ellipse((cx+sx*8.6,cy-0.6),3.4,5.2,fc="#e9e0cf",ec="#c4b394",lw=0.3,zorder=2.2))       # spinal trigeminal nucleus
        g=Ellipse((cx+sx*3.7,cy-4.4),4.8,3.1,angle=sx*22,fc="#e4d6bd",ec="#a9977a",lw=0.45,zorder=2.4); a.add_patch(g)   # NTS
        stipple(a,g,40,(cx+sx*3.7-2.5,cx+sx*3.7+2.5,cy-6,cy-2.8),"#cbb994",s=0.25,z=2.41)
        a.add_patch(Circle((cx+sx*5.1,cy-4.0),0.62,fc="#efe8da",ec="#a9977a",lw=0.3,zorder=2.45))           # solitary tract
        a.add_patch(Ellipse((cx+sx*2.0,cy-1.9),2.7,1.3,angle=sx*-10,fc="#e0d2b8",ec="#a9977a",lw=0.4,zorder=2.4))   # DMV
        a.add_patch(Circle((cx+sx*1.4,cy+0.3),1.05,fc="#e4d6bd",ec="#a9977a",lw=0.4,zorder=2.4))           # XII
        for dx,dy in [(2.9,-4.7),(4.0,-4.9),(3.4,-3.8)]: soma(a,cx+sx*dx,cy+dy,0.4,TEAL,glia=False,z=2.6)
        for dx,dy in [(1.6,-1.9),(2.4,-2.0)]: soma(a,cx+sx*dx,cy+dy,0.38,"#9c8f76",glia=False,z=2.6)
        soma(a,cx+sx*1.4,cy+0.3,0.45,"#9c8f76",glia=False,z=2.6)
    ap=Ellipse((cx,cy-Hh+1.5),5.0,2.7,fc="#d5ebe6",ec=TEAL,lw=0.5,zorder=2.5); a.add_patch(ap)   # area postrema
    for dx,dy in [(-1.4,-0.2),(-0.4,0.4),(0.6,-0.4),(1.5,0.2)]: soma(a,cx+dx,cy-Hh+1.5+dy,0.4,TEAL,glia=False,z=2.6)
    a.add_patch(Circle((cx,cy-4.0),0.42,fc="white",ec="#a9977a",lw=0.35,zorder=2.5))   # central canal
    return dict(ap=(cx+2.5,cy-Hh+1.4),nts=(cx+6.0,cy-5.0),dmv=(cx+3.3,cy-1.9),xii=(cx+2.4,cy+0.4),edge=(cx-W+0.4,cy-2.0))

def draw_islet(a,cx,cy,R=7.5):
    box=FancyBboxPatch((cx-15,cy-10.5),30,21,boxstyle="round,pad=0,rounding_size=2.5",fc="#f5e6de",ec="#c98f7a",lw=0.5,zorder=1.5); a.add_patch(box)
    for _ in range(16):  # acinar rosettes
        ax_,ay=RNG.uniform(cx-14,cx+14),RNG.uniform(cy-9.5,cy+9.5)
        if np.hypot(ax_-cx,ay-cy)<R+2.2: continue
        for t in np.linspace(0,2*np.pi,7)[:-1]:
            w=Wedge((ax_,ay),1.9,np.degrees(t)+4,np.degrees(t)+56,width=1.35,fc="#ecd0c3",ec="#d6a994",lw=0.25,zorder=1.7); a.add_patch(w); w.set_clip_path(box)
            a.add_patch(Circle((ax_+1.25*np.cos(t+0.5),ay+1.25*np.sin(t+0.5)),0.18,fc="#a8705c",ec="none",zorder=1.8))
    isl=Circle((cx,cy),R,fc="#fbf3ee",ec="#b97a66",lw=0.55,zorder=2); a.add_patch(isl)
    cap=bez((cx-R,cy+2),(cx-2,cy-3),(cx+2,cy+4),(cx+R,cy-1.5),40); ln,=a.plot(cap[:,0],cap[:,1],color="#c9624f",lw=1.2,alpha=0.35,zorder=2.1); ln.set_clip_path(isl)
    pts=[]
    for _it in range(30000):
        if len(pts)>=44: break
        p=RNG.uniform(-R+0.9,R-0.9,2)
        if np.hypot(*p)<R-0.9 and all(np.hypot(*(p-q))>1.55 for q in pts): pts.append(p)
    for p in pts:
        rr_=RNG.random(); col=RED if rr_<0.55 else (GREY if rr_<0.9 else "#8e6fa8")   # human islet: beta ~55%, alpha ~35%, delta ~10%, intermingled
        a.add_patch(Circle((cx+p[0],cy+p[1]),0.72,fc=col,ec="white",lw=0.25,zorder=2.5))
        a.add_patch(Circle((cx+p[0],cy+p[1]),0.24,fc="white",alpha=0.3,ec="none",zorder=2.6))
    return isl

def mini_ax(fig,x,y,w,h):
    m=ax_mm(fig,x,y,w,h); m.set_xticks([]); m.set_yticks([]); [s.set_visible(False) for s in m.spines.values()]; m.patch.set_alpha(0); return m

def fig1():
    H=158; fig=plt.figure(figsize=(183*MM,H*MM)); a=canvas(fig,H)
    letter(fig,"a",0,0,"Tissues of the pain pathway, positive controls and datasets")
    # ---- skin
    trunk,ab,lanc=draw_skin(a,10,12,32,34)
    a.text(26,9.3,"Skin",ha="center",fontsize=6.8,fontweight="bold")
    for (yy,t) in [(13.0,"stratum\ncorneum"),(19.5,"keratino-\ncytes"),(25.0,"basal layer,\nmelanocyte"),(36,"dermis")]:
        a.text(9.2,yy,t,ha="right",va="center",fontsize=4.4,color=INK2,linespacing=0.95)
    leader(a,(trunk[-1][0]+3.2,16.0),(43.5,14.5),"free nerve endings\n(C fibres)",ha="left",col=RED)
    leader(a,lanc,(9.2,31.0),"lanceolate\nendings (Aβ),\nhair follicle",ha="right",col=BLUE,fs=4.4)
    # ---- peripheral nerve to DRG
    nerve_pts=bez((trunk[0][0],trunk[0][1]),(trunk[0][0]+2,57),(44,46),(64,36),60)
    a.plot(nerve_pts[:,0],nerve_pts[:,1],color="#e6dccb",lw=5.5,zorder=1,solid_capstyle="round")
    a.plot(nerve_pts[:,0],nerve_pts[:,1],color="#cfc2aa",lw=0.4,zorder=1.1)
    a.plot(nerve_pts[:,0],nerve_pts[:,1]-0.6,color=RED,lw=0.6,zorder=1.3)
    abp=bez((ab[0][0],ab[0][1]),(ab[0][0]+1,55),(46,46.5),(64,37.2),60); myelin_fibre(a,abp,BLUE,lw=0.5,width=0.5,z=1.4)
    a.text(47,52.2,"peripheral nerve",fontsize=4.6,color=INK2,rotation=-24,ha="center",va="center")
    # ---- DRG
    draw_drg(a,78,33,27,19)
    a.text(78,21.0,"Dorsal root ganglion",ha="center",fontsize=6.8,fontweight="bold")
    leader(a,(88.4,30.2),(95.5,22.6),"satellite glia",ha="left")
    # dorsal root into cord
    root=bez((91.5,31),(98,29.5),(104,25.5),(111.5,24.8),40); a.plot(root[:,0],root[:,1],color="#e6dccb",lw=3.5,zorder=1.5,solid_capstyle="round")
    a.plot(root[:,0],root[:,1],color=RED,lw=0.6,zorder=1.6); a.text(102.6,30.6,"dorsal root",fontsize=4.6,color=INK2,rotation=-15,ha="center",va="center")
    # ---- spinal cord
    draw_cord(a,124,34)
    a.text(124,19.0,"Spinal cord",ha="center",fontsize=6.8,fontweight="bold")
    leader(a,(119.0,25.2),(113.0,16.0),"laminae I–II",ha="right")
    leader(a,(136.5,38.5),(141.0,44.0),"white matter",ha="left")
    # ascending projection to hindbrain
    # ---- mouse caudal medulla: dorsal vagal complex
    V=draw_medulla(a,163.5,21.5)
    asc=bez((131,24.5),(137,15),(145,14),V["edge"],40); a.plot(asc[:,0],asc[:,1],color=MUTED,lw=0.6,ls=(0,(2.2,1.6)),zorder=1)
    a.text(163.5,5.2,"Hindbrain (mouse)",ha="center",fontsize=6.8,fontweight="bold")
    a.text(163.5,8.3,"dorsal vagal complex, coronal",ha="center",fontsize=4.6,color=INK2)
    for key,yy,t,c in [("ap",12.2,"AP",TEAL),("nts",16.4,"NTS",TEAL),("dmv",20.6,"DMV",INK2),("xii",24.8,"XII",INK2)]:
        leader(a,V[key],(177.6,yy),t,fs=4.8,col=c)
    # ---- trigeminal ganglion
    draw_tg(a,80,66)
    a.text(80,76.8,"Trigeminal ganglion",ha="center",fontsize=6.8,fontweight="bold")
    # ---- islet
    draw_islet(a,163,62)
    a.text(163,49.0,"Pancreatic islet",ha="center",fontsize=6.8,fontweight="bold")
    for (dx,dy,t,ha) in [(2.2,1.0,"β",None),(6.6,-4.2,"α",None)]:
        pass
    leader(a,(161.6,60.8),(146.5,57.0),"β cells",ha="right",col=RED); leader(a,(169.6,57.2),(178.5,49.8),"α",ha="center")
    leader(a,(152.2,69.5),(146.5,72.5),"acinar tissue",ha="right")
    # ---- dataset tags
    tag(a,26,48.5,[("Human skin",1),(f"GSE130973 · {fmt(NN['GSE130973'])} cells",0)])
    tag(a,78,45.0,[("Human DRG",1),(f"3 snRNA-seq · {fmt(NN['GSE168243']+NN['GSE201586']+NN['GSE310000'])} nuclei",0),(f"single-soma · {fmt(NN['GSE249746 (soma)'])} neurons",0),
                   ("Macaque · mouse · guinea pig",1),(f"one pipeline · {fmt(NJ['macaque']+NJ['mouse']+NJ['guinea pig'])} nuclei",0)])
    tag(a,124,52.5,[("Human spinal cord",1),(f"GSE190442 · {fmt(NN['GSE190442'])} nuclei",0)])
    tag(a,97,63.5,[("Human and mouse TG",1),(f"GSE197289 · {fmt(NN['GSE197289'])} + {fmt(NC['GSE197289 mouse TG'])}",0)],ha="left")
    tag(a,163.5,35.5,[("Positive control",1),(f"GSE168737 · {fmt(NC['GSE168737 mouse hindbrain'])} nuclei",0)])
    tag(a,163,76.0,[("Positive controls",1),(f"human GSE202491 · {fmt(NN['GSE202491'])}",0),(f"mouse GSE313095 · {fmt(NC['GSE313095 mouse islet'])}",0)])
    tag(a,32,62.0,[("Neuronal control (mouse)",1),(f"nodose GSE185173 · {fmt(NC['GSE185173 mouse nodose'])} cells",0)])
    # ---- key
    ky=88.5
    items=[("c",RED,"nociceptor / β cell"),("c",BLUE,"other sensory neuron"),("c",GOLD,"dorsal-horn neuron"),("c",TEAL,"Glp1r hindbrain neuron"),
           ("c",GREY,"α cell"),("c","#8e6fa8","δ cell"),("l",RED,"C fibre"),("m",BLUE,"myelinated Aβ fibre")]
    x=6
    for kind,c,t in items:
        if kind=="c": a.add_patch(Circle((x,ky),0.95,fc=c,ec="white",lw=0.3))
        elif kind=="l": a.plot([x-1.6,x+1.2],[ky,ky],color=c,lw=0.7)
        else: myelin_fibre(a,np.c_[np.linspace(x-2,x+1.6,20),np.full(20,ky)],c,lw=0.5,seg=1.0,gap=0.4,width=0.5)
        a.text(x+2.2,ky,t,va="center",fontsize=5.0,color=INK2); x+=2.6+len(t)*1.02+4.2
    a.plot([2,181],[92.5,92.5],color="#e3dfd6",lw=0.5)
    # ======================== b: decision rule with mini-graphics
    letter(fig,"b",0,95,"Prespecified decision rule, controls and robustness criteria")
    y0=102; h=50; bw=32.6; gap=4.0
    titles=["Detection","Background","Call","Controls","Robustness"]
    caps=["≥1 UMI per cell; rate fitted on\nsequencing depth and read at\nthe compartment's median",
          "50 genes restricted to other\norgans; their 95th percentile\nis the threshold",
          "receptor above threshold\nand ≥10 detecting cells;\nFirth odds ratio for enrichment",
          "16 DRG GPCRs (sensitivity);\nislet β cells thinned to DRG\ndepth; mouse hindbrain",
          "each call retested; robust\nonly if all six hold"]
    for i in range(5):
        x=2+i*(bw+gap)
        a.add_patch(FancyBboxPatch((x,y0),bw,h,boxstyle="round,pad=0,rounding_size=1.8",fc="#fbeee9" if i==2 else PAPER,ec="#b9b3a7",lw=0.5))
        a.add_patch(Circle((x+3.2,y0+3.4),1.9,fc=INK2 if i!=2 else RED,ec="none")); a.text(x+3.2,y0+3.45,str(i+1),color="white",fontsize=5.6,fontweight="bold",ha="center",va="center")
        a.text(x+6.2,y0+3.45,titles[i],fontsize=6.4,fontweight="bold",va="center")
        a.text(x+bw/2,y0+h-2.2,caps[i],ha="center",va="bottom",fontsize=4.9,color=INK2,linespacing=1.25)
        if i<4: a.add_patch(FancyArrowPatch((x+bw+0.3,y0+22),(x+bw+gap-0.3,y0+22),arrowstyle="-|>",mutation_scale=6,color=INK2,lw=0.6))
    # 1 detection: cells grid + logistic depth model
    x=2; m=mini_ax(fig,x+3,y0+7,bw-6,12); m.set_xlim(0,10); m.set_ylim(0,4.4)
    for r in range(4):
        for c in range(10):
            det=(r*10+c) in (3,17,22,31,38); m.add_patch(Circle((c+0.5,r+0.6),0.36,fc=RED if det else "#e5e0d6",ec="white" if det else "#cfc8ba",lw=0.3))
    m.text(10,4.25,"5 of 40 cells detect",ha="right",fontsize=4.4,color=INK2)
    m=ax_mm(fig,x+6.5,y0+22.5,bw-9,13); m.patch.set_alpha(0); xx=np.linspace(6,10,60); m.plot(xx,1/(1+np.exp(-(xx-8.6)*1.6)),color=RED,lw=0.8)
    m.axvline(8.0,color=INK2,lw=0.5,ls=(0,(2,1.5))); m.scatter([8.0],[1/(1+np.exp(-(8.0-8.6)*1.6))],s=10,color=RED,zorder=4,edgecolor="white",lw=0.4)
    m.set_xticks([]); m.set_yticks([]); m.set_xlabel("log depth",fontsize=4.4,labelpad=1); m.set_ylabel("P(detect)",fontsize=4.4,labelpad=1)
    m.text(8.05,0.93,"median",fontsize=4.2,color=INK2,ha="left",va="top")
    # 2 background: off-target density + percentile
    x=2+(bw+gap); m=ax_mm(fig,x+4,y0+9,bw-8,24); m.patch.set_alpha(0); g=np.linspace(-6,0,200); d=stats.norm.pdf(g,-3.6,0.9)
    m.fill_between(g,d,color="#d8d2c6",lw=0); m.plot(g,d,color=XC,lw=0.6)
    rug=RNG.normal(-3.6,0.9,50); m.scatter(rug,np.full(50,-0.03),marker="|",s=8,color=XC,lw=0.4,clip_on=False)
    p95=-3.6+1.645*0.9; m.axvline(p95,color=INK,lw=0.8); m.text(p95+0.12,0.40,"95th\npercentile",fontsize=4.4,va="top")
    m.set_yticks([]); m.set_xticks([]); m.set_xlabel("detection of 50 off-target genes",fontsize=4.4,labelpad=1.5); m.spines["left"].set_visible(False); m.set_ylim(-0.06,0.5)
    # 3 call: receptor vs threshold
    x=2+2*(bw+gap); m=ax_mm(fig,x+5,y0+8,bw-10,25); m.patch.set_alpha(0); m.set_xlim(-0.6,1.6); m.set_ylim(0,1)
    m.axhline(0.52,color=INK,lw=0.8); m.text(1.62,0.54,"threshold",fontsize=4.4,ha="right",va="bottom")
    m.bar([0,1],[0.82,0.22],width=0.55,color=[RED,"#e3ddd2"],edgecolor=[RED,XC],lw=0.4)
    m.text(0,0.86,"called",ha="center",fontsize=4.8,color=RED,fontweight="bold"); m.text(1,0.26,"not called",ha="center",fontsize=4.8,color=INK2)
    m.set_xticks([]); m.set_yticks([]); m.set_ylabel("depth-adjusted detection",fontsize=4.4,labelpad=1)
    # 4 controls: 7TM receptor glyph, thinning glyph
    x=2+3*(bw+gap); m=mini_ax(fig,x+2,y0+7,bw-4,27); m.set_xlim(0,30); m.set_ylim(27,0)
    m.add_patch(Rectangle((1,4.5),12,3.2,fc="#efe1c9",ec="none"));
    zz=[];
    for k in range(7): zz+= [(1.9+1.6*k,3.2),(1.9+1.6*k,9.0)] if k%2==0 else [(1.9+1.6*k,9.0),(1.9+1.6*k,3.2)]
    zz=np.array(zz); m.plot(zz[:,0],zz[:,1],color=BLUE,lw=0.9,solid_joinstyle="round")
    m.text(15,6.1,"16 known\nDRG GPCRs",fontsize=4.7,va="center",color=INK2)
    for k,(al,lab) in enumerate([(1.0,"native"),(0.45,"thinned")]):
        for j in range(9):
            m.add_patch(Circle((2+1.35*(j%3)+k*7,13.5+1.35*(j//3)),0.5,fc=RED,alpha=al if j%3!=1 or k==0 else 0.12,ec="none"))
        m.text(3.3+k*7,18.6,lab,fontsize=4.2,ha="center",color=INK2)
    m.annotate("",xy=(8.4,14.8),xytext=(6.4,14.8),arrowprops=dict(arrowstyle="-|>",lw=0.5,color=INK2,mutation_scale=5))
    m.text(15,15.2,"islet β cells\nat DRG depth",fontsize=4.7,va="center",color=INK2)
    m.add_patch(Ellipse((4.5,23.5),6.5,3.6,fc="#efe6d8",ec="#8c7f68",lw=0.4)); m.add_patch(Circle((6.4,24.2),0.65,fc=TEAL,ec="none"))
    m.text(15,23.6,"mouse hindbrain\nand islets",fontsize=4.7,va="center",color=INK2)
    # 5 robustness checklist
    x=2+4*(bw+gap); m=mini_ax(fig,x+2.5,y0+7,bw-5,27); m.set_xlim(0,30); m.set_ylim(27,0)
    crit=[("a","≥2 UMI per cell"),("b","99th percentile"),("c","each organ left out"),("d","≥half of samples"),("e","ambient RNA"),("f","3 cluster resolutions")]
    for k,(l,t) in enumerate(crit):
        yy=2.2+4.3*k; m.add_patch(FancyBboxPatch((0.6,yy-1.25),2.5,2.5,boxstyle="round,pad=0,rounding_size=0.5",fc="white",ec=TEAL,lw=0.6))
        m.text(1.85,yy+0.05,l,ha="center",va="center",fontsize=4.6,color=TEAL,fontweight="bold"); m.text(4.3,yy,t,va="center",fontsize=4.8,color=INK2)
    save(fig,"Fig1")
