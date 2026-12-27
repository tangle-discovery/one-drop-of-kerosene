import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('panel',cut='y:0')
# Interface panel over the turbopump, inlet stubs, control valve block, cartridge manifold. Outline, openings and the 13 receptacle positions follow the published figure; everything finer is assumed.
X=PX; Z0,Z1=PANEL['z']; RP=PANEL['r']; HY=PANEL['straight']/2; ZF=Z0+7.5; FY=656.8            # ZF = top of the floor sheet
from kit import _ADD
BL='painted_blue'
def stad(k=0,n=22):                                # stadium outline k mm outside the pan wall, counter-clockwise from (+x,-y)
    r=RP+k; t=np.linspace(0,PI,n); return [(X+r*math.cos(a),HY+r*math.sin(a)) for a in t]+[(X+r*math.cos(a+PI),-HY+r*math.sin(a+PI)) for a in t]
def per(k,n,ph=0.):                                # n points evenly round the outline: (x,y,nx,ny)
    r=RP+k; A=2*HY; B=PI*r; L=2*(A+B); o=[]
    for i in range(n):
        s=((i+ph)/n*L)%L
        if s<A: o.append((X+r,-HY+s,1,0)); continue
        s-=A
        if s<B: a=s/r; o.append((X+r*math.cos(a),HY+r*math.sin(a),math.cos(a),math.sin(a))); continue
        s-=B
        if s<A: o.append((X-r,HY-s,-1,0)); continue
        a=PI+(s-A)/r; o.append((X+r*math.cos(a),-HY+r*math.sin(a),math.cos(a),math.sin(a)))
    return o
def skin(P,t):                                     # outline of a sheet t thick laid along the open (r,z) line P
    P=np.array(P,float); d=np.gradient(P,axis=0); d/=np.linalg.norm(d,axis=1)[:,None]; N=np.stack([-d[:,1],d[:,0]],1); return np.vstack([P,(P+N*t)[::-1]])
def fil(P,r,k=4): return bend([(a,b,0) for a,b in P],r,90/k)[:,:2]
def bolts(name,d,grip,Ms,head='hex',wash=True):
    t=d*.14
    if wash: m.add('washer-'+name,washer(d),'bolt',Ms)
    m.add(name,bolt(d,grip+t,head,10),'bolt',[M@T(0,0,t if wash else 0) for M in Ms])
def wires(name,Ms,d,pairs=2):                      # lockwire between neighbouring heads, in pairs
    for a,b in zip(Ms[::pairs],Ms[1::pairs]): p=(a@T(0,0,d*.55))[:3,3]; q=(b@T(0,0,d*.55))[:3,3]; u=(q-p)/np.linalg.norm(q-p); m.add(name,lockwire(p+u*d*.8,q-u*d*.8,.6),'stainless')
RIV=rev([(0,0),(4.2,0),(3.9,1.3),(2.6,2.5),(0,3.0)],8); RIVB=rev([(0,0),(5.4,0),(5,1.7),(3.3,3.2),(0,3.8)],8)
up=lambda x,y,z: T(x,y,z)
REC=[(zz*I,-y*I) for y,zz in ((-35.3,57.3),(-33.2,59.4),(-30.8,61.3),(-17.6,62.5),(-16.2,58.5),(-15.7,37.5),(-8.9,37.8),(8.1,37.8),(11.1,40.9),(15.7,37.75),(16.9,40.9),(21.2,37.75),(21.1,61.6))]
ELEC=[i for i,q in enumerate(REC) if q[0]>1400]; FLU=[i for i in range(13) if i not in ELEC]
near=lambda x,y,r: any(math.hypot(x-a,y-b)<r for a,b in REC)
WEBY=352
# ------------------------------------------------------------------ pan
LH=[(X+a,s*b) for s in(-1,1) for a,b in ((75,960),(-75,960),(-215,900),(330,300),(150,400))]
LH=[(x,y) for x,y in LH if not near(x,y,62) and math.hypot(x-X,y)>345 and math.hypot(x-X,abs(y)-FY)>270]
def pan():
    t=3.6; zb=1602.
    o=fil([(-52,Z0),(0,Z0),(0,zb-12),(5.5,zb-6),(5.5,zb+6),(0,zb+12),(0,Z1),(27,Z1),(27,Z1-13)],8,3)    # flange, corner, wall with its pressed bead, rim, return lip
    S=[(z,a) for a,z in skin(o,t)]
    P=np.array([(x,y,0) for x,y in stad(0,22)]); s=sweep(P,S,closed=True,up=(0,0,1))
    m.add('pan-wall',s,BL,job='folded side of the tub')
    c=CrossSection([np.array(stad(-13,40))])
    for y,r in ((0,277),(FY,203.2),(-FY,203.2)): c=c-CrossSection.circle(r,96).translate((X,y))
    for x,y in REC: c=c-CrossSection.circle(21,20).translate((x,y))
    for x,y in LH: c=c-CrossSection.circle(24,24).translate((x,y))
    m.add('pan-floor',c.extrude(ZF-Z0-3.6).translate((0,0,Z0+3.6)),BL,job='carries the couplings and plugs')
pan()
m.add('lightening-hole-lip',rev(skin(fil([(35,.2),(24,.2),(24,8)],4,3)[::-1],2.2),24),BL,[up(x,y,ZF) for x,y in LH])
fl=[up(x,y,ZF) for k,n,ph in((-24,186,0),(-40,186,.5)) for x,y,_,_ in per(k,n,ph)]; m.add('floor-rivet',RIV,BL,fl)
m.add('floor-rivet-tail',RIV,BL,[M@T(0,0,-(ZF-Z0))@R('x',180) for M in fl[::2]])
# rim: captive fasteners, seal strip
rim=per(14,64); m.add('rim-fastener-washer',washer(6),'bolt',[up(x,y,Z1) for x,y,_,_ in rim]); m.add('rim-fastener',bolt(6,12,'pan',8),'bolt',[up(x,y,Z1+.8)@R('z',i*37) for i,(x,y,_,_) in enumerate(rim)])
m.add('rim-nut-plate',(box(26,11,2.4,.4)+cyl(4.6,7,seg=10,z=-7)).translate((0,0,-1.2)),'steel',[at((x,y,Z1-3.6),(0,0,1),(-b,a,0)) for x,y,a,b in rim])
P=np.array([(x,y,Z1+2.6) for x,y in stad(4.2,22)]); m.add('rim-seal',sweep(P,[(2.6*math.cos(a),3.4*math.sin(a)) for a in np.arange(8)*PI/4],closed=True,up=(0,0,1)),'rubber')
DOORS=[(1,-330),(1,150),(-1,-170)]                 # access doors: side of the pan (+-x), y of centre
indoor=lambda x,y,a,g=112: any(a*s>.99 and abs(y-c)<g for s,c in DOORS)
rib=box(30,2.6,1,0).translate((0,1.3,0))+box(2.6,16,1,0).translate((13.7,8,0))+box(9,2.4,1,0).translate((17,14.8,0))
for z0,z1 in ((1512,1586),(1618,1690)):            # x along the wall, y outward, z up
    s=rib.scale((1,1,z1-z0)).translate((0,0,(z0+z1)/2)); W=[q for q in per(.05,44,.5) if not indoor(*q[:3])]
    Ms=[np.array([[b,a,0,x],[-a,b,0,y],[0,0,1,0],[0,0,0,1.]]) for x,y,a,b in W]
    m.add('wall-stiffener',s,BL,Ms); m.add('stiffener-rivet',RIV,BL,[M@T(dx,2.6,z)@R('x',-90) for M in Ms for dx in(-8,5) for z in np.linspace(z0+8,z1-8,4)])
q=[(x,y,a,b,z) for z,ph in((1520,0),(1529,.5),(1693,0)) for x,y,a,b in per(.05,150,ph) if not indoor(x,y,a,118)]
rb=per(.05,44,.5); q=[t for t in q if min(math.hypot(t[0]-u[0],t[1]-u[1]) for u in rb)>20]
m.add('wall-rivet',RIV,BL,[at((x,y,z),(a,b,0),(0,0,1)) for x,y,a,b,z in q])
# access doors with quarter-turn fasteners
door=box(4,176,104,1.5)-box(9,120,50,0).translate((6.2,0,0)); frame=box(6.4,206,134,1)-box(20,150,78,0)
D=[T(X+s*RP,y,1602)@R('z',0 if s>0 else 180) for s,y in DOORS]; m.add('door-frame',frame,BL,[M@T(3.3,0,0) for M in D]); m.add('access-door',door,BL,[M@T(8.6,0,0) for M in D])
qt=(cyl(7.2,2.2,6.2,16)-box(12,1.8,2).translate((0,0,2.2)))+cyl(3,14,seg=8,z=-14); c8=[(y,z) for y in(-78,-26,26,78) for z in(-42,42)]+[(-78,0),(78,0)]
m.add('quarter-turn-fastener',qt,'stainless',[M@T(10.6,y,z)@R('y',90)@R('z',(i*53)%180) for M in D for i,(y,z) in enumerate(c8)])
m.add('door-frame-rivet',RIV,BL,[M@T(6.5,y,z)@R('y',90) for M in D for y,z in [(y,s*61) for y in np.linspace(-92,92,9) for s in(-1,1)]+[(s*97,z) for z in np.linspace(-44,44,5) for s in(-1,1)]])
# ------------------------------------------------------------------ openings
def opening(y,r,w,n):                              # reinforcing ring with an upstanding collar, two rows of rivets
    A=[(r+w,ZF),(r+2,ZF),(r+2,ZF+42),(r+6,ZF+45),(r+9,ZF+41),(r+7,ZF+38),(r+6.5,ZF+9),(r+9,ZF+5),(r+w-1,ZF+5)]; m.add('opening-ring',rev(A,96),BL,up(X,y,0))
    m.add('opening-rivet',RIVB,BL,[T(X,y,ZF+5)@M for M in around(n,r+w-7)+around(n,r+w-19,start=180/n)])
opening(0,277,41,60); opening(FY,203.2,37,46); opening(-FY,203.2,37,46)
def boot(y,ro,ri,zt):                              # convoluted rubber sleeve from the collar to the stub, two clamp bands
    P=fil([(ro+1,ZF+12),(ro+1,ZF+52),(ro-14,ZF+66),(ro-10,ZF+78),(ro*.45+ri*.55,ZF+60),(ri+12,zt-34),(ri,zt-24),(ri,zt)],7,3); m.add('boot-seal',rev(skin(P,-4.5),72),'rubber',up(X,y,0))
    for r,z in ((ro+5.6,ZF+27),(ri+4.6,zt-10)):
        b=ring(r+1.6,r,-7,7,72)+ring(r+2.6,r,-7,-5.6,72)+ring(r+2.6,r,5.6,7,72); m.add('boot-clamp-band',b,'stainless',up(X,y,z))
        for a in (-52,128):
            F=T(X,y,z)@R('z',a)@T(r+1.4,0,0); m.add('clamp-trunnion',move(cyl(4.6,13,seg=12,z=-6.5),T(5,0,0)),'stainless',[F@T(0,s*13,0) for s in(-1,1)]); m.add('clamp-t-bolt',move(cyl(2.4,56,seg=8,z=-28),T(5,0,0)@R('x',90)),'bolt',F); m.add('clamp-nut',nut(4.8),'bolt',F@T(5,-19,0)@R('x',90))
# ------------------------------------------------------------------ inlet stubs
def stub(y,z0,rb,ro,n,rbc,db,grip,neck,zb,nb,pitch,dep,zt,rt,nt,rtc,below,cover):
    F=T(X,y,0); t=24 if rb>180 else 20; w=6.0 if rb>180 else 5.0; r1=rb+w; z=z0+2.2; add=lambda nm,s,mat,Ms=None,job='': m.add(nm,s,mat,F if Ms is None else [F@M for M in Ms],job)
    add('inlet-gasket',gasket(ro-2,rb+3,2.2)-Manifold.batch_boolean([cyl(db*.6,6,seg=8,z=-2).translate((rbc*math.cos(a),rbc*math.sin(a),0)) for a in np.arange(n)*2*PI/n],_ADD),'teflon',[T(0,0,z0)])
    fl=flange(ro,rb,t,n,rbc,db*1.12,2).translate((0,0,z))+rev([(rb,z+t-6),(r1+9,z+t-6),(r1+8,z+t),(r1+2,z+t+12),(r1,neck),(rb,neck)],96); add('inlet-flange',fl,'machined',None,'bolts to the joint below')
    Ms=[F@M@R('z',7*i) for i,M in enumerate(around(n,rbc,z+t))]; bolts('inlet-bolt',db,t+grip,Ms); wires('inlet-lockwire',Ms,db)
    if below: m.add('inlet-nut',nut(db),'bolt',[F@M@R('x',180) for M in around(n,rbc,z0-below-db*.14)]); m.add('inlet-nut-washer',washer(db),'bolt',[F@M@R('x',180) for M in around(n,rbc,z0-below)])
    bd=lambda zz,q=3.4: add('girth-weld',bead(arc(r1+.3,0,360,zz,90)[:-1],q,True),'braze')
    z2=zb+nb*pitch; add('lower-spool',ring(r1,rb,neck,zb-4,96),'aluminium'); bd(neck); bd(zb-5)
    add('inlet-bellows',bellows(rb+2,dep,pitch,nb,1.3),'stainless',[T(0,0,zb)],'takes up movement'); add('bellows-cuff',ring(r1+2.4,rb,-7,3,96),'stainless',[T(0,0,zb),T(0,0,z2+4)]); add('bellows-liner',ring(rb-3.5,rb-5.5,zb-24,z2+4,96)+ring(rb+.05,rb-5.5,z2+4,z2+12,96),'stainless',None,'smooth bore behind the folds')
    rr=rb+dep+17; cr=flange(rr+11,r1+2.2,8,8,rr,9,1); add('restraint-ring',cr,'machined',[T(0,0,zb-15),T(0,0,z2+5)]); L=z2-zb+52; add('tie-rod',cyl(4,L,seg=10),'stainless',[M@T(0,0,zb-27) for M in around(8,rr)])
    add('tie-rod-nut',nut(8),'bolt',[M for q in around(8,rr) for M in (q@T(0,0,z2+13),q@T(0,0,zb-15)@R('x',180))]); add('tie-rod-bushing',ring(8,4.05,0,3,12),'teflon',[M for q in around(8,rr) for M in (q@T(0,0,z2+2),q@T(0,0,zb-7))])
    add('upper-spool',ring(r1,rb,z2+12,zt-30,96),'aluminium'); bd(z2+13); bd(zt-30); tt=20
    add('outer-flange',(flange(rt,rb,tt,nt,rtc,db*1.1,2).translate((0,0,zt-tt))+rev([(rb,zt-30),(r1,zt-30),(r1+7,zt-tt+3),(rb,zt-tt+3)],96))-ring(rb+9,rb+5,zt-3,zt+3,96),'machined'); add('face-seal',ring(rb+8.8,rb+5.2,zt-3,zt+.6,96),'teflon')
    zm=(max(z2+12,1610)+zt-30)/2+3; probe=union(cyl(8.8,4.2,seg=12,z=5.9),extr(poly(6,12.5),9,z=10),cyl(8,26,seg=14,z=18),cyl(9.4,8,seg=16,z=40),cyl(6,8,seg=12,z=47))
    A=[R('z',a)@at((r1-1.5,0,zm),(1,0,0),(0,0,1)) for a in (-60,35,150,255,-20,100,215)]; add('instrument-boss',rev([(0,0),(17,0),(15,9),(14.2,10),(0,10)],20)-ring(9,0,6,12,12),'machined',A)
    add('pressure-probe',probe,'stainless',A[:4]); add('boss-plug',union(cyl(8.8,5,seg=12,z=5.9),extr(poly(6,8.6),8,z=10.6),cyl(11,1.2,seg=16,z=10)),'stainless',A[4:])
    add('inlet-band',ring(r1+2,r1+.02,-5,5,96),'painted_white',[T(0,0,zm+24)])
    if cover:
        zc=zt+.7; cv=flange(rt-3,40,5,nt,rtc,db*1.1,1.2).translate((0,0,zc))+cyl(60,5,seg=48,z=zc)+rev([(rb-9,zc+.1),(rb-3,zc+.1),(rb-3,zc-9),(rb-9,zc-9)],72)+rev([(rb*.62,zc+4),(rb*.62+12,zc+4),(rb*.62+9,zc+9),(rb*.62+3,zc+9)],72)
        for a in(0,60,120): cv=cv+move(box(rb*1.7,11,8,2),R('z',a+30)@T(0,0,zc+7))
        add('inlet-cover',cv,'red',None,'keeps the open end clean'); add('cover-hub',rev([(0,0),(26,0),(26,5),(20,10),(0,10)],32)+extr(poly(6,13),8,z=9),'red',[T(0,0,zc+8)])
        C=[F@M@R('z',11*i) for i,M in enumerate(around(nt,rtc,zc+5))]; bolts('cover-bolt',db*.9,tt+7,C); m.add('cover-nut',nut(db*.9),'bolt',[F@M@R('x',180) for M in around(nt,rtc,zt-tt)])
        H=[R('z',a)@T(rb*.62+30,0,zc+4.5) for a in(-90,90)]; add('cover-handle',pipe([(0,-46,0),(0,-46,27),(0,46,27),(0,46,0)],5.5,r=11),'red',H); add('handle-foot',box(22,26,4,1).translate((0,0,2)),'red',[h@T(0,s*46,0) for h in H for s in(-1,1)]); add('handle-screw',bolt(4,4,'pan',8),'bolt',[h@T(u,s*52,4) for h in H for s in(-1,1) for u in(-7,7)])
        P=bend([(rt-16,0,zc+6),(rt+14,8,zc-6),(rt+20,20,zc-60),(rt+16,34,zc-110)],14); add('cover-tag-cord',sweep(P,1.4),'cable_tan',[R('z',-75)]); add('cover-tag',move(extr(slab(34,78,4),1.4,[(0,33,3)]),T(rt+15,34,zc-146)@R('z',90)@R('x',90)),'red',[R('z',-75)])
    else:
        add('flow-vane',box(rb-32,3,70,1),'stainless',[R('z',a*60+15)@T((rb+31)/2-.5,0,zt-52) for a in range(6)])
        add('vane-hub',rev([(0,-40),(8,-30),(30,-14),(32,-4),(32,40),(27,46),(0,46)],32),'stainless',[T(0,0,zt-56)]); add('vane-ring',ring(rb-.1,rb-3.5,zt-90,zt-14,96),'stainless')
        C=[F@M@R('z',11*i) for i,M in enumerate(around(nt,rtc,zt))]; bolts('flange-stay-bolt',db*.9,tt,C); m.add('stay-nut',nut(db*.9),'bolt',[F@M@R('x',180) for M in around(nt,rtc,zt-tt)])
stub(0,Z_LOXFACE,204.7,264.2,36,235,11,20,1548,1632,5,13,20,1806,252,36,234,0,True)
for s in(-1,1): stub(s*FY,1342.1,149.4,187.3,24,175,10,20,1386,1412,5,12,14,1768,184,24,170,20,s>0)
boot(0,286,210.8,1600); [boot(s*FY,212.2,154.5,1598) for s in(-1,1)]
# ------------------------------------------------------------------ webs, gussets, pressed beads
wt=3.; TUBZ=(1640,1662); XT=RP-27
def web():
    top=[(-386,1692),(-268,1692),(-190,1628),(190,1628),(268,1692),(386,1692)]; T2=bend([(a,b,0) for a,b in top],50,15)[:,:2]
    O=[(-386,ZF+.2)]+[tuple(q) for q in T2]+[(386,ZF+.2)]; H=[(s*x,z,r) for s in(-1,1) for x,z,r in((92,1568,34),(185,1566,34),(282,1580,40),(282,1650,16))]+[(0,1568,34)]
    w=extr(O,wt,H+[(-XT,z,14) for z in TUBZ]+[(XT,1640,20)],z=-wt/2); lip=[(x,z,r) for x,z,r in H]
    S=T(X,0,0)@R('x',90)                                                                          # local x,y -> x,z ; local z -> -y
    for s in(-1,1):
        W=T(0,s*WEBY,0)@S; m.add('upright-web',w,BL,W,'stiffens the tub between the openings')
        for x,z,r in lip: pass
        for r in(34,40,16): m.add('web-hole-lip',rev(skin(fil([(r+9,wt/2),(r,wt/2),(r,wt/2+7)],3,3)[::-1],2),32),BL,[W@R('y',0 if s<0 else 180)@T(x if s<0 else -x,z,0) for x,z,q in lip if q==r])
        cap=sweep(np.array([(a,b,0) for a,b in T2]),[(-2.4,-11),(0,-11),(0,11),(-2.4,11)],up=(0,1,0)); cap=sweep(np.array([(a,0,b) for a,b in T2]),[(0,-12),(2.6,-12),(2.6,12),(0,12)],up=(0,0,1)); m.add('web-cap-strip',cap,BL,T(X,s*WEBY,0))
        L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(T2,axis=0),axis=1))]); cr=[(np.interp(q,L,T2[:,0]),np.interp(q,L,T2[:,1])) for q in np.arange(14,L[-1],28)]
        an=extr([(0,0),(20,0),(20,2.6),(2.6,2.6),(2.6,22),(0,22)],744,z=-372); A=np.array([[0,0,1,X],[-s,0,0,s*WEBY-s*wt/2],[0,1,0,ZF],[0,0,0,1.]]); A=A if np.linalg.det(A)>0 else None
        an=box(744,20,2.6,0).translate((0,-s*(10+wt/2),1.3))+box(744,2.6,22,0).translate((0,-s*(wt/2+1.3),11)); m.add('web-foot-angle',an,BL,T(X,s*WEBY,ZF))
        fr=[(X+x,s*(WEBY-14),ZF+2.6) for x in np.linspace(-360,360,29)]; m.add('web-rivet',RIV,BL,[T(*q) for q in fr]+[at((X+x,s*(WEBY-wt/2-2.6),ZF+14),(0,-s,0)) for x in np.linspace(-348,348,28)])
        cl=box(20,2.6,150,0).translate((-10,-s*(wt/2+1.3),75))+box(2.6,18,150,0).translate((-1.3,-s*(9+wt/2),75))
        for k in(-1,1): m.add('web-end-clip',cl if k>0 else cl.mirror((1,0,0)),BL,T(X+k*(RP-3.7),s*WEBY,1534)); m.add('web-rivet',RIV,BL,[at((X+k*(RP-15),s*(WEBY-wt/2-2.6),z),(0,-s,0)) for z in np.linspace(1542,1676,8) if k<0 and min(abs(z-q) for q in TUBZ)>17 or k>0 and abs(z-1640)>22]+[at((X+k*(RP-6.3),s*(WEBY-13),z),(-k,0,0)) for z in np.linspace(1542,1676,8)])
        ux=box(2.6,15,96,0).translate((0,s*(wt/2+7.5),1568))+box(16,2.6,96,0).translate((6.7,s*(wt/2+1.3),1568)); m.add('web-stiffener',ux,BL,[T(X+x,s*WEBY,0) for x in(-236,-139,-46,46,139,226)]); m.add('web-rivet',RIV,BL,[at((X+x+9,s*(WEBY+wt/2+2.6),z),(0,s,0)) for x in(-236,-139,-46,46,139,226) for z in(1530,1555,1581,1606)])
        # triangular gussets: d = direction from the web, base and height
        for x,d,b,h in((-300,-1,84,150),(300,-1,84,150),(-270,1,92,165),(338,1,58,150),(60,1,60,95),(-60,1,60,95)):
            y0=d*s*(wt/2+2.7); g=extr([(0,0),(b,0),(b,14),(16,h),(0,h)],3,[(b*.33,h*.33,min(b,h)*.17)],z=-1.5); G=np.array([[0,0,1,X+x],[d*s,0,0,s*WEBY+y0],[0,1,0,ZF+.05],[0,0,0,1.]]); 
            if np.linalg.det(G)<0: G=G@np.diag([1,1,-1,1.])
            m.add('corner-gusset',g,BL,G); fl=sweep(np.array([(b,14,0),(16,h,0)]),[(-1.3,-8),(1.3,-8),(1.3,8),(-1.3,8)],up=(1,.5,0)); m.add('gusset-flange',fl,BL,G)
            ba=box(b,2.6,18,0).translate((b/2,1.3,10.5)); m.add('gusset-foot',ba,BL,G); m.add('gusset-rivet',RIV,BL,[G@T(q,2.6,12)@R('x',-90) for q in np.linspace(12,b-10,max(2,int(b/22)))])
        m.add('web-grommet',ring(14.9,10.6,-5,5,20)-ring(16,14,-1.5,1.5,20),'rubber',[W@T(-XT,z,0) for z in TUBZ]); m.add('web-grommet',ring(21,15.5,-5,5,20)-ring(24,20,-1.5,1.5,20),'rubber',W@T(XT,1640,0))
web()
bd_=(union(cyl(8,60,seg=12,z=-30),ball(8,12).translate((0,0,30)),ball(8,12).translate((0,0,-30)))).transform(R('y',90)[:3]).trim_by_plane((0,0,1),0); B=[]
for s in(-1,1):
    for a in np.arange(12,180,14):
        x,y=X+299*math.cos(math.radians(a)),s*(FY+299*math.sin(math.radians(a)))
        if not near(x,y,66) and min([math.hypot(x-p,y-q) for p,q in LH]+[1e9])>74: B.append(T(x,y,ZF)@R('z',s*a))
m.add('floor-bead',bd_,BL,B)
# ------------------------------------------------------------------ thirteen receptacles
g4=[(sx*22.5,sy*22.5) for sx in(-1,1) for sy in(-1,1)]; sq=lambda w,t,r=8: extr(slab(w,w,r),t)
RM=[T(x,y,ZF)@R('z',(0,8,-22,45,0,0,0,0,0,0,45,0,0)[i]) for i,(x,y) in enumerate(REC)]
fl4=sq(60,6)-union([cyl(2.7,10,seg=10,z=-1).translate((a,b,0)) for a,b in g4]); m.add('receptacle-gasket',sq(60,1.4)-cyl(20,4,seg=20,z=-1),'rubber',RM)
m.add('receptacle-screw-washer',washer(5),'bolt',[M@T(a,b,7.4) for M in RM for a,b in g4]); m.add('receptacle-screw',bolt(5,18,'cap',8),'bolt',[M@T(a,b,8.1) for M in RM for a,b in g4]); m.add('receptacle-nut',nut(5),'bolt',[M@T(a,b,-(ZF-Z0))@R('x',180) for M in RM for a,b in g4])
chain=lambda P,r=1.5: union([ball(r,8).translate(tuple(q[:3,3])) for q in along(np.array(P),1,length(P)-1,int(length(P)/(r*2.5)))]+[sweep(np.array(P),.55)])
hang=chain(bend([(30,0,6),(38,3,22),(41,8,10),(47,6,4.),(43,0,40),(29,0,54)],8,20)); 
E=[RM[i] for i in ELEC]; m.add('plug-receptacle',fl4.translate((0,0,1.4))+rev([(0,-14),(19,-14),(19,2),(23,2),(23,8),(20.5,9.5),(20.5,22),(21.6,22),(21.6,25),(20.5,25),(20.5,28),(21.6,28),(21.6,31),(20.5,31),(20.5,36),(17.5,36),(17.5,16),(0,16)],32)-union([box(2.4,4,30).translate((17.6*math.cos(a),17.6*math.sin(a),32)).transform(R('z',0)[:3]) for a in(0,2.2,4.1)]),'connector',E,'electrical')
pins=[(0,0)]+[(6*math.cos(k*PI/3),6*math.sin(k*PI/3)) for k in range(6)]+[(12.4*math.cos(k*PI/6),12.4*math.sin(k*PI/6)) for k in range(12)]
m.add('receptacle-insert',cyl(17.4,8,seg=32,z=16),'rubber',E); opn=[E[1],E[4]]; m.add('contact-pin',cyl(1.1,10,.7,8),'gold',[M@T(a,b,24) for M in opn for a,b in pins])
kn=lambda r,h,n=30: extr([(r*(1+.035*(-1)**i)*math.cos(2*PI*i/(2*n)),r*(1+.035*(-1)**i)*math.sin(2*PI*i/(2*n))) for i in range(2*n)],h)
cap=(kn(25.5,17)+rev([(0,16),(24.5,16),(23.5,20),(18,22),(0,22)],32)+cyl(4,10,seg=12,z=20)+ring(6.5,3,26,29,14))-cyl(21.7,16,seg=32,z=-1); capped=[M for M in E if M is not opn[0] and M is not opn[1]]
m.add('dust-cap',cap,'red',[M@T(0,0,22) for M in capped]); m.add('cap-chain',hang,'stainless',capped+[RM[i] for i in FLU]); m.add('chain-lug',(box(16,8,1.6,.3)+ring(4.6,2.2,-.8,.8,12).translate((8,0,0))),'stainless',[M@T(26,0,8.4) for M in capped+[RM[i] for i in FLU]])
for o in opn: m.add('dust-cap',cap,'red',o@T(52,14,2)@R('y',0)); m.add('cap-chain',chain(bend([(30,0,8),(36,2,16),(44,8,20),(50,12,31)],8,20)),'stainless',o)
for n,s,mt in plug(19,52): m.add(n,s,mt,[M@T(0,0,-14-(ZF-Z0)*0)@R('x',180) for M in E])
for n,s,mt in hose([(0,0,0),(0,0,-26),(0,0,-46)],10,ends=False): m.add('plug-boot',s,'boot',[M@T(0,0,-64) for M in E])
FR=[(16,86),(14,64),(14,72),(16,92),(13,70),(16,84),(13,62)]
RAILX=X-352.
for k,i in enumerate(FLU):
    r,h=FR[k]; M=RM[i]; x,y=REC[i]
    m.add('fluid-coupling',fl4.translate((0,0,1.4))-cyl(r-3,30,seg=20,z=-9)+rev([(r-3,-16),(r+3,-16),(r+3,0),(r+9,2),(r+9,10),(r+4,14),(r+4,h*.45),(r+1,h*.45+2),(r+1,h),(r-3,h)],28),'machined',M,'fluid')
    m.add('coupling-sleeve',(kn(r+7.5,h*.26,24)-cyl(r+4.05,h,seg=28,z=-1)).translate((0,0,h*.2))+ring(r+6,r+1.05,h*.46+2,h*.62,28),'stainless',M); m.add('coupling-hex',extr(poly(6,r+11),9,z=8.5)-cyl(r+4.1,40,seg=28,z=-2),'stainless',M@R('z',10*k))
    m.add('coupling-cap',(rev([(0,h-14),(r+6,h-14),(r+6,h+2),(r+3,h+6),(0,h+6)],28)-cyl(r+1.05,h+.05,seg=28,z=0))+cyl(5,9,seg=12,z=h+4)+ring(8,3.4,h+11,h+14,16) if k!=3 else (rev([(0,h-14),(r+6,h-14),(r+6,h+2),(0,h+9)],28)-cyl(r+1.05,h+.05,seg=28))+box(44,7,16,2).translate((0,0,h+10)),'red',M)
    r2=r-3.6; zt=1449 if i!=10 else 1452; ze=zt-(0 if i!=10 else 0); P=[(x,y,Z0-9),(x,y,zt),(RAILX-34,y+(0 if i!=10 else -24),ze)]; m.add('coupling-tube',pipe(P,r2,r2-1.6,30),'stainless')
    for n,s,mt in bnut(r2): m.add('coupling-'+n,s,mt,at((RAILX+8-r2*2,P[2][1],ze),(-1,0,0)))
    m.add('bulkhead-nut',extr(poly(6,r2*1.95),6)-cyl(r2*1.05,20,seg=16,z=-5),'stainless',[at((RAILX+4.3,P[2][1],ze),(1,0,0)),at((RAILX-.3,P[2][1],ze),(-1,0,0))]); m.add('line-end-cap',rev([(0,0),(r2*1.8,0),(r2*1.8,16),(r2*1.3,20),(0,20)],18)-cyl(r2+.1,14,seg=16,z=-1),'red' if k%2 else 'aluminium',at((RAILX-20,P[2][1],ze),(-1,0,0)))
lab=[(d[0],d[1],d[2]) for d in dataplate(46,13,1,3)][:1]; m.add('receptacle-label',lab[0][1],'plate',[T(x+(44 if x<1300 else -44),y+(0),ZF)@R('z',90) for x,y in REC])
# ------------------------------------------------------------------ tubes and wires round the inside of the wall
XW=X-XT
for k,(z,r,y0,y1) in enumerate(((1640,6.35,-575,520),(1662,7.9,-610,560))):
    P=[(XW,y0,ZF),(XW,y0,z),(XW,y1,z),(XW,y1,ZF)]; m.add('panel-tube',pipe(P,r,0,28),'stainless')
    for y in(y0,y1): 
        F=T(XW,y,ZF); m.add('floor-union',extr(poly(6,r*2),7)+cyl(r*1.4,18,seg=16),'stainless',F); [m.add('tube-'+n,s,mt,F@T(0,0,18+r*2.4)@R('x',180)@T(0,0,-r*.6)) for n,s,mt in bnut(r)[:2]]
cl2=box(20,17,46,1).translate((0,0,0)); cy=[y for y in(-560,-500,-280,-60,60,170,280,400,470)]
cb=box(25,16,48,1.2)-cyl(6.4,40,seg=16,z=-20).transform((T(0,0,-11)@R('x',90))[:3])-cyl(7.95,40,seg=16,z=-20).transform((T(0,0,11)@R('x',90))[:3]); m.add('tube-block',cb,'aluminium',[T(XW-.5,y,1651) for y in cy]); m.add('tube-block-screw',bolt(5,24,'cap',8),'bolt',[at((XW+12,y+s*5,1651),(1,0,0)) for y in cy for s in(-1,1)])
LW=[(X+355,-505,ZF+4),(X+XT,-470,1560),(X+XT,-430,1640),(X+XT,430,1640),(X+XT,462,1580),(X+352,540,ZF+4)]; m.group(loom(LW,12,3.6,40,55),prefix='panel-')
for y in(-400,-295,-190,-85,20,125,230,320,410): m.group([(a,s,('boot' if a=='clamp-band' else b)) for a,s,b in pclamp(15.5,14,17,5)],[T(X+XT,y,1640)@R('x',90)],'loom-')
m.add('loom-clamp-foot',box(20,18,3,.5),'stainless',[T(X+XT+13,y,1634) for y in(-400,-295,-190,-85,20,125,230,320,410)]) if False else None
for y in(-505,540): m.add('loom-floor-boot',rev([(12,0),(26,0),(26,5),(19,9),(17,30),(12,30)],20)-cyl(12,50,seg=16,z=-5),'boot',T(X+353.5,y,ZF))
# junction box on the wall
JX=X+RP-3.7; J=T(JX-24,-240,1575); m.add('junction-box',box(46,150,74,3),BL,J); m.add('junction-box-lid',box(4,140,64,1.2),BL,J@T(-25,0,0)); m.add('lid-screw',bolt(4,6,'pan',8),'bolt',[J@T(-27,y,z)@R('y',-90) for y in(-63,-21,21,63) for z in(-26,26)])
for y in(-45,0,45): m.group([('box-'+n,s,mt) for n,s,mt in plug(12,38)],J@T(0,y,37))
m.group(dataplate(56,26,1,9),J@T(-27,0,0)@R('y',-90)@R('z',90)) 
# bonding straps of woven wire from the tub to the stub rings
for y,r0,r1,z1,A in((0,322,243,1615,(20,140,200,320)),(-FY,240,190,1476,())):
    for a in A: P=bend([(r0+20,0,ZF+7),(r0-4,0,ZF+9),(r0-10,0,z1+20),(r1-4,0,z1+12)],14,15); m.add('bond-strap',sweep(P,[(-1,-9),(1,-9),(1,9),(-1,9)],up=(1,0,.3)),'braid',T(X,y,0)@R('z',a)); m.add('strap-terminal',box(22,18,2.4,.5)+cyl(5.5,6,seg=6,z=1),'copper',[T(X,y,0)@R('z',a)@T(r0+20,0,ZF+7.5)])
# ------------------------------------------------------------------ unions under the floor for the pipe families that come up from below
FU=[(910,-600,8),(936.5,-600,6.5),(963,-600,8),(990.5,-600,6.5),(1650,600,8),(1623.5,600,6.5),(1597,600,8),(1569.5,600,6.5)]
for x,y,r in FU: m.add('floor-union',cyl(r*1.3,ZF-Z0-1,seg=16,z=Z0+1)+cyl(r*1.45,24,seg=16,z=ZF+.05)+extr(poly(6,r*1.75),6,z=ZF+.05),'stainless',T(x,y,0)); m.add('union-cap',rev([(0,0),(r*1.75,0),(r*1.75,14),(r*1.2,18),(0,18)],16)-cyl(r*1.46,10,seg=16,z=-1),'red',T(x,y,ZF+15))
# ------------------------------------------------------------------ frame rails: channel 75 deep, holes in threes
def channel(L,w=34,h=75,t=4.):                      # runs along +x from 0, web in the xz plane at y=0, flanges towards +y, top at z=0
    c=extr(bend([(0,0,0),(w,0,0),(w,t,0),(t,t,0),(t,h-t,0),(w,h-t,0),(w,h,0),(0,h,0)],3,30)[:,:2],L); c=c.transform(np.array([[0,0,1,0],[1,0,0,0],[0,1,0,-h]],float)); H=[]; n=max(1,int((L-60)/150))
    for x in np.linspace(75,L-75,n): H+=[cyl(8,20,seg=14,z=-10).transform((T(x+d,0,-h/2)@R('x',90))[:3]) for d in(-26,0,26)]
    return c-union(H),[x for x in np.linspace(75,L-75,n)]
ZR=Z0-.05; XC=420.
def rail(p,q,side,name='frame-rail'):              # from p to q (same z), flanges towards `side`
    p,q,side=[np.array(v,float) for v in(p,q,side)]; L=np.linalg.norm(q-p); u=(q-p)/L; c,hs=channel(L); M=np.eye(4); M[:3,0]=u; M[:3,1]=side; M[:3,2]=(0,0,1); M[:3,3]=p
    if np.linalg.det(M[:3,:3])<0: M[:3,0]=-u; M[:3,3]=q
    return c,M,L
r_=[((XC+4,s*930,ZR),(X+262,s*930,ZR),(0,s,0)) for s in(-1,1)]+[((XC,-960,ZR),(XC,960,ZR),(-1,0,0)),((RAILX+4,-565,ZR),(RAILX+4,470,ZR),(-1,0,0)),((X+362,-565,ZR),(X+362,560,ZR),(1,0,0))]
for a,b,sd in r_:
    c,M,L=rail(a,b,sd)
    if abs(a[0]-RAILX-4)<1:
        for k,i in enumerate(FLU): c=c-move(cyl(FR[k][0]-3.4,30,seg=16,z=-15),np.linalg.inv(M)@at((RAILX+4,REC[i][1]-(24 if i==10 else 0),1449 if i!=10 else 1452),(1,0,0)))
    m.add('frame-rail',c,BL,M)
    n=int(L/90); m.add('rail-bolt',bolt(6,12,'hex',8),'bolt',[M@T(x,20,-4)@R('x',180) for x in np.linspace(30,L-30,n)])
for s in(-1,1):                                     # corner joints of the frame, posts, inner cleats
    g=extr([(0,0),(110,0),(110,34),(34,110),(0,110)],4,[(24,24,4),(86,18,4),(18,86,4),(48,48,12)]); G=T(XC+4,s*926,ZR-79)@(np.eye(4) if s<0 else R('x',180)@T(0,0,-4)); m.add('frame-corner-plate',g,BL,G); m.add('frame-corner-bolt',bolt(8,14),'bolt',[G@T(a,b,0 if s<0 else 4)@R('x',180 if s<0 else 0) for a,b in((86,18),(18,86),(24,24))])
    ga=box(6,60,60,1); m.add('frame-cleat',box(60,5,66,1),BL,T(XC+34,s*(930-2.6),ZR-37.5)); m.add('frame-cleat',box(5,60,66,1),BL,T(XC+6.6,s*(925-32),ZR-37.5)); m.add('frame-corner-bolt',bolt(8,14),'bolt',[T(XC+20+26*i,s*(930-5.1),ZR-20-34*j)@R('x',90*s) for i in(0,1) for j in(0,1)]+[T(XC+9.1,s*(925-18-28*i),ZR-20-34*j)@R('y',90) for i in(0,1) for j in(0,1)])
# ------------------------------------------------------------------ struts with rod ends
def clevis(w=16,h=34):                              # base on z=0, pin along x at z=h
    c=box(56,50,8,1.5,True); q=extr([(-17,0),(17,0),(17,h-6),(9,h+11),(-9,h+11),(-17,h-6)],7,[(0,h,5.1)],z=-3.5).transform(np.array([[0,0,1,0],[1,0,0,0],[0,1,0,0]],float)[:3]); return c-union([cyl(3.3,20,seg=10,z=-5).translate((a*21,b*18,0)) for a in(-1,1) for b in(-1,1)])+q.translate((w/2+4,0,0))+q.translate((-w/2-4,0,0))
def link(a,b,r,pin,kind='panel-strut',mat='silver_paint'):    # a, b pin centres; pin axis
    a,b,pin=[np.array(v,float) for v in(a,b,pin)]; L=np.linalg.norm(b-a)
    eye=(move(rev([(6.5,-7),(15,-7),(17.5,-4),(17.5,4),(15,7),(6.5,7)],24),R('y',90))-ball(9.6,16)); 
    for p,q,k in((a,b,0),(b,a,1)):
        F=at(p,q-p,pin); m.add('rod-end',union(eye,cyl(7,26,9,12,14),cyl(6,44,seg=12,z=34)),'steel',F); m.add('rod-end-ball',ball(9.5,16)-cyl(5.1,40,seg=12,z=-20).transform(R('y',90)[:3]),'ground',F); m.add('jam-nut',extr(poly(6,11),7,z=46)-cyl(6.05,99,seg=12),'bolt',F)
        m.add('strut-pin',bolt(10,32),'bolt',F@T(12,0,0)@R('y',90)); m.add('strut-pin-nut',nut(10),'bolt',F@T(-12,0,0)@R('y',-90)); m.add('strut-neck',cyl(r*.72,20,r,20,z=53)-cyl(6.05,99,seg=12),mat,F)
        m.add('strut-sleeve',ring(r+1.6,r+.05,86,100,20),'stainless',F)
    F=at(a,b-a,pin); m.add(kind,ring(r,r-2.5,73,L-73,20),mat,F); m.add('strut-adjuster',extr(poly(6,r*1.3),36,z=L*.5-18)-cyl(r+.05,99999,seg=20,z=-9),'steel',F); m.add('strut-band',ring(r+.8,r+.05,L*.32,L*.32+12,20),'red',F)
for s in(-1,1):
    t=np.array((XC-17.,s*505,ZR-75)); f=polar(590,s*40,1041); n=np.array([math.cos(math.radians(s*40)),math.sin(math.radians(s*40)),0]); fz=f+(0,0,46)
    m.add('strut-clevis',clevis(),'steel',T(*t)@R('x',180)@R('z',90)); m.add('clevis-bolt',bolt(6,14),'bolt',[T(*t)@R('x',180)@R('z',90)@T(a*21,b*18,8) for a in(-1,1) for b in(-1,1)])
    B=at(f,(0,0,1),n); jaw=box(74,60,40,3).translate((0,0,-8))-box(60,99,26.4).translate((-60.,0,-.3)); m.add('flange-clamp',jaw,'steel',B@T(4,0,0),'grips the rim of the chamber flange'); m.add('strut-clevis',clevis(),'steel',B@T(8,0,12.05)@R('z',0)); m.add('clevis-bolt',bolt(6,14),'bolt',[B@T(8+a*21,b*18,20.05) for a in(-1,1) for b in(-1,1)])
    pt=t+(0,0,-34); pb=(B@T(8,0,12.05+34))[:3,3]; link(pt,pb,15,(0,1,0) if False else n)
# ------------------------------------------------------------------ control valve block at the No. 2 side (outside appearance assumed)
CV=T(*CONTROL_VALVE)@R('z',-30)                     # local +y points straight away from the band's flat
cv=lambda n,s,mt,Ms=None,job='': m.add('valve-'+n,s,mt,CV if Ms is None else [CV@M for M in (Ms if isinstance(Ms,list) else [Ms])],job)
HX_=[(x,y) for x in(-80,0,80) for y in(-54,54)]
def block(w,d,h,pk=()):
    b=box(w,d,h,3)-union([cyl(5.2,h*2,seg=12,z=-h).translate((x,y,0)) for x,y in HX_]); 
    for p,q in pk: b=b-box(*q,3).translate(p)
    return b
LAY=[(-73,70),(0,72),(72,68)]                       # three slices: centre z, height; 2 mm seals between
lo=block(180,128,70,[((0,66,10),(60,20,30)),((-92,0,0),(16,60,34))]); mid=block(180,128,72,[((92,0,22),(14,90,18))]); hi=block(172,122,68,[((0,63,18),(110,16,24)),((0,-63,0),(90,16,40))])
bore=lambda x0,x1,r,y,z: cyl(r,x1-x0,seg=24,z=x0).transform((T(0,y,z)@R('y',90))[:3])
mid=mid-bore(-95,95,14,-20,0)-bore(-95,95,14,22,0)-cyl(6,90,seg=12,z=-45).translate((-30,-20,0))-cyl(6,90,seg=12,z=-45).translate((30,22,0)); hi=hi-bore(-60,95,19,0,4)-cyl(6,60,seg=12,z=-50).translate((-30,-20,0)); lo=lo-cyl(6,50,seg=12,z=0).translate((30,22,0))-bore(-20,100,6,22,4)
for b,(z,h),mt in((lo,LAY[0],'machined'),(mid,LAY[1],'machined'),(hi,LAY[2],'machined')): cv('manifold-block',b,mt,T(0,0,z),'passages and spools live in here')
sl=block(176,124,1.9); cv('layer-seal',sl,'teflon',[T(0,0,-37),T(0,0,37)])
sp=rev([(0,-78),(6,-78),(6,-60),(12,-60),(12,-40),(6,-40),(6,-12),(12,-12),(12,12),(6,12),(6,40),(12,40),(12,60),(6,60),(6,70),(0,70)],20); sv=rev([(12.05,-84),(13.95,-84),(13.95,84),(12.05,84)],24)-union([cyl(4,40,seg=10,z=-20).transform((T(0,0,z)@R('x',90))[:3]) for z in(-26,26)])
SPM=[T(0,y,0)@R('y',90) for y in(-20,22)]; cv('spool',sp,'ground',SPM); cv('spool-sleeve',sv,'bronze',SPM)
spr=lambda r,w,L,n: sweep(np.array([(r*math.cos(a),r*math.sin(a),L*a/(2*PI*n)) for a in np.linspace(0,2*PI*n,n*14)]),w); cv('spool-spring',spr(8.6,1.2,15,4),'steel',[M@T(0,0,60.5) for M in SPM]+[M@T(0,0,-76) for M in SPM])
ec=box(24,40,40,3)-cyl(3.2,60,seg=8,z=-30).transform((T(0,14,14)@R('y',90))[:3]); ecap=rev([(0,-6),(13.6,-6),(13.6,0),(24,0),(24,8),(21,12),(12,12),(12,17),(0,17)],28)+extr(poly(6,11),9,z=16); cv('spool-end-cap',ecap,'stainless',[T(-90,y,0)@R('y',-90) for y in(-22,24)]+[T(90,22,0)@R('y',90)])
cv('cap-screw',bolt(5,12,'cap',8),'bolt',[T(k*90,y0,0)@R('y',90*k)@R('z',a+45)@T(18.3,0,8) for k,y0 in((-1,-22),(-1,24),(1,22)) for a in(0,90,180,270)])
fe=extr([((12 if i%2 else 17)*math.cos(2*PI*i/40),(12 if i%2 else 17)*math.sin(2*PI*i/40)) for i in range(40)],100)-cyl(9,300,seg=20,z=-9); cv('filter-element',fe,'bronze',T(-48,0,76)@R('y',90)); cv('filter-core',ring(9,7,0,112,20),'stainless',T(-52,0,76)@R('y',90)); cv('filter-bowl',rev([(18.9,-30),(18.9,0),(30,0),(30,10),(26,14),(26,44),(20,54),(0,54),(0,48),(16,42),(16,-30)],32)+extr(poly(6,14),10,z=53),'stainless',T(86,0,76)@R('y',90)); 
# solenoids: two below, one on top, two on the outer face
can=rev([(0,0),(33,0),(33,8),(27,10),(27,14),(29,15),(29,62),(26,66),(12,67),(12,74),(0,74)],36); base=sq(68,7,8)-union([cyl(3.2,20,seg=8,z=-5).translate((a*26,b*26,0)) for a in(-1,1) for b in(-1,1)]); fin=union([ring(31,28.9,z,z+2.5,36) for z in(20,28,36,44,52)])
can2=can.scale((.72,.72,.80)); 
SO=[T(x,0,-108)@R('x',180) for x in(-46,46)]+[T(-44,4,106)]; cv('solenoid-base',base,'machined',SO); cv('solenoid-can',can+fin,'painted_grey',[M@T(0,0,7) for M in SO]); cv('solenoid-screw',bolt(6,16,'cap',8),'bolt',[M@T(a*26,b*26,7) for M in SO for a in(-1,1) for b in(-1,1)])
S2=[T(-40,64,0)@R('x',-90),T(38,64,-6)@R('x',-90)]; b2=base.scale((.75,.75,.9)); cv('pilot-base',b2,'machined',S2); cv('pilot-solenoid',can2+fin.scale((.72,.72,.8)),'black_steel',[M@T(0,0,6.3) for M in S2]); cv('pilot-screw',bolt(4,12,'cap',8),'bolt',[M@T(a*19.5,b*19.5,6.3) for M in S2 for a in(-1,1) for b in(-1,1)]); cv('solenoid-nut',extr(poly(6,9),6),'bolt',[M@T(0,0,81) for M in SO]+[M@T(0,0,65.5) for M in S2])
for n,s,mt in plug(8.5,30): cv('coil-'+n,s,mt,[M@T(29+2,0,40)@R('y',90) for M in SO]+[M@T(21.5,0,34)@R('y',90) for M in S2])
cv('coil-boss',cyl(9,5,seg=16),'connector',[M@T(27,0,40)@R('y',90) for M in SO]+[M@T(18,0,34)@R('y',90) for M in S2])
# main connector, ports, plugs, tie bolts, plate
MC=T(44,20,106); cv('receptacle',sq(44,5,5)+rev([(0,4),(16,4),(16,24),(0,24)],24),'connector',MC); cv('receptacle-screw',bolt(4,10,'pan',8),'bolt',[MC@T(a*17,b*17,5) for a in(-1,1) for b in(-1,1)])
for n,s,mt in plug(16,46): cv('main-'+n,s,mt,MC@T(0,0,24))
PO=[(T(-90,-30,-73)@R('y',-90),9.5),(T(-90,28,-73)@R('y',-90),9.5),(T(-86,0,76)@R('y',-90),12.7),(T(90,-38,-73)@R('y',90),9.5),(T(90,36,-73)@R('y',90),9.5),(T(90,-26,4)@R('y',90),8)]
for M,r in PO:
    cv('port-union',cyl(r*1.5,6,seg=18)+extr(poly(6,r*1.9),10,z=5)+cyl(r*1.05,16,seg=16,z=14),'stainless',M)
    for n,s,mt in bnut(r)[:2]: cv('port-'+n,s,mt,M@T(0,0,30+r*.2)@R('x',180))
    cv('port-tube',pipe([(0,0,22),(0,0,30+r*4)],r,r-1.5),'stainless',M); cv('port-cap',rev([(0,0),(r+2,0),(r+2,18),(r-1,22),(0,22)],18)-cyl(r+.05,12,seg=16,z=-1),'red',M@T(0,0,30+r*4-10))
cv('tie-bolt',bolt(10,222),'bolt',[T(x,y,106.1) for x,y in HX_[2:]]+[T(x,y,106.1) for x,y in HX_[:2] if False]); cv('tie-washer',washer(10),'bolt',[T(x,y,-108)@R('x',180) for x,y in HX_]); cv('tie-nut',nut(10),'bolt',[T(x,y,-109.4)@R('x',180) for x,y in HX_]); cv('tie-bolt',bolt(10,222),'bolt',[T(x,y,106.1) for x,y in HX_[:2]])
pl=union(extr(poly(6,8),6),cyl(10,1.4,seg=16),cyl(6,14,seg=12,z=-14)); cv('port-plug',pl,'stainless',[T(x,64,-88)@R('x',-90) for x in(-70,-48,48,70)]+[T(x,64,24)@R('x',-90) for x in(-78,0,78)]+[T(90,y,-24)@R('y',90) for y in(-45,45)]+[T(x,-64,-60)@R('x',90) for x in(-78,78)])
for a,b in((0,1),(2,3)): p=[(-70,71,-88),(-48,71,-88),(48,71,-88),(70,71,-88)]; cv('plug-lockwire',lockwire(np.array(p[a])+(8,0,0),np.array(p[b])-(8,0,0),.6),'stainless')
for n,s,mt in dataplate(58,30,1,12): cv(n,s,mt,T(0,58.1,88)@R('x',-90)@R('z',180))
cover=extr(slab(84,34,6),4,[(sx*35,sy*11,2.2) for sx in(-1,1) for sy in(-1,1)]); cv('cover-plate',cover,'machined',T(0,-61,72)@R('x',90)@T(0,0,-6)) if False else None
# bracket to the band: back plate, two pierced side plates, foot plate with a weld all round
YB=-359.2; ZB=-126.6
cv('back-plate',box(170,9,150,2)-union([cyl(16,30,seg=20,z=-15).transform((T(x,0,z)@R('x',90))[:3]) for x in(-30,30) for z in(-30,30)]),'silver_paint',T(0,-68.6,-30)); cv('back-bolt',bolt(10,30),'bolt',[T(x,-73.2,z)@R('x',90) for x in(-66,66) for z in(-88,-50,-8,28)]); cv('back-washer',washer(10),'bolt',[T(x,-73.1,z)@R('x',90) for x in(-66,66) for z in(-88,-50,-8,28)])
cv('foot-plate',box(200,11,170,3),'silver_paint',T(-40,YB+6,ZB)); W=np.array([(x-40,0,z+ZB) for x,z in slab(202,172,5,3)]); cv('foot-weld',bead(W+(0,YB+4,0),5,True),'braze')
prof=[(YB+11,-190),(YB+11,-70),(-73.2,30),(-73.2,-92)]; ho=[(-300,-126,24),(-240,-98,21),(-185,-72,18),(-135,-48,15)]
sp_=extr(prof,6,ho,z=-3).transform(np.array([[0,0,1,0],[1,0,0,0],[0,1,0,0]],float)); cv('side-plate',sp_,'silver_paint',[T(x,0,0) for x in(-62,46)],'carries the block off the band')
cv('side-plate-lip',ring(27.5,24.05,-6,6,24),'silver_paint',[T(x,-300,-126)@R('y',90) for x in(-62,46)]); cv('side-plate-lip',ring(24,21.05,-6,6,24),'silver_paint',[T(x,-240,-98)@R('y',90) for x in(-62,46)]); cv('side-plate-lip',ring(21,18.05,-6,6,24),'silver_paint',[T(x,-185,-72)@R('y',90) for x in(-62,46)])
cv('cross-tube',cyl(9,102,seg=16,z=-59),'silver_paint',[T(0,y,z)@R('y',90) for y,z in((-270,-160),(-270,-60),(-140,-90),(-140,-4))]); cv('plate-weld',bead([(0,0,0),(0,0,110)],4),'braze',[T(x+d,YB+12,-186) for x in(-62,46) for d in(-4,4)]); cv('plate-weld',bead([(0,0,0),(0,0,112)],4),'braze',[T(x+d,-74,-88) for x in(-62,46) for d in(-4,4)])
# ------------------------------------------------------------------ cartridge manifold on the far side: plain museum exterior (assumed detail)
HY_=at((HYPERGOL[0]-5,0,HYPERGOL[2]),(0,1,0),(-1,0,0)); hy=lambda n,s,mt,Ms=None,job='': m.add('cartridge-'+n,s,mt,HY_ if Ms is None else [HY_@M for M in (Ms if isinstance(Ms,list) else [Ms])],job)   # +z = +y, +x = outward, +y = up
body=rev([(0,-104),(40,-104),(40,-98),(36,-94),(36,-40),(43,-34),(43,34),(38,40),(38,70),(46,74),(46,84),(0,84)],40)-cyl(27,150,seg=28,z=-70)-union([cyl(3.1,20,seg=8,z=72).translate((41.3*math.cos(a),41.3*math.sin(a),0)) for a in np.arange(8)*PI/4 if False] or [cyl(1,1,z=999)])
hy('manifold-body',body+box(40,56,56,4).translate((14,0,0)),'cast'); hy('liner',ring(26.9,24,-69,82,28),'stainless'); hy('gasket',ring(45,27,84,85.4,36),'teflon')
hy('end-cap',rev([(0,85.5),(46,85.5),(46,95),(40,99),(26,99),(24,112),(0,112)],40)+extr(poly(6,15),14,z=111),'machined'); hy('cap-bolt',bolt(6,22,seg=8),'bolt',around(8,36.5,95.9)); hy('cap-bolt-washer',washer(6),'bolt',around(8,36.5,95.05)); hy('cap-lockwire',lockwire((36.5,5,98),(25.8+4,25.8-4,98),.5),'stainless',[R('z',45*k) for k in(0,2,4,6)])
hy('end-block',box(70,88,46,4).translate((6,0,-127.5)),'machined'); hy('block-bolt',bolt(8,40,seg=8),'bolt',[T(6+a*27,b*36,-150.5)@R('x',180) for a in(-1,1) for b in(-1,1)]); hy('block-plug',pl,'stainless',[T(41,y,-127)@R('y',90) for y in(-28,28)]+[T(6,44,-138)@R('x',-90),T(6,-44,-127)@R('x',90)])
hy('clamp-ring',ring(41,36.05,-64,-52,40)+box(14,12,12,1).translate((0,44,-58)),'stainless'); hy('clamp-ring-bolt',bolt(5,16,'cap',8),'bolt',[T(7,45,-58)@R('y',90)]); hy('girth-bead',bead(arc(43,0,360,0,40)[:-1],2.6,True),'braze',[T(0,0,-33),T(0,0,33)])
SW=T(33,0,0); hy('switch-base',box(8,48,48,1.5),'machined',SW@T(4,0,0)); hy('position-switch',box(30,36,40,3),'black_steel',SW@T(23,0,0),'shows whether the cartridge is home'); hy('switch-lid',box(3,32,36,1),'aluminium',SW@T(39.5,0,0)); hy('switch-screw',bolt(4,8,'pan',8),'bolt',[SW@T(8,a*20.5,b*20.5)@R('y',90) for a in(-1,1) for b in(-1,1)]+[SW@T(41,a*12.5,b*14.5)@R('y',90) for a in(-1,1) for b in(-1,1)])
for n,s,mt in plug(9.5,32): hy('switch-'+n,s,mt,SW@T(24,0,-20)@R('x',180)) 
for z,h in((-34+16,58),(52,46)):
    for sgn in((1,) if z<0 else (1,-1)):
        F=T(0,sgn*(28 if z<0 else 37),z)@R('x',-90*sgn); r=8; hy('port-flange',flange(23,7,7,4,17,5.4,1)+cyl(13,9,seg=20,z=7)-cyl(7,40,seg=16,z=-3),'machined',F@R('z',45)); hy('port-bolt',bolt(5,12,seg=8),'bolt',[F@R('z',45)@M for M in around(4,17,7)]); hy('port-tube',cyl(r,h,seg=16,z=16),'stainless',F); hy('port-cap',rev([(0,0),(r+3.5,0),(r+3.5,14),(r,19),(0,19)],18)-cyl(r+.05,10,seg=16,z=-1),'red',F@T(0,0,h+7)); hy('port-weld',torus(8.6,1.8,20,8),'braze',F@T(0,0,16))
for z in(-82,20):                                   # saddles against the fuel manifold ring behind
    rr=36 if z<0 else 43; hy('saddle-strap',ring(rr+3,rr+.05,-9,9,40),'stainless',T(0,0,z)); hy('saddle-ear',box(6,24,18,1).translate((0,rr+14,0)),'stainless',[T(0,0,z),T(0,0,z)@R('z',180)]); hy('saddle-bolt',bolt(6,40,seg=8),'bolt',[T(3,s*(rr+17),z)@R('y',90) for s in(-1,1)])
    hy('saddle-post',box(30,20,18,2),'steel',[T(-18.5,s*(rr+16),z) for s in(-1,1)])
hy('mount-plate',box(9,140,130,2),'steel',T(-38,0,-31)); hy('mount-pad',box(24,60,50,2),'rubber',[T(-54,s*20,-31) for s in(0,)])
for n,s,mt in dataplate(44,24,1,21): hy(n,s,mt,T(42.2,0,-127)@R('y',90)@R('z',90))
m.save()
