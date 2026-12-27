import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('stand')
# Outdoor test stand round the engine, seen from outside. Scenery: every size, position and sign in this file is assumed, drawn after what photographs of such stands show.
import collections
Q=collections.OrderedDict(); S2=math.sqrt(2)
def put(name,mat,key,make,M,job=''):
    k=(name,mat,key)
    if k not in Q: Q[k]=(make(),[],job)
    Q[k][1].extend([M] if isinstance(M,np.ndarray) else list(M))
def flush():
    for (n,mat,k),(s,L,j) in Q.items(): m.add(n,s,mat,L,j)
def UV(u,v,z): return V((u+v)/S2,(u-v)/S2,z)      # u = right in the picture, v = towards the camera
def B(d,P,n,grip=0,kind='frame-bolt',mat='bolt'):
    P=V(*P); n=V(*n); n/=np.linalg.norm(n); g=grip or d*1.5
    put(kind,mat,(d,round(g)),lambda: bolt(d,g+d*(.95 if grip else 0),'hex',8),at(P+n*d*.14,n)); put('bolt-washer','galvanised',d,lambda: washer(d),at(P,n))
    if grip: put('frame-nut',mat,d,lambda: nut(d),at(P-n*grip,-n))
def isec(h,b,tw,tf,c=3,f=14):
    q=[(h/2,b/2-c),(h/2-c,b/2),(h/2-tf+c,b/2),(h/2-tf,b/2-c),(h/2-tf,tw/2+f),(h/2-tf-f*.3,tw/2+f*.3),(h/2-tf-f,tw/2)]; q=q+[(-x,y) for x,y in q[::-1]]; return q+[(-x,-y) for x,y in q]
def beam(kind,p,q,h=300,b=300,tw=12,tf=18,up=(0,0,1),stiff=0,mat='structural',job='carries the stand',s0=0):
    p,q=V(*p),V(*q); L=float(np.linalg.norm(q-p)); F=at(p,q-p,up); put(kind,mat,(h,b,tw,tf,round(L)),lambda: extr(isec(h,b,tw,tf),L),F,job)
    if stiff:
        n=max(1,int((L-2*s0)/stiff)); w=(b-tw)/2-4
        for k in range(n+1): put('web-stiffener',mat,(h,b,tf),lambda: box(h-2*tf-.4,w,10,2),[F@T(0,s*(tw/2+w/2),s0+30+(L-2*s0-60)*k/n) for s in(-1,1)],'keeps the web from buckling')
    return F,L
def splice(F,s,h=300,b=300,tw=12,tf=18):
    """web and flange cover plates with their bolts, at distance s along a beam"""
    for e in(-1,1):
        put('web-splice-plate','structural',(h,),lambda: box(h-2*tf-50,12,420,2),F@T(0,e*(tw/2+6),s),'joins two lengths of beam')
        for x in(-.27,0,.27):
            for z in(-160,-90,90,160): M=F@T(x*h,e*(tw/2+12),s+z); B(20,M[:3,3],F[:3,1]*e,0)
    put('flange-splice-plate','structural',(b,),lambda: box(14,b-20,520,2),F@T(-h/2-7,0,s),'joins two lengths of beam')
    for y in(-.33,.33):
        for z in(-210,-140,-70,70,140,210): M=F@T(-h/2-14,y*b,s+z); B(20,M[:3,3],-F[:3,0],0)
# ---------------------------------------------------------------- 1 the underside: beams z 2000..2300, corrugated steel on them
XL=[4150,2250,-1250,-3600,-6500,-9500]; YL=[-4150,-1450,1450,3600,6500,9500]; Z0,Z1=2000,2300; ZM=2150; END=12000
for i,x in enumerate(XL):
    F,L=beam('floor-beam',(x,-4300,ZM),(x,END,ZM),stiff=0)
    for y in YL:
        for e in(-1,1):
            if (e>0 and i==0) or (e<0 and i==len(XL)-1 and False): continue
            put('connection-plate','structural',0,lambda: box(16,280,263.6,2),T(x+e*142,y,ZM),'takes the end plate of the cross beam')
    for y in np.arange(-3800,END,725):
        if min(abs(y-q) for q in YL)>200: put('web-stiffener','structural','x',lambda: box(138,10,263.6,2),[T(x+e*76,y,ZM) for e in(-1,1)],'keeps the web from buckling')
    splice(F,4300+2500+ (700 if i%2 else 0))
def bay(x0,x1,y,kind='cross-beam',h=300):
    beam(kind,(x0,y,ZM),(x1,y,ZM),stiff=700,s0=60)
    for x,e in((x0,1),(x1,-1)):
        if x<=-END+10: continue
        put('end-plate','structural',0,lambda: box(16,296,296,3),T(x-e*8,y,ZM),'bolted joint of the cross beam')
        for a in(-100,100):
            for z in(-95,0,95): B(20,(x,y+a,ZM+z),(e,0,0),32)
xs=sorted(XL)
for y in YL:
    beam('cross-beam',(-END,y,ZM),(-9500-150-16,y,ZM),stiff=700,s0=60)
    put('end-plate','structural',0,lambda: box(16,296,296,3),T(-9658,y,ZM)); [B(20,(-9666,y+a,ZM+z),(-1,0,0),32) for a in(-100,100) for z in(-95,0,95)]
    for a,b in zip(xs[:-1],xs[1:]): bay(a+166,b-166,y)
# lighter joists between the cross beams, on cleats
for a,b in zip(xs[:-1],xs[1:]):
    for y in (-2800,2525,5050,8000,11000):
        beam('floor-joist',(a+20,y,2195),(b-20,y,2195),h=200,b=100,tw=7,tf=10)
        for x,e in((a+6,1),(b-6,-1)):
            put('joist-cleat','structural',e,lambda: box(100,10,150,2),T(x+e*52,y+9,2190)); [B(16,(x+e*dx,y+14,2190+z),(0,1,0)) for dx in(35,75) for z in(-45,45)]
# corrugated sheets laid along x, 76 mm pitch
def corr(n,L,t=2.0,p=76.2,d=9.5):
    x=np.linspace(-n*p/2,n*p/2,n*8+1); y=d*np.cos(2*PI*x/p); return extr(list(zip(x,y))+list(zip(x[::-1],y[::-1]-t)),L)   # width along x, waves along y, length along z
W=12*76.2; hole=box(3200,2600,400).translate((500,0,2300)); lay=np.array([[0,0,1,0],[1,0,0,0],[0,1,0,0],[0,0,0,1.]]); y=-4300+W/2-20; k=0; base=corr(12.6,3100) if False else corr(13,3100)
while y<END+200:
    for j in range(6):
        x=4310-3100-j*3000; M=T(x,y,2311.5+(k%2)*2.2+(j%2)*4.4)@lay
        if abs(y)<1300+W/2+40 and x<2100 and x+3100>-1100: s=move(base,M)-hole; m.add('corrugated-sheet',s,'corrugated',None,'the underside')
        elif j==5: put('corrugated-sheet','corrugated',1,lambda: corr(13,1620),T(-12310,y,2311.5+(k%2)*2.2+4.4)@lay,'the underside')
        else: put('corrugated-sheet','corrugated',0,lambda: base,M,'the underside')
    y+=W; k+=1
# steel angle trim round the opening
for p,q,up in (((-1100,-1300,2300),(2100,-1300,2300),(0,1,0)),((2100,1300,2300),(-1100,1300,2300),(0,-1,0)),((2100,-1300,2300),(2100,1300,2300),(-1,0,0)),((-1100,1300,2300),(-1100,-1300,2300),(1,0,0))):
    L=float(np.linalg.norm(V(*q)-V(*p))); put('opening-kerb','yellow_paint',round(L),lambda: extr([(0,0),(0,140),(-8,140),(-8,8),(-90,8),(-90,0)],L),at(p,V(*q)-V(*p),up),'edge of the opening')
# ---------------------------------------------------------------- 2 cladding over the front edges
def clad(p,d,n,out):
    d=V(*d); out=V(*out)
    for k in range(n):
        M=np.eye(4); M[:3,0]=d; M[:3,1]=np.cross((0,0,1),d); M[:3,2]=(0,0,1); M[:3,3]=V(*p)+d*(W*(k+.5))+out*(k%2)*2.2; put('cladding-sheet','corrugated',0,lambda: corr(13,3000),M,'weather skin')
clad((4330,-4300,2240),(0,1,0),18,(1,0,0)); clad((-12100,-4330,2240),(1,0,0),18,(0,-1,0))
for z in(2420,3300,4300,5150):
    beam('cladding-rail',(4262,-4250,z),(4262,END,z),h=90,b=100,tw=8,tf=8,up=(1,0,0)); beam('cladding-rail',(-END,-4262,z),(4200,-4262,z),h=90,b=100,tw=8,tf=8,up=(0,1,0))
# ---------------------------------------------------------------- 3 load frame and thrust adapter
ZL=2100
for x in(-330,330):
    beam('load-girder',(x,-1275,ZL),(x,1275,ZL),h=400,b=300,tw=22,tf=32,stiff=255,s0=20,job='takes the push of the engine')
    for e in(-1,1):
        put('load-end-plate','structural',0,lambda: box(330,24,400,3),T(x,e*1287.5,ZL)); put('load-connection-plate','structural',0,lambda: box(330,20,263.6,2),T(x,e*1310,ZM))
        for a in(-120,120):
            for z in(-60,20,100,160): B(27,(x+a,e*1275.5,ZL+z),(0,-e,0),44)
        put('knee-gusset','structural',e,lambda: move(extr([(0,0),(-260,0),(0,-200)] if e>0 else [(0,0),(260,0),(0,-200)],16),np.array([[0,0,1,-8],[1,0,0,0],[0,1,0,0],[0,0,0,1.]])),T(x,e*1275,1900))
for y in(-330,330):
    beam('load-cross-girder',(-180+2,y,ZL),(180-2,y,ZL),h=400,b=220,tw=20,tf=28); beam('load-outrigger',(-1084,y,ZM),(-482,y,ZM),h=300,b=200,tw=14,tf=20,stiff=250,s0=20)
    put('end-plate','structural','o',lambda: box(16,220,296,3),T(-1092,y,ZM)); put('connection-plate','structural',0,lambda: None,T(-1108,y,ZM)); [B(20,(-1084,y+a,ZM+z),(1,0,0),32) for a in(-80,80) for z in(-95,0,95)]
m.add('adapter-top-plate',box(1000,1000,40,4)-cyl(200,100,z=-50),'structural',T(0,0,1880),'spreads the load into the girders')
m.add('thrust-adapter',rev([(130,1541.4),(275,1541.4),(277,1544),(277,1583),(275,1585),(236,1589),(240,1610),(430,1815),(520,1822),(520,1860),(330,1860),(130,1620)],96)-union([cyl(17,60,z=1540,seg=12).translate((254*math.cos(a),254*math.sin(a),0)) for a in np.arange(16)*PI/8]),'structural',None,'cone that joins the gimbal to the frame')
m.add('adapter-rib',move(extr([(226,1590),(268,1590),(500,1815),(500,1821),(428,1821),(236,1612)],18),np.array([[1,0,0,0],[0,0,1,-9],[0,1,0,0],[0,0,0,1.]])),'structural',around(16,0,0,11.25),'stiffens the cone')
m.add('adapter-weld',bead(arc(434,0,357,1815),7,True),'braze')
for A in around(16,254,1585): B(30,A[:3,3],(0,0,1),0,'adapter-bolt')
for A in around(24,490,1822): B(24,A[:3,3],(0,0,-1),0,'adapter-bolt')
for x in(-330,330):
    for y in(-420,-150,150,420):
        for e in(-100,100): B(27,(x+e,y,1860),(0,0,-1),0,'adapter-bolt') if math.hypot(x+e,y)>545 else None
# ---------------------------------------------------------------- 4 feed pipes up from the inlets
for y,ro,rf,n in((0,205,268,24),(-656.8,150,196,20),(656.8,150,196,20)):
    M=T(PX,y,0); key=ro; put('feed-flange','galvanised',key,lambda: flange(rf,ro-14,30,n,rf-28,20),[M@T(0,0,z) for z in(1952,2440,2472,3500)]); put('feed-gasket','rubber',key,lambda: gasket(rf-50,ro-14,2),M@T(0,0,2470))
    put('feed-bellows','stainless',key,lambda: bellows(ro-8,20,42,7,2.5),M@T(0,0,1982)); put('feed-pipe','galvanised',key,lambda: ring(ro,ro-14,0,158),M@T(0,0,2282)); put('feed-pipe','galvanised',(key,1),lambda: ring(ro,ro-14,0,996),M@T(0,0,2503))
    put('feed-pipe-collar','structural',key,lambda: ring(ro+18,ro,0,70)+box(26,2*ro+240,70,3)-cyl(ro+.05,90,z=-10),M@T(0,0,2330)); [B(20,(p[0],p[1],1982),(0,0,1),0,'feed-bolt') for p in [(PX+(rf-28)*math.cos(2*PI*k/n),y+(rf-28)*math.sin(2*PI*k/n)) for k in range(n)]]
    for k in range(n): a=2*PI*k/n; B(20,(PX+(rf-28)*math.cos(a),y+(rf-28)*math.sin(a),2440),(0,0,-1),62,'feed-bolt')
    for e in(-1,1):
        put('hanger-rod','galvanised','f',lambda: cyl(9,900,seg=8),M@T(0,e*(ro+95),2365)); put('hanger-rod-nut','bolt','f',lambda: nut(18),[M@T(0,e*(ro+95),2365),M@at((0,e*(ro+95),2295),(0,0,-1))])
for x in(PX-420,PX+420): beam('pipe-support-channel',(x,-1500,2400),(x,1500,2400),h=200,b=90,tw=8,tf=12)
for y in(-1080,-330,330,1080): beam('pipe-support-cross',(PX-415,y,3170),(PX+415,y,3170),h=120,b=80,tw=7,tf=10)
# ---------------------------------------------------------------- 5 columns, rakers, bracing down to the deck
ZD=-7600
def gusset(p,n,ax,sz=420,t=16,mat='structural'):
    """bolted corner plate at p in the plane with normal n; ax = direction the plate leans"""
    M=at(p,n,ax); put('gusset-plate',mat,(sz,t),lambda: extr([(-sz/2,-sz*.5),(sz*.25,-sz*.5),(sz*.5,-sz*.2),(sz*.5,sz*.2),(sz*.25,sz*.5),(-sz/2,sz*.5)],t),M,'joins the braces to the column')
    for a in(-.36,-.12,.12,.36): B(20,(M@V(-sz*.38,a*sz,t,1))[:3],n,0)
    for a in(-.25,.0,.25): B(20,(M@V(sz*.28,a*sz*.6,t,1))[:3],n,0)
def foot(p,w=700):
    x,y,_=p; put('footing','deck',w,lambda: box(w+300,w+300,160,18,True),T(x,y,ZD)); put('base-plate','structural',w,lambda: box(w,w,50,4,True),T(x,y,ZD+160))
    for a in(-1,1):
        for b in(-1,1): put('anchor-stud','bolt',0,lambda: stud(36,140)+nut(36),T(x+a*(w/2-60),y+b*(w/2-60),ZD+210)); put('bolt-washer','galvanised',36,lambda: washer(36,6),T(x+a*(w/2-60),y+b*(w/2-60),ZD+210))
def column(x,y):
    F,L=beam('column',(x,y,ZD+210),(x,y,Z0-24),h=400,b=380,tw=20,tf=30,up=(1,0,0),stiff=1600,s0=200); foot((x,y,0)); put('column-cap','structural',0,lambda: box(460,440,24,3),T(x,y,Z0-12)); [B(24,(x+a*195,y+b*170,Z0-24),(0,0,-1)) for a in(-1,1) for b in(-1,1)]
    for a in(-1,1):
        for b in(-1,1): put('column-foot-gusset','structural',(a,b),lambda: move(extr([(0,0),(130,0),(130,20),(20,260),(0,260)],14),np.array([[a,0,0,0],[0,0,1,-7],[0,1,0,0],[0,0,0,1.]])) if a>0 else move(extr([(0,0),(-130,0),(-130,20),(-20,260),(0,260)],14),np.array([[1,0,0,0],[0,0,1,-7],[0,1,0,0],[0,0,0,1.]])),T(x+a*200,y+b*120,ZD+210))
LV=[-7100,-4300,-1300,1600]
def bent(A,Bq,n):
    """two columns with struts and crossed braces between; n = side the plates sit on (towards the camera)"""
    a,b=V(*A,0),V(*Bq,0); d=(b-a)/np.linalg.norm(b-a); n=V(*n); half=200 if abs(d[0])>.5 else 190; off=0
    for z in LV[1:]: beam('strut',a+d*(half+2)+V(0,0,z),b-d*(half+2)+V(0,0,z),h=220,b=200,tw=10,tf=14,stiff=600,s0=40)
    face=190 if abs(n[1])>.5 else 200
    for z0,z1 in zip(LV[:-1],LV[1:]):
        for j,(p,q) in enumerate((((a,z0),(b,z1)),((b,z0),(a,z1)))):
            P,Qq=p[0]+V(0,0,p[1])+n*(face+40+j*60-22),q[0]+V(0,0,q[1])+n*(face+40+j*60-22); e=(Qq-P)/np.linalg.norm(Qq-P); beam('cross-brace',P+e*120,Qq-e*120,h=120,b=56,tw=8,tf=10,up=np.cross(e,n))
        for c,s in((a,1),(b,-1)):
            for z in(z0,z1): gusset(c+n*(face+.2)+V(0,0,z)+d*s*30,n,d*s)
        c=(a+b)/2+V(0,0,(z0+z1)/2)+n*(face+16); put('brace-spacer','structural',0,lambda: box(200,200,12,2),at(c+n*30,n)); [B(20,c+n*36+d*u+V(0,0,w),n) for u in(-70,70) for w in(-70,70)]
E1,E2=(-1250,6500),(-1250,9500); W1,W2=(-6500,1450),(-9500,1450)
for c in(E1,E2,W1,W2,(2250,6500),(-6500,-1450)): column(*c)
bent(E1,E2,(1,0,0)); bent(W2,W1,(0,-1,0))
def raker(t,b,name='raker'):
    """leaning plate girder from the underside of a floor beam down to the deck"""
    t,b=V(*t),V(*b); d=(b-t)/np.linalg.norm(b-t); L=float(np.linalg.norm(b-t)); up=V(0,0,1); F=at(t-d*600,d,up); s=move(extr(isec(620,380,18,30),L+1200),F).trim_by_plane((0,0,-1),-(Z0-30)).trim_by_plane((0,0,1),ZD+210); m.add(name,s,'structural',None,'leaning leg, spreads the load')
    for k in range(1,11):
        for e in(-1,1): put('raker-stiffener','structural',0,lambda: box(559.6,178,14,2),F@T(0,e*(9+89),600+L*k/11.))
    for k in range(1,11):
        for e in(-1,1): put('raker-cover-plate','structural',0,lambda: box(16,300,560,3),F@T(e*318,0,600+L*k/11.-430)) if k%3==0 else None
        if k%3==0: [B(24,(F@V(e*326,a,600+L*k/11.-430+c,1))[:3],F[:3,0]*e) for e in(-1,1) for a in(-110,110) for c in(-220,-75,75,220)]
    h=V(d[0],d[1],0); h/=np.linalg.norm(h); up2=h
    put('raker-cap','structural',0,lambda: box(1050,440,30,4),at((*t[:2],Z0-15),(0,0,1),h)); foot((b[0],b[1],0),900)
    for a in(-470,-420,420,470): pass
    for a in(-120,120):
        for c in(-100,100): B(27,(t[0]+h[0]*0+(a if abs(h[1])>.5 else c),t[1]+(c if abs(h[1])>.5 else a),Z0+18),(0,0,1),48)
    return F,L,d
ER=raker((850,3600,Z0),(850,8300,ZD)); WR=raker((-3600,-850,Z0),(-8300,-850,ZD))
# ties from the leaning legs back to the columns
def ry(z): return 3600+(Z0-z)/(Z0-ZD)*4700
for z in(-1300,-4300):
    if ry(z)<6500+200: beam('raker-tie',(850,ry(z),z-0),(850,6500-0,z),h=220,b=200,tw=10,tf=14) if False else None
beam('raker-tie',(-1050,6500,-3700),(640,6500,-3700),h=220,b=200,tw=10,tf=14,stiff=500,s0=50); beam('raker-tie',(-6500,1260,-3700),(-6500,-640,-3700),h=220,b=200,tw=10,tf=14,stiff=500,s0=50)
beam('raker-tie',(1060,6500,-3700),(2050,6500,-3700),h=220,b=200,tw=10,tf=14); beam('raker-tie',(-6500,-1060,-3700),(-6500,-1260,-3700),h=220,b=200,tw=10,tf=14)
# ---------------------------------------------------------------- 6 deck with its rail
import manifold3d as _m
DX=(-12500,12500); pit=[(-4200,-10281),(10281,4200),(-2000,4200),(-2000,12600),(-4200,12600)]; pit=[(-4200,-10281),(10281,4200),(-2000,4200),(-2000,10600),(-12600,10600),(-12600,3000),(-4200,3000)]
slabP=CrossSection([[(-13000,-13000),(13000,-13000),(13000,10600),(-13000,10600)]])-CrossSection([pit])-CrossSection([[(3500,-13001),(13001,-13001),(13001,-3500)]])
for i in range(9):
    for j in range(8):
        c=slabP^CrossSection.square((2988,2988)).translate((-13000+i*3000+6,-13000+j*3000+6))
        if c.area()<2e4: continue
        for q in c.decompose(): m.add('deck-slab',(q.offset(-10,_m.JoinType.Miter,2).extrude(12)+Manifold.identity() if False else q.extrude(420)).translate((0,0,ZD-420)),'deck',None,'concrete deck')
def rail(P,closed=False,z=ZD,kick=True,mat='galvanised',base=True,sp=1450):
    """handrail 1.1 m high along a polyline: posts on base plates, top and middle rail, kick plate"""
    P=[V(*p) for p in P]
    for a,b in zip(P[:-1],P[1:]):
        L=float(np.linalg.norm(b-a)); d=(b-a)/L; n=max(1,round(L/sp)); h=V(d[0],d[1],0); nn=V(-h[1],h[0],0); nn/=np.linalg.norm(nn)
        for zz,r in((1100,24),(560,19)): put('hand-rail' if zz>1000 else 'knee-rail',mat,(r,round(L)),lambda: cyl(r,L+2*r,seg=12,z=-r),at(a+V(0,0,zz),d),'keeps people from the edge')
        if kick: K=at(a+V(0,0,85)+nn*31,d,(0,0,1)); put('kick-plate',mat,round(L),lambda: box(150,6,L,1.5,False).translate((0,0,L/2)),K,'keeps tools from falling')
        for k in range(n+1):
            p=a+(b-a)*k/n; put('rail-post',mat,0,lambda: cyl(24,1090,seg=12),T(*p)); put('rail-collar',mat,0,lambda: ring(34,24,0,60,14),[T(*(p+V(0,0,zz))) for zz in(530,1062)])
            if base:
                put('post-base-plate',mat,0,lambda: box(140,140,12,2,True)-cyl(24.05,60,seg=12,z=-20),T(*p)@R('z',45)); [B(12,p+V(a_*70,b_*70,12)if False else p+V(*(np.array([[.7071,-.7071],[.7071,.7071]])@(a_*50,b_*50)),12),(0,0,1),0,'anchor-bolt') for a_ in(-1,1) for b_ in(-1,1)]
rail([UV(-10000,4480,ZD),UV(10000,4480,ZD)])

rail([(-4320,-9500,ZD),(-4320,-3000,ZD)]); rail([(3000,4320,ZD),(9500,4320,ZD)]); rail([(-4320,2880,ZD),(-12000,2880,ZD)]); rail([(-1880,4320,ZD),(-1880,10400,ZD)]); rail([(-1880,4320,ZD),(-300,4320,ZD)]); rail([(-4320,300,ZD),(-4320,2880,ZD)])
MIR=lambda p: V(-p[1],-p[0],*p[2:]); SIDE=((lambda p: V(*p),-1250),(MIR,-1450))       # the left half of the stand mirrors the right half about the camera line
def dirn(g,d): return g(d)
# ---------------------------------------------------------------- 7 water pipes, 300 mm
def handwheel(r): return union([torus(r,r*.09,24,8),cyl(r*.2,r*.3,seg=12,z=-r*.15)]+[move(cyl(r*.06,r,seg=6),at((0,0,0),(math.cos(a),math.sin(a),0))) for a in np.arange(5)*2*PI/5])
def spray(M,r=38,mat='fire_red'):
    """branch nozzle: saddle on the pipe, nipple, hexagon, brass tip. +z of M is the way it points, origin on the pipe skin"""
    for n,sh,mt in (('nozzle-saddle',ring(r*1.9,r*.8,-14,16,20),mat),('nozzle-nipple',ring(r,r*.75,16,150,16),'galvanised'),('nozzle-hex',extr(poly(6,r*1.4),50,z=150)-cyl(r*.7,60,seg=12,z=145),'bronze'),('nozzle-tip',rev([(r*.7,200),(r*1.1,200),(r*.72,330),(r*.80,335),(r*.80,350),(r*.42,350),(r*.42,330)],16),'bronze')): put(n,mt,r,lambda: sh,M,'throws water')
zw=-3000; RW=162
for g,c in SIDE:
    X=250; js=[3460,5250,6950,7550,9700]; ends=[3460]+js[1:]+[12000]; dy=g((0,1,0)); dx=g((1,0,0))
    for a,b in zip([3460,5250,7550,9700],[5250,6950,9700,12000]): put('water-pipe','galvanised',b-a,lambda: ring(RW,RW-9,0,b-a-60 if b<12000 else b-a-30,40),at(g((X,a+30,zw)),dy),'cooling water')
    for y in js:
        for e in(-1,1): put('water-flange','galvanised',0,lambda: flange(228,RW-9,29,12,196,24),at(g((X,y+e*1,zw)),dy*e))
        put('water-gasket','rubber',0,lambda: ring(178,RW-9,-1,1,32),at(g((X,y,zw)),dy))
        F=at(g((X,y,zw)),dy)
        for k in range(12): a=2*PI*k/12; P=(F@V(196*math.cos(a),196*math.sin(a),30,1))[:3]; B(22,P,dy,60,'pipe-bolt')
    F=at(g((X,3460-1,zw)),-dy); put('water-reducer','galvanised',0,lambda: rev([(RW-9,29),(RW,29),(RW,120),(96,330),(96,420),(86,420),(86,335),(RW-9,122)],40),F); put('water-end-nozzle','bronze',0,lambda: rev([(86,420),(118,420),(118,455),(100,470),(64,700),(74,706),(74,730),(52,730),(52,700),(86,470)],28),F,'throws water at the pit')
    for k in range(6): put('nozzle-lug','bronze',0,lambda: box(26,20,34,3),F@R('z',60*k)@T(124,0,437))
    for y in(3750,4150,4550,4950,5700,6200): d=g((0,-.55,0))+V(0,0,-.83); d/=np.linalg.norm(d); spray(at(g((X,y,zw))+d*RW,d))
    for y in(3600,5080,8600,11000):    # hangers: split clamp, two rods, plate under the floor
        for e in(-1,1):
            z0=1450 if False else 1990; put('hanger-rod','galvanised','w',lambda: cyl(11,z0-zw,seg=8),T(*g((X+e*214,y,zw)))); put('hanger-rod-nut','bolt','w',lambda: nut(22),[T(*g((X+e*214,y,zw+16))),at(g((X+e*214,y,zw-16)),(0,0,-1))]); put('turnbuckle','galvanised',0,lambda: extr(slab(52,34,10),190)-box(24,60,130).translate((0,0,95))-cyl(11.2,400,seg=12,z=-50),T(*g((X+e*214,y,zw+1500))))
        put('pipe-clamp-half','galvanised',0,lambda: (ring(RW+12,RW+.2,-35,35,40)+box(130,30,70,3).translate((RW+62,0,0))+box(130,30,70,3).translate((-RW-62,0,0)))-cyl(RW+.2,90,seg=40,z=-45)-union([move(cyl(11.2,60,seg=10,z=-30),T(e*214,0,0)@R('x',90)) for e in(-1,1)]),at(g((X,y,zw)),dy,dx),'holds the pipe')
        if min(abs(y-q) for q in(3600,6500,9500))>100: beam('hanger-beam',g((X-900,y,1935)),g((X+900,y,1935)),h=100,b=100,tw=7,tf=10) if False else None; put('hanger-plate','structural',0,lambda: box(560,160,14,2),at(g((X,y,1993)),(0,0,1),dx))
    # gate valve
    F=at(g((X,6980,zw)),dy,(0,0,1)); put('valve-body','fire_red',0,lambda: union(rev([(150,2),(200,2),(205,60),(230,140),(248,270),(230,400),(205,480),(200,538),(150,538)],40),move(union(cyl(150,320,seg=32),ring(205,40,290,325,32),rev([(0,327),(205,327),(205,360),(130,372),(92,520),(60,540),(60,600),(0,600)],32)),at((0,0,270),(1,0,0)))),F,'shuts the water off')
    M=F@at((0,0,270),(1,0,0)); put('valve-stem','ground',0,lambda: cyl(19,330,seg=12,z=600),M); put('valve-handwheel','yellow_paint',0,lambda: handwheel(210),M@T(0,0,800)); put('valve-yoke','fire_red',0,lambda: union(box(22,40,200,3).translate((70,0,640)),box(22,40,200,3).translate((-70,0,640)),box(170,60,24,3).translate((0,0,748)))-cyl(19.2,300,seg=12,z=600),M)
    for k in range(12): a=2*PI*k/12; P=(M@V(178*math.cos(a),178*math.sin(a),360,1))[:3]; B(18,P,M[:3,2],0,'pipe-bolt')
# ---------------------------------------------------------------- 8 red fire pipe
RF=84
def coupling(M): 
    put('fire-coupling','fire_red',0,lambda: ring(RF+16,RF+.1,-32,32,28)+box(24,2*RF+110,52,4)-cyl(RF+.1,90,seg=28,z=-45),M,'joins two lengths of fire pipe'); put('coupling-bolt','bolt',0,lambda: bolt(14,50,seg=8),[M@at((12.2,e*(RF+38),0),(1,0,0)) for e in(-1,1)]); put('coupling-nut','bolt',0,lambda: nut(14),[M@at((-12.2,e*(RF+38),0),(-1,0,0)) for e in(-1,1)])
def standoff(p,n,L,r,mat='structural'):
    """clamp and short post holding a pipe off a steel face; p = pipe centre, n = way to the face, L = distance"""
for g,c in SIDE:
    dy=g((0,1,0)); y0=6500-190-150; P=[g((c,y0,ZD+20)),g((c,y0,1700)),g((c,2800,1700))]; m.add('fire-pipe',pipe(P,RF,RF-7,190),'fire_red',None,'water for fire fighting')
    put('fire-floor-flange','fire_red',0,lambda: flange(142,RF-7,20,8,118,18),T(*g((c,y0,ZD)))); [B(16,g((c+118*math.cos(a),y0+118*math.sin(a),ZD+20)),(0,0,1),0,'pipe-bolt') for a in np.arange(8)*PI/4]
    for z in(-6950,-5400,-3900,-2300,-800,900): coupling(T(*g((c,y0,z))))
    for y in(5700,4500,3300): coupling(at(g((c,y,1700)),dy,(0,0,1)))
    for z in(-6100,-4700,-3100,-1700,100,1200):
        put('pipe-bracket','structural',0,lambda: union(ring(RF+8,RF+.1,-22,22,28),box(8,300,44,2).translate((0,0,0))-cyl(RF+4,60,z=-30),box(20,40,44,2).translate((RF+16,0,0)))+box(150-RF-10,12,44,2).translate((RF+6+(150-RF-10)/2,0,0)),at(g((c,y0,z)),(0,0,1),dy)); put('bracket-foot','structural',0,lambda: box(10,160,120,2),at(g((c,y0+144.5,z)),(0,0,1),dy)); [B(14,g((c+a*60,y0+139.5,z+b*40)),-dy,0) for a in(-1,1) for b in(-1,1)]
    for y in(5900,4900,3900,3050):
        put('fire-hanger-strap','galvanised',0,lambda: ring(RF+7,RF+.1,-18,18,28)+cyl(8,215,seg=8,z=RF+3).transform(np.array([[0,0,1,0],[0,1,0,0],[-1,0,0,0.]])) if False else ring(RF+7,RF+.1,-18,18,28)+move(cyl(8,300-RF-3,seg=8,z=RF+3),at((0,0,0),(1,0,0))),at(g((c,y,1700)),dy,(0,0,1)))
    F=at(g((c,2800,1700)),-dy,(0,0,1)); put('fire-end-flange','fire_red',0,lambda: flange(142,RF-7,18,8,118,18),[F@T(0,0,-18)]); put('fire-blind-flange','fire_red',0,lambda: flange(142,1,20,8,118,18),F@T(0,0,1)); [B(16,(F@V(118*math.cos(a),118*math.sin(a),21,1))[:3],-dy,39,'pipe-bolt') for a in np.arange(8)*PI/4]
    for y in(3150,3600,4150,4700,5300): spray(at(g((c,y,1700-RF)),(0,0,-1)),22)
    # hydrant tee: two capped outlets and a wheel
    for z in(-6450,-1000):
        d0=g((0,-1,0)); C=g((c,y0,z)); put('hydrant-body','fire_red',0,lambda: ring(RF+22,RF+.1,-90,90,28)+move(rev([(0,RF+5),(70,RF+5),(62,170),(80,180),(80,230),(0,230)],24)-cyl(RF+.1,1,seg=28),at((0,0,0),(1,0,0)))-cyl(RF+.1,220,seg=28,z=-110),at(C,(0,0,1),d0),'takes a fire hose')
        for e in(-1,1):
            q=d0*1+g((e*.9,0,0)); q/=np.linalg.norm(q); put('hose-outlet','fire_red',0,lambda: rev([(0,RF+6),(38,RF+6),(38,150),(48,152),(48,172),(0,172)],20),at(C,q)); put('hose-cap','bronze',0,lambda: extr(poly(8,56),34,z=172.5)+box(24,24,26,3).translate((0,0,218)),at(C,q)); a=C+q*200+V(0,0,-50); b=C+q*110+V(0,0,-40); put('cap-chain','galvanised',e,lambda: sweep(np.array([a+(b-a)*t+V(0,0,-70*math.sin(PI*t)) for t in np.linspace(0,1,9)])-C,3),T(*C))
        put('hydrant-wheel','yellow_paint',0,lambda: handwheel(75)+cyl(9,70,seg=8,z=-68),at(C+d0*300,d0))
# hose reel on the left deck, fed from the riser
def hosereel(p,n):
    F=at(p,n,(0,0,1)); Fz=T(*p)
    put('reel-drum','fire_red',0,lambda: cyl(130,230,seg=32,z=-115)+ring(330,90,-128,-115,40)+ring(330,90,115,128,40)+cyl(34,420,seg=16,z=-210),F,'carries the hose'); put('reel-spoke','yellow_paint',0,lambda: box(180,24,10,2).translate((225,0,133)),[F@R('z',60*k)@T(0,0,s) for k in range(6) for s in(0,)]+[F@R('x',180)@R('z',60*k) for k in range(6)])
    t=np.linspace(0,2*PI*18,18*26); lay_=np.clip(np.floor(t/(2*PI*6)),0,2); zz=np.abs(((t/(2*PI)*32)%384)-192)-96; m.add('fire-hose',sweep(np.stack([(152+lay_*36+0)*np.cos(t),(152+lay_*36)*np.sin(t),np.interp(t%(2*PI*12),[0,2*PI*6,2*PI*12],[-92,92,-92])],1),15.5),'rubber',F,'red-striped rubber hose')
    for s in(-1,1): put('reel-frame','fire_red',0,lambda: union(box(60,50,14,2),*[move(box(900,50,12,2).translate((-450,0,0)),R('z',a)) for a in(-24,24)]) - cyl(34.2,40,seg=16,z=-20),F@T(0,0,s*170))
    put('reel-base','fire_red',0,lambda: box(20,860,420,3),F@T(-832,0,0)); put('reel-crank','ground',0,lambda: union(box(200,28,12,2).translate((90,0,0)),cyl(13,120,seg=10).translate((180,0,0))),F@T(0,0,212))
    [B(16,(F@V(-822,a*380,b*170,1))[:3],(0,0,1),0,'anchor-bolt') for a in(-1,1) for b in(-1,1)]
hosereel(V(-5000,700,ZD+842),(1,-1,0))
for g,c in SIDE:
    a=g((c,6160-RF,-7380))
    m.add('reel-feed-pipe',pipe([a,g((c,5150,-7380)),g((520,5150,-7380)),g((520,5150,ZD))],30,24,90),'fire_red')
# ---------------------------------------------------------------- 9 floodlights
def flood(p,target,sup,sn,r=170):
    """lamp at p looking at target; bracket arm to the steel at sup (sn = normal of that steel)"""
    p,t,sup,sn=V(*p),V(*target),V(*sup),V(*sn); d=t-p; d/=np.linalg.norm(d); F=at(p,d,(0,0,1)); f=r/170
    put('lamp-housing','painted_grey',r,lambda: rev([(0,-150*f),(62*f,-150*f),(70*f,-140*f),(76*f,-90*f),(150*f,20*f),(172*f,28*f),(180*f,40*f),(180*f,58*f),(158*f,58*f),(158*f,42*f),(140*f,30*f),(66*f,-80*f),(0,-86*f)],36),F,'throws light on the engine')
    put('lamp-cooling-fin','painted_grey',r,lambda: ring(98*f,60*f,-3,3,24),[F@T(0,0,z*f) for z in(-138,-122,-106)]); put('lamp-bulb','lamp',r,lambda: union(ball(44*f,16).scale((1,1,1.3)).translate((0,0,-20*f)),cyl(22*f,50*f,seg=12,z=-88*f)),F,'the light'); put('lamp-lens','glass',r,lambda: cyl(157*f,7,seg=36,z=45*f),F)
    put('lamp-guard','galvanised',r,lambda: union([torus(172*f,4.5,36,6).translate((0,0,63*f)),torus(90*f,3.5,28,6).translate((0,0,98*f))]+[sweep([(172*f*math.cos(a),172*f*math.sin(a),62*f),(140*f*math.cos(a),140*f*math.sin(a),86*f),(90*f*math.cos(a),90*f*math.sin(a),98*f),(-90*f*math.cos(a),-90*f*math.sin(a),98*f),(-140*f*math.cos(a),-140*f*math.sin(a),86*f),(-172*f*math.cos(a),-172*f*math.sin(a),62*f)],3.5) for a in np.arange(4)*PI/4]),F,'keeps the lens from harm')
    put('lamp-yoke','steel',r,lambda: union(box(40,8,230*f,2).translate((0,196*f,-95*f)),box(40,8,230*f,2).translate((0,-196*f,-95*f)),box(40,400*f,9,2).translate((0,0,-210*f))),F); put('yoke-knob','bolt',r,lambda: union(cyl(14,24*f+16,seg=10),extr(poly(6,22),14,z=24*f+2)),[F@at((0,e*176*f,0),(0,e,0)) for e in(-1,1)])
    b=p-d*214*f; mid=V(b[0],b[1],sup[2]) if abs(sn[2])<.5 else V(sup[0],sup[1],b[2]); m.add('lamp-arm',pipe([b,b-d*90,mid-d*90 if False else sup-(-sn)*110,sup],21,16,80),'galvanised',None,'holds the lamp'); put('lamp-arm-plate','galvanised',0,lambda: box(150,150,12,2),at(sup-sn*-6+0*sn,sn)); [B(14,sup+sn*12+at((0,0,0),sn)[:3,0]*a*54+at((0,0,0),sn)[:3,1]*b_*54,sn,0) for a in(-1,1) for b_ in(-1,1)]
    e=p-d*150*f; w=[e+(sup+sn*30+at((0,0,0),sn)[:3,0]*50-e)*t+V(0,0,-190*math.sin(PI*t)) for t in np.linspace(0,1,14)]; m.add('lamp-cable',sweep(np.array(w),9),'cable',None,'feeds the lamp'); put('cable-gland','bolt',9,lambda: extr(poly(6,17),22)+cyl(13,34,seg=12),at(e-d*2+0*d,-d))
def ryz(z): return 3600+(Z0-z)/(Z0-ZD)*4700
def AIM(k): q=np.random.default_rng(abs(int(k))).uniform(-700,700,3); return (300+q[0],-300+q[1],-2000+q[2])     # lamps aim a little apart
aim=(300,-300,-2200)
for g,c in SIDE:
    for z in(-700,-3300,-5600): flood(g((1330,ryz(z)-350,z+120)),AIM(z+c),g((1040,ryz(z)+40,z)),g((1,0,0)),200)
    for x in(-2750,3100): flood(g((x,3450,1560)),AIM(x+c),g((x,3620,2000-0)) ,(0,0,-1),170)
    flood(g((c+430,6100,600)),aim,g((c+0+199.5+.5,6420,900)),g((1,0,0)),170)
# ---------------------------------------------------------------- 10 walkways, stair, caged ladders
ZW=-2500
def grate(L,W): 
    bars=[box(5,W,30).translate((x,0,-15)) for x in np.arange(-L/2+2.5,L/2,33)]; return union(bars+[box(L,6,8).translate((0,y,-5)) for y in np.arange(-W/2+30,W/2,95)]+[box(L,5,32).translate((0,s*(W/2-2.5),-16)) for s in(-1,1)])
G1=grate(990,770)
def fourfold(p,d): return at(p,(0,0,1),d)
for g,c in SIDE:
    x0,x1=c+400,c+1160; xm=(x0+x1)/2; dy=g((0,1,0)); dx=g((1,0,0))
    for x in(x0-35,x1+35): beam('walkway-stringer',g((x,5400,ZW-105)),g((x,12000,ZW-105)),h=200,b=70,tw=7,tf=10)
    for k in range(6): put('walkway-grating','galvanised',0,lambda: G1,fourfold(g((xm,5900+1000*k,ZW+30)),dy),'floor you can see through')
    for y in np.arange(5440,12000,1000): put('walkway-cross-bar','structural',0,lambda: box(60,752,60,2),at(g((xm,y-30 if y>5500 else y,ZW-50)),(0,0,1),dy))
    rail([g((x1+30,5400,ZW-5)),g((x1+30,12000,ZW-5))],z=ZW); rail([g((x0-30,6750,ZW-5)),g((x0-30,9250,ZW-5))],z=ZW)
    if c==-1250: rail([g((x0-30,5430,ZW-5)),g((x1+30,5430,ZW-5))],z=ZW)
    for y in(6500,9500):
        beam('walkway-bracket',g((c+206,y,ZW-300)),g((x1+70,y,ZW-300)),h=190,b=140,tw=8,tf=12); beam('bracket-knee',g((c+204,y,ZW-1150)),g((x1-60,y,ZW-398)),h=110,b=100,tw=7,tf=10); put('bracket-end-plate','structural',0,lambda: box(10,260,360,3),at(g((c+205,y,ZW-300)),(0,0,1),dx)); [B(20,g((c+210,y+a,ZW-300+b)),dx,0) for a in(-105,105) for b in(-130,0,130)]
        put('bracket-foot','structural','k',lambda: box(8,180,280,2),at(g((c+204,y,ZW-1140)),(0,0,1),dx))
# landing and stair on the left, behind the columns
yy=2050
beam('landing-beam',(-5420,330,ZW-105),(-5420,2480,ZW-105),h=200,b=70,tw=7,tf=10); beam('landing-beam',(-6330,1640,ZW-105),(-6330,2480,ZW-105),h=200,b=70,tw=7,tf=10)
for x in(-5700,-6050) : pass
for y in(1560,2060): put('landing-grating','galvanised',0,lambda: grate(870,490),fourfold((-5875,y-130,ZW+30),(1,0,0)))
put('landing-grating','galvanised',0,lambda: None,T(-5875,2310,ZW+30)@R('z',0)) if False else None
for x,y in((-5420,2440),(-5420,1080),(-6290,2440)): put('landing-post','structural',0,lambda: extr(slab(120,120,14),ZW-205-(ZD+12)),T(x,y,ZD+12)); put('landing-post-plate','structural',0,lambda: box(240,240,12,2,True),T(x,y,ZD)); [B(16,(x+a*90,y+b*90,ZD+12),(0,0,1),0,'anchor-bolt') for a in(-1,1) for b in(-1,1)]
rail([(-5390,1080,ZW-5),(-5390,2480,ZW-5),(-6290,2480,ZW-5)],z=ZW,base=False)
def flight(xa,za,xb,zb,n=13):
    p,q=V(xa,0,za),V(xb,0,zb)
    for e in(-1,1): beam('stair-stringer',(xa,yy+e*400,za-90),(xb,yy+e*400,zb-90),h=220,b=65,tw=7,tf=10); rail([(xa,yy+e*412,za-60),(xb,yy+e*412,zb-60)],kick=False,base=False,sp=1300)
    for k in range(1,n): f=k/n; put('stair-tread','galvanised',0,lambda: grate(250,730)+box(6,730,40,1).translate((128,0,-20))+box(250,6,60).translate((0,366,-30))+box(250,6,60).translate((0,-366,-30)),T(xa+(xb-xa)*f,yy,za+(zb-za)*f+20)@(R('z',180) if xb<xa else np.eye(4)))
flight(-6330,ZW,-9900,-5050); flight(-9900,-5050,-6330,ZD+110)
for e in(-1,1): beam('landing-beam',(-9880,yy+e*400,-5155),(-10900,yy+e*400,-5155),h=200,b=70,tw=7,tf=10); [put('landing-post','structural','s',lambda: extr(slab(120,120,14),-5255-ZD),T(x,yy+e*400,ZD)) for x in(-9960,-10820)]
put('walkway-grating','galvanised',0,lambda: G1,T(-10400,yy,-5020)); rail([(-9900,yy+415,-5055),(-10880,yy+415,-5055),(-10880,yy-415,-5055)],z=0,base=False)
def ladder(p,n,z0,z1):
    """caged ladder: p = foot (x,y), n = way the climber's back faces"""
    n=V(*n); s=np.cross((0,0,1),n); M=np.eye(4); M[:3,0]=s; M[:3,1]=np.cross((0,0,1),s); M[:3,2]=(0,0,1); M[:3,3]=(p[0],p[1],0); H=z1-z0
    put('ladder-rail','yellow_paint',H,lambda: box(14,65,H,2,True),[M@T(e*225,0,z0) for e in(-1,1)],'way up'); put('ladder-rung','galvanised',0,lambda: move(cyl(11,440,seg=10,z=-220),R('y',90)),[M@T(0,0,z) for z in np.arange(z0+250,z1-60,300)])
    hoop=arc(360,-205+0,25,0,24); a=np.radians(np.linspace(-35,215,26)); sg=-1 if (M@V(0,1,0,0))[:3]@n<0 else 1; P=np.stack([360*np.cos(a),sg*(330+360*np.sin(a)),0*a],1); P=np.vstack([[226,0,0],P,[-226,0,0]]); hs=np.arange(z0+2300,z1-100,900)
    put('cage-hoop','yellow_paint',sg,lambda: sweep(P,[(-4,-25),(4,-25),(4,25),(-4,25)],up=(1,0,0)) if False else sweep(P,9),[M@T(0,0,z) for z in hs],'keeps the climber in'); Hc=float(hs[-1]-hs[0]); put('cage-bar','yellow_paint',Hc,lambda: box(40,6,Hc+80,1),[M@T(351*math.cos(q),sg*(330+351*math.sin(q)),(hs[0]+hs[-1])/2)@R('z',math.degrees(sg*q)+90) for q in np.radians([0,45,90,135,180])])
    for z in np.arange(z0+500,z1,1800): put('ladder-bracket','yellow_paint',0,lambda: box(50,196,10,2),[M@T(e*225,-sg*(32+98),z) for e in(-1,1)])
ladder((2250,6080),(0,-1,0),ZD,1990); ladder((-6080,-1450),(1,0,0),ZD,1990)
# ---------------------------------------------------------------- 11 cable trays, conduits, boxes
rng=np.random.default_rng(67)
for S,(g,c) in enumerate(SIDE):
    zt=(1700,1430)[S]; X=-2450; dy=g((0,1,0)); dx=g((1,0,0)); ya,yb=-1200,12000; n=6; Lp=(yb-ya)/n
    for k in range(n): put('tray-side','galvanised',0,lambda: extr([(0,0),(22,0),(22,2.5),(2.5,2.5),(2.5,97.5),(22,97.5),(22,100),(0,100)],Lp-3),[at(g((X-200,ya+k*Lp,zt)),dy,dx if S==0 else dx)@(np.eye(4)),at(g((X+200,ya+k*Lp,zt)),dy,-dx)],'carries cables')
    put('tray-rung','galvanised',0,lambda: box(396,30,14,1.5),[at(g((X,y,zt)),(0,0,1),dx) for y in np.arange(ya+100,yb,300)])
    for y in np.arange(ya+250,yb,1400):
        put('tray-trapeze','galvanised',0,lambda: box(620,41,41,2),at(g((X,y,zt-(121 if S==0 else 121))),(0,0,1),dx)); put('tray-rod','galvanised',S,lambda: cyl(6,2195-100-zt+190,seg=8),[T(*g((X+e*285,y,zt-190))) for e in(-1,1)]); put('tray-rod-nut','bolt',0,lambda: nut(12),[at(g((X+e*285,y,zt-141.5)),(0,0,-1)) for e in(-1,1)]+[T(*g((X+e*285,y,zt-100.4))) for e in(-1,1)])
    for k in range(9):
        r=float(rng.uniform(9,21)); xo=-160+k*40; ys=np.linspace(ya-0,yb,46); m.add('tray-cable',sweep(np.array([g((X+xo+7*math.sin(y/500+k),y,zt+8+r+3*math.sin(y/300+2*k))) for y in ys]),r),('cable','cable','cable_tan')[k%3],None,'power and signals')
    # four conduits under a floor beam, on strut channel
    for k in range(4):
        r=(17,24,17,30)[k]; m.add('conduit',cyl(r,12000-300,seg=14),'galvanised',at(g((-300 if False else 250-550,3600-105+k*70,1952-r+17)) if False else g((-300,3600-105+k*70,1950)),g((-1,0,0))),'carries wires')
        for x in np.arange(-900,-11800,-1300): put('conduit-strap','galvanised',r,lambda: ring(r+4,r+.1,-13,13,16)+box(1.5,2*r+34,26).translate((0,0,0))-cyl(r+.1,40,seg=16,z=-20),at(g((x,3600-105+k*70,1950)),g((1,0,0)),(0,0,1)))
    for x in np.arange(-900,-11800,-1300): put('strut-channel','galvanised',0,lambda: box(41,360,20,2),at(g((x,3600,1990)),(0,0,1),g((1,0,0))))
def jbox(p,n,w=260,h=320,d=130,mat='painted_grey'):
    F=at(p,n,(0,0,1)); k=(w,h,d); put('junction-box',mat,k,lambda: box(h,w,d,6).translate((0,0,d/2)),F,'joins cables'); put('box-lid',mat,k,lambda: box(h-14,w-14,7,2.5).translate((0,0,d+3.5)),F); put('lid-screw','bolt',0,lambda: bolt(8,6,'pan',8),[F@T(a*(h/2-20),b*(w/2-20),d+7) for a in(-1,1) for b in(-1,1)]); put('box-hinge','bolt',0,lambda: cyl(7,46,seg=8,z=-23),[F@T(a*h*.28,-w/2-3,d)@R('y',90) for a in(-1,1)])
    put('box-gland','bolt',1,lambda: extr(poly(6,21),18)+cyl(16,34,seg=12),[F@at((-h/2,b*w*.25,d*.5),(-1,0,0)) for b in(-1,0,1)]); return F
for g,c in SIDE:
    n=g((0,-1,0)); nx=g((1,0,0))
    for z in(-5800,-3350,-200,1100):
        F=jbox(g((c+200,6480,z)) if False else g((2250-190 if False else c+200,6590,z)),nx)
        for b in(-65,0,65): a=(F@V(-160-30,b,65,1))[:3]; m.add('box-conduit',cyl(12,1000 if z>-5000 else 1200,seg=10),'galvanised',at(a,(0,0,-1))); [put('conduit-strap','galvanised',12,lambda: ring(16,12.1,-12,12,12)+box(66,12,24,1).translate((-49.5,0,0))-cyl(12.1,30,seg=12,z=-15),at(a+V(0,0,-q),(0,0,1),nx)) for q in(250,800)]
# ---------------------------------------------------------------- 12 hanging cables
def hang(a,b,sag,r,mat,n=26,clip=True):
    a,b=V(*a),V(*b); t=np.linspace(0,1,n); P=a+(b-a)*t[:,None]; P[:,2]-=sag*4*t*(1-t); m.add('hanging-cable',sweep(P,r),mat,None,'slack cable run')
    if clip:
        for p in(a,b): put('cable-hook','galvanised',0,lambda: union(cyl(7,70,seg=8,z=-70+70-0),torus(24,6,16,6).rotate((90,0,0)).translate((0,0,-22)),box(60,40,8,1.5).translate((0,0,72))),T(*(p+V(0,0,22)))) if abs(p[2]-1904)<1 else None
zh=1904
for g,c in SIDE:
    for k in range(16):
        x=float((-4300,-3900,-3150,-2850,-2000,-1750,-900,-600,-250,60,1500,1800,2600,2900,3400,3800)[k]); y0,y1=(3600,6500) if k%3 else (6500,9500); hang(g((x+rng.uniform(-40,40),y0-60,zh)),g((x+rng.uniform(-90,90),y1-60,zh)),rng.uniform(250,1150),float(rng.choice([9,11,14,18,23])),('cable','cable','rope','cable_tan')[k%4])
    for k,x in enumerate((-3350,-3050,-1950,-1700)): hang(g((x,1450+20,zh)),g((x+60,3600+60,zh)),260+130*k,(12,16,10,20)[k],'cable')
    # drops from the ceiling to the lamps, the columns and the walkway
    hang(g((1500,3560,zh)),g((1040,ryz(-700)-100,-560)),500,12,'cable'); hang(g((1300,3560,zh)),g((1040,ryz(-3300)-100,-3180)),700,12,'cable'); hang(g((c+520,6440,zh)),g((c+330,6590,1265)),260,11,'cable'); hang(g((-700,3560,zh)),g((c+330,6520,-30)),900,14,'cable'); hang(g((-500,3560,zh)),g((c+330,6590,-30)),1300,11,'cable_tan')
def coil(p,n,r=230,mat='cable',k=9):
    F=at(p,n,(0,0,1)); q=np.random.default_rng(k); put('cable-coil',mat,k,lambda: union([move(torus(r+q.uniform(-26,26),9,34,8).scale((1.12,1,1)),T(-r*1.05+q.uniform(-14,14),q.uniform(-16,16),38+j*13)) for j in range(k)]),F,'spare cable on a hook'); put('coil-hook','steel',0,lambda: sweep(bend([(0,0,0),(0,0,190),(70,0,190)],30),9)+box(90,60,10,2).translate((0,0,5)),F); put('coil-tie','tape',k,lambda: box(100,16,k*13+36,4).translate((-r*2.17,0,38+k*6))-box(74,40,k*13+14).translate((-r*2.17,0,38+k*6)) if False else box(120,14,8,2).translate((-r*2.2,0,26)),F)
for g,c in SIDE:
    coil(g((1040,ryz(200)+10,200)),g((1,0,0)),k=8); coil(g((1040,ryz(-2100)+10,-2100)),g((1,0,0)),200,'rope',7); coil(g((c+200,6400,-1500)),g((1,0,0)),240,k=10); coil(g((c+200,9500,-300)),g((1,0,0)),240,k=9)
# ---------------------------------------------------------------- 13 yellow monorail with chain hoist
XM=-4800; F,L=beam('monorail',(XM,-3700,1820),(XM,END-60,1820),h=280,b=180,tw=14,tf=22,mat='yellow_paint',job='lifts parts into place')
for y in (-1450,1450,3600,6500,9500):
    put('monorail-hanger','structural',0,lambda: box(200,200,20,2).translate((0,0,170)) ,T(XM,y,1820)); [B(20,(XM+a*70,y+b*70,1980),(0,0,-1),0) for a in(-1,1) for b in(-1,1)] if False else None; put('beam-clip','structural',0,lambda: box(60,90,26,3),[T(XM+a*108,y,1967) for a in(-1,1)])
def hoist(y,zh_):
    M=T(XM,y,1680); put('trolley-side','yellow_paint',0,lambda: box(14,360,300,4),[M@T(e*118,0,40) for e in(-1,1)],'rolls along the monorail'); put('trolley-wheel','steel',0,lambda: move(rev([(0,0),(46,0),(46,6),(38,10),(38,42),(0,42)],24),R('y',90)),[M@T(e*(110 if e<0 else 68) if False else (-110 if e<0 else 68),a,60) for e in(-1,1) for a in(-110,110)]); put('trolley-axle','ground',0,lambda: move(cyl(18,290,seg=12,z=-145),R('y',90)),[M@T(0,a,-60) for a in(-110,110)])
    put('hoist-body','yellow_paint',0,lambda: union(move(rev([(0,-260),(110,-260),(140,-230),(140,-60),(160,-50),(160,50),(140,60),(140,230),(110,260),(0,260)],36),R('x',90)),box(160,80,190,6).translate((0,0,150))),M@T(0,0,-280),'motor and chain wheel'); put('hoist-rib','yellow_paint',0,lambda: move(ring(150,139,-4,4,32),R('x',90)),[M@T(0,v,-280) for v in(-210,-180,-150,-120,-90,90,120,150,180,210)])
    top=1680-280-150; link=sweep(np.array([(0,11*math.cos(a),(17 if math.sin(a)>=0 else -17)+11*math.sin(a)) for a in np.linspace(0,2*PI,14)[:-1]]),4.5,closed=True); n=int((top-zh_)/42)
    for v in(-30,30): put('chain-link','galvanised',0,lambda: link,[T(XM,y+v,top-k*42)@R('z',90*(k%2)) for k in range(n+1)],'hoist chain')
    z=top-n*42-10; put('hook-block','yellow_paint',0,lambda: union([box(90,190,24,6).translate((0,0,-20)),extr(slab(150,190,60),70,z=-35).rotate((0,90,0)).translate((0,0,-100))]),T(XM,y,z),'carries the load'); put('hook-sheave','steel',0,lambda: move(ring(66,18,-50,50,28),R('y',90)),T(XM,y,z-100))
    a=np.radians(np.linspace(95,-160,20)); put('load-hook','steel',0,lambda: sweep(np.vstack([[0,0,-160],[0,0,-240],np.stack([0*a,78*np.cos(a)+0,-330+78*np.sin(a)],1)]),23,np.concatenate([[1,1],np.linspace(1.15,.45,20)])),T(XM,y,z)); put('hook-latch','bolt',0,lambda: box(8,16,96,2).rotate((24,0,0)).translate((0,-44,-290)),T(XM,y,z))
hoist(380,-150)
# hand chain loop beside it
m.add('hand-chain',sweep(np.array([(XM+60,560,1400),(XM+62,560,300),(XM+62,575,-900),(XM+62,610,-960),(XM+62,645,-900),(XM+60,640,300),(XM+60,640,1400)]),7),'galvanised')
# ---------------------------------------------------------------- 14 signs and deck things
FC=(1,-1,0); RT=(1,1,0)
def sign(p,n,right,lines,w,h,mat='yellow_paint',ink='stencil'):
    F=at(p,n,right); m.add('sign-plate',extr(slab(w,h,14),4),mat,F,'warns people'); k=len(lines); th=h*.62/k
    for j,s in enumerate(lines): t=text(s,th,1.2); b=t.bounding_box(); f=min(1,(w*.88)/(b[3]-b[0])); m.add('sign-lettering',t.scale((f,1,1)).translate((0,(k-1)*h*.40/k*1.0-j*h*.80/k,4)),ink,F)
    put('sign-bolt','bolt',0,lambda: bolt(8,5,'pan',8),[F@T(a*(w/2-16),b_*(h/2-16),4) for a in(-1,1) for b_ in(-1,1)])
for u,L,w,h in((-3900,['CLOSED AREA','NO ENTRY'],900,520),(4350,['DANGER','HIGH NOISE'],760,440)): sign(UV(u,4480+26,ZD+800),FC,RT,L,w,h)
sign((XM+7.2,-1500+4000,1820),(1,0,0),(0,1,0),['5 TON'],700,190,'yellow_paint') if False else m.add('monorail-lettering',text('5 TON CAPACITY',120,1.5),'stencil',[at((XM+7,y,1820),(1,0,0),(0,1,0)) for y in(-1700,2500)])
sign((-6150+0-149+0,1450,-5000),(1,0,0),(0,1,0),['FIRE'],260,130,'painted_white','red') if False else None
sign((1040.5,ryz(-1500)+10,-1500),(1,0,0),(0,1,0),['NO','ENTRY'],420,300); sign((-ryz(-900)-10,-1040.5,-900),(0,-1,0),(1,0,0),['HARD','HAT','AREA'],380,420); sign((-6300,1450-260,-2050) if False else (-6299.5,1330,-2050),(1,0,0),(0,1,0),['LEVEL 2'],300,120,'painted_white'); sign((-1250-60,6309.5,-2050) if False else (-1049.5,6400,-2050),(1,0,0),(0,1,0),['LEVEL 2'],200,120,'painted_white')
for u in(-6300,-5300,5200,6200): P=UV(u,5200,ZD); m.add('bollard',rev([(0,0),(57,0),(57,860),(48,890),(28,905),(0,908)],24),'yellow_paint',T(*P)); m.add('bollard-band',ring(58.2,57,640,760,24),'stencil',T(*P)); m.add('bollard-collar',ring(100,57,0,14,24),'deck',T(*P))
def cabinet(u,v,w,h,d,mat,label):
    P=UV(u,v,ZD); F=at(P,FC,RT); FB=F@np.array([[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1.]]); m.add('cabinet',box(w,h,d,8).translate((0,h/2+90,0)),mat,F,'equipment on the deck'); m.add('cabinet-door',box(w/2-22,h-60,10,3),mat,[F@T(e*w/4,h/2+90,d/2+5) for e in(-1,1)]); m.add('cabinet-handle',box(16,130,26,4),'steel',[F@T(e*34,h/2+90,d/2+23) for e in(-1,1)]); m.add('cabinet-leg',box(60,90,60,3),'steel',[F@T(a*(w/2-40),45,b*(d/2-40)) for a in(-1,1) for b in(-1,1)]); m.add('cabinet-louvre',box(w/2-120,8,14,2),mat,[F@T(e*w/4,h*.72+j*26+90,d/2+14) for e in(-1,1) for j in range(6)]); m.add('cabinet-hinge',cyl(8,70,seg=8,z=-35),'bolt',[F@T(e*(w/2-8),h*q+90,d/2+8)@R('x',90) for e in(-1,1) for q in(.2,.8)]); m.add('cabinet-lettering',text(label,70,1.4),'stencil',F@T(0,h*.45+90,d/2+10.1))
cabinet(-5450,5250,900,1150,450,'fire_red','HOSE'); cabinet(5650,5150,700,950,400,'painted_grey','LIGHTS'); cabinet(6500,5250,620,1250,400,'painted_white','AIR')

# ---------------------------------------------------------------- 15 far edge of the floor, corner struts, pit walls
beam('edge-beam',(4150,12150,ZM),(-12300,12150,ZM)); beam('edge-beam',(-12150,-4150,ZM),(-12150,11990,ZM))
for x in XL: put('edge-end-plate','structural',0,lambda: box(290,10,296,2),T(x,11995,ZM)); [B(20,(x+a,11990,ZM+z),(0,-1,0),0) for a in(-100,100) for z in(-95,0,95)]
for y in YL: put('edge-end-plate','structural',1,lambda: box(10,290,296,2),T(-11995,y,ZM)); [B(20,(-11990,y+a,ZM+z),(1,0,0),0) for a in(-100,100) for z in(-95,0,95)]
for a,b,n in(((-1060,9500,-1150),(-6480,9500,1960),(0,-1,0)),((-9500,1640,-1150),(-9500,6480,1960),(1,0,0))):
    a,b,n=V(*a),V(*b),V(*n); d=(b-a)/np.linalg.norm(b-a); beam('corner-strut',a+d*30,b-d*20,h=240,b=220,tw=11,tf=16,up=np.cross(d,n),stiff=900,s0=60); gusset(a+d*160+n*111,n,d,460); gusset(b-d*200+n*111,n,-d,460); put('strut-end-plate','structural',0,lambda: box(420,300,22,3),at(V(b[0],b[1],1989),(0,0,1),(1,0,0) if n[1] else (0,1,0)))
for x,y,z,c in((480,13400,1500,(-4440,-3700)),(8300,480,1500,(-8830,2760)),(12200,480,1500,(4100,4440)),(480,6200,1500,(-1760,7780))): m.add('pit-wall',box(x,y,z).translate((*c,ZD-1171)),'deck',None,'holds the deck edge')
m.add('pit-wall',box(20200,480,1500),'deck',at(UV(0,4550,ZD-1171),(0,0,1),(1,1,0)),'holds the deck edge')
for S,(g,c) in enumerate(SIDE): m.add('tray-end-box',box(520,286,700,6),'painted_grey',at(g((-2450,12146,1649)),(0,0,1),g((1,0,0))),'cables go on from here')
m.add('conduit-end-box',box(286,420,330,6),'painted_grey',[T(-12146,3600,1834),T(-3600,12146,1834)] if False else T(-12146,3600,1834)); m.add('conduit-end-box',box(420,286,330,6),'painted_grey',T(-3600,12146,1834))
m.add('monorail-stop',box(200,16,300,3),'yellow_paint',[T(XM,-3708.5,1820),T(XM,11948.5,1820)],'stops the trolley')
for u in(-6000,-2600,900,3300,6800): F=at(UV(u,5750,ZD+7),(0,0,1),RT); put('drain-frame','galvanised',0,lambda: box(640,340,14,2)-box(580,280,30),F); put('drain-grating','galvanised',0,lambda: union([box(6,279,12).translate((x,0,0)) for x in np.arange(-280,281,28)]+[box(579,8,8).translate((0,y,0)) for y in(-120,0,120)]),F)
m.add('painted-line',box(19000,110,1.2,0,True),'yellow_paint',at(UV(0,4900,ZD),(0,0,1),RT))
# ---------------------------------------------------------------- 16 brackets for the upper pins of the actuators
for s_ in(-1,1):
    beam('actuator-beam',(-640,s_*442,ZM),(-640,s_*1284,ZM),h=300,b=240,tw=16,tf=22,stiff=280,s0=20); put('connection-plate','structural',0,lambda: None,T(-640,s_*1308,ZM)@R('z',90)); put('end-plate','structural','a',lambda: box(260,14,296,3),T(-640,s_*1291,ZM)); [B(20,(-640+a,s_*1284,ZM+z),(0,-s_,0),0) for a in(-95,95) for z in(-95,0,95)]
    r=V(-1,s_,0)/S2; M=np.eye(4); M[:3,0]=r; M[:3,1]=(0,0,1); M[:3,2]=np.cross(r,(0,0,1)); M[:3,3]=(-640,s_*640,1760)      # the pin lies along M's z
    put('actuator-lug','structural',0,lambda: extr([(-150,210),(150,210),(105,40)]+[(100*math.cos(a),100*math.sin(a)) for a in np.linspace(0,-PI,18)]+[(-105,40)],20,[(0,0,46)]),[M@T(0,0,e*52-10) for e in(-1,1)],'holds the upper pin'); put('actuator-foot-plate','structural',0,lambda: box(380,30,240,4),M@T(0,225,0))
# ---------------------------------------------------------------- 17 splice plates on the columns, clipped cables on the leaning legs
for x,y in(W1,W2,E1,E2,(2250,6500),(-6500,-1450)):
    n=V(1,0,0); C=V(x,y,-5200)+n*207; put('column-splice-plate','structural',0,lambda: box(700,350,14,3),at(C,n,(0,0,1)),'joins two lengths of column') if (x,y) not in(E1,E2) else None
    if (x,y) not in(E1,E2): [B(22,C+n*7+V(0,a,b),n,0) for a in(-125,125) for b in(-290,-200,-110,110,200,290)]
for g,c in SIDE:
    d=g((0,4700,-9600)); d=d/np.linalg.norm(d); nx=g((1,0,0)); N=np.cross(d,nx); A=g((850,3600,2000))
    for f,rr,mt in((1,16,'cable'),(-1,13,'cable'),(.8,22,'galvanised')):
        st=A+N*f*295+nx*(190+rr+7)+d*500 if abs(f)==1 else A+N*200+nx*(9+rr+6)+d*700; m.add('leg-cable' if mt=='cable' else 'leg-conduit',cyl(rr,8500,seg=12),mt,at(st,d))
        put('leg-cable-clip','galvanised',rr,lambda: ring(rr+4,rr+.1,-14,14,14)+box(9,26,28,1).translate((-rr-3,0,0))-cyl(rr+.1,60,seg=12,z=-30),[at(st+d*q,d,nx) for q in np.arange(200,8500,640)])
# ---------------------------------------------------------------- 18 water cannon and valve station
def cannon(p):
    p=V(*p); t=-p*V(1,1,0); t/=np.linalg.norm(t); F=np.eye(4); F[:3,0]=t; F[:3,1]=np.cross((0,0,1),t); F[:3,3]=p
    m.add('cannon-foot',flange(170,40,22,8,140,18),'fire_red',F); [B(16,(F@V(140*math.cos(a),140*math.sin(a),22,1))[:3],(0,0,1),0,'anchor-bolt') for a in np.arange(8)*PI/4]
    m.add('cannon-riser',ring(62,52,22,700,28)+ring(95,52,690,720,28)+ring(82,52,330,372,28),'fire_red',F); m.add('cannon-swivel',rev([(52,722),(100,722),(104,740),(104,800),(84,812),(84,850),(0,850)],32),'bronze',F)
    m.add('cannon-elbow',pipe([(0,0,850),(0,0,980),(170,0,1090),(330,0,1190)],56,46,90),'fire_red',F); G=F@at((330,0,1190),(160,0,100)); m.add('cannon-barrel',rev([(44,0),(78,0),(78,30),(60,34),(46,420),(62,424),(74,470),(74,560),(58,560),(38,430)],28),'fire_red',G,'throws water at the pit'); m.add('cannon-tip',ring(82,74,470,556,28),'bronze',G); m.add('cannon-wheel',handwheel(120),'yellow_paint',F@at((0,162,770),(0,1,0))); m.add('cannon-wheel-shaft',cyl(10,64,seg=10,z=104),'ground',F@at((0,0,770),(0,1,0)))
cannon((900,5000,ZD)); cannon((-5000,1950,ZD))
d=V(1,0,0); n=V(0,-1,0); p0=V(2700,5100,ZD); L=1580; F=at(p0-d*L/2+V(0,0,560),d,(0,0,1)); m.add('header-pipe',ring(76,68,0,L,28),'fire_red',F,'feeds the branches'); m.add('header-cap',rev([(0,0),(76,0),(70,34),(40,52),(0,56)],28),'fire_red',[F@T(0,0,L),F@R('x',180)])
for j in range(4):
    M=at(p0-d*L/2+d*(295+330*j)+V(0,0,560),(0,0,1),n); put('branch-pipe','galvanised',0,lambda: ring(30,24,75,206,16)+ring(30,24,371,560,16),M); put('branch-valve','bronze',0,lambda: rev([(24,206),(50,206),(50,232),(38,238),(56,262),(56,314),(38,338),(50,344),(50,371),(24,371)],20)+(move(rev([(0,30),(34,30),(34,86),(24,92),(24,120),(0,120)],16),at((0,0,288),(1,0,0)))-cyl(24.1,900,seg=16)),M); put('branch-wheel','yellow_paint',0,lambda: handwheel(62)+cyl(8,48,seg=8,z=-46),M@at((166,0,288),(1,0,0)))
    put('branch-flange','galvanised',0,lambda: flange(66,24,16,6,50,12),M@T(0,0,560)); put('pressure-gauge','plate',0,lambda: cyl(44,34,seg=24)+ring(48,40,26,40,24),M@at((30,0,460),(1,0,0))); put('gauge-face','painted_white',0,lambda: cyl(39.5,1.2,seg=24)+box(4,56,2.5).translate((4,10,1)),M@at((64,0,460),(1,0,0))); put('branch-hose','rubber',j,lambda: sweep(bend([(0,0,576),(0,0,760),(-190,0,760),(-240,0,30),(-900,40*j,24)],150),25),M)
for e in(.12,.88): S=T(*(p0-d*L/2+d*L*e)); put('header-stand','steel',0,lambda: box(70,70,470,3,True).translate((0,0,12))+box(180,180,12,2,True)+box(150,70,12,2,True).translate((0,0,470)),S); [B(12,(S@V(a*72,b*72,12,1))[:3],(0,0,1),0,'anchor-bolt') for a in(-1,1) for b in(-1,1)]
# ---------------------------------------------------------------- 19 loudspeakers and camera boxes
for p,d,w in(((-780,6500,1500),(.6,-.7,-.3),(-1045,6500,1500)),((-6020,1450,1150),(.8,-.5,-.3),(-6295,1450,1150)),((-6000,-1450,700),(.7,-.6,-.2),(-6295,-1450,700))):
    p,d,w=V(*p),V(*d)/np.linalg.norm(d),V(*w); m.add('horn-speaker',rev([(0,-140),(60,-140),(60,-40),(26,-30),(40,60),(80,150),(150,220),(156,220),(156,228),(144,228),(74,156),(20,20),(0,20)],28),'painted_grey',at(p,d,(0,0,1)),'speaks to the crew'); m.add('speaker-bracket',pipe([p-d*138,w],14,0,40),'galvanised'); m.add('speaker-plate',box(110,110,10,2),'galvanised',at(w,(1,0,0)))
for u,v in((2700,6000),(-2350,6300)):
    P=UV(u,v,ZD); C=P+V(0,0,1000); d=V(0,0,-3600)-C; d/=np.linalg.norm(d); F=at(C,d,(0,0,1)); m.add('camera-box',box(190,170,380,5)-cyl(48,60,seg=24,z=150),'painted_white',F,'films the engine'); m.add('camera-lens',cyl(47.8,30,seg=24,z=150),'glass',F); m.add('camera-hood',box(8,210,470,2).translate((99,0,30)),'galvanised',F); m.add('camera-head',cyl(46,64,60,20),'steel',T(*(C+V(0,0,-172))))
    for k in range(3): a=2*PI*k/3+.4; q=P+V(430*math.cos(a),430*math.sin(a),14); m.add('tripod-leg',sweep([C+V(20*math.cos(a),20*math.sin(a),-150),q],16),'galvanised'); m.add('tripod-foot',cyl(40,16,seg=14),'rubber',T(q[0],q[1],ZD))
    m.add('camera-cable',sweep(bend([C-d*188,C-d*330+V(0,0,-120),P-d*V(500,500,0)+V(0,0,14),P+V(700,-900,13),P+V(1500,-1950,13)],160),11),'cable')
flush(); m.save()
