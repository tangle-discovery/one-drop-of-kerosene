"""High-pressure ducts, main valves, pump inlet elbows. Joints and centre lines are the layout's; every other size in here is assumed for the look."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('ducts',cut='x:0')
from collections import defaultdict
S=(-1,1); KEY={-1:'1',1:'2'}; RX=R('x',180); G=1.5; W=2.4            # G gasket thickness, taken off our side of each joint; W tape on the ducts
def un(v): v=np.array(v,float); return v/np.linalg.norm(v)
def ls(M): return [M] if isinstance(M,np.ndarray) and M.ndim==2 else list(M)
def circ(r,n=48): return [(r*math.cos(2*PI*k/n),r*math.sin(2*PI*k/n)) for k in range(n)]
def wb(r,b=4): return bead(arc(r,0,360,n=73)[:-1],b,closed=True,pitch=b*1.7)
def vert(pts,t): return move(extr(pts,t,z=-t/2),R('x',90))                # (r,z) outline standing in the x-z plane, t thick
def pt(M,x,y,z): return (M@np.array((x,y,z,1.)))[:3]
def joint(M,n,rb,d,up,dn,name,wire=True,head='hex',nuts=True):
    """bolt row. M: frames at the joint plane, +z to the head side; up / dn thickness of the two flanges"""
    w=d*.14; A=[F@q for F in ls(M) for q in around(n,rb)]; m.add(name+'-bolt',bolt(d,up+dn+2*w+(d*.5 if nuts else -2*w),head,8),'bolt',[a@T(0,0,up+w) for a in A],'clamps the joint'); m.add(name+'-washer',washer(d),'stainless',[a@T(0,0,up) for a in A]+([a@T(0,0,-dn-w) for a in A] if nuts else []))
    if nuts: m.add(name+'-nut',nut(d),'bolt',[a@T(0,0,-dn-w)@RX for a in A])
    if wire: p=[((rb+d*.45)*math.cos(q),(rb+d*.45)*math.sin(q),up+w+d*.38) for q in (0,2*PI/n)]; m.add(name+'-lockwire',lockwire(*p,r=.6),'stainless',[F@R('z',720/n*k) for F in ls(M) for k in range(n//2)],'keeps bolt heads from turning')
def endflange(ro,r,ri,t,n,rb,dh,neck=34): return union(flange(ro,ri,t,n,rb,dh,2),rev([(ri,t*.5),(r+12,t*.5),(r+12,t),(r+8,t+8),(r+1.5,t+neck),(r+.2,t+neck+2),(ri,t+neck+2)],48))
class Leg:
    """straight run of duct from p along d, length L"""
    def __init__(s,p,d,L,up): s.p=np.array(p,float); s.d=un(d); s.L=L; s.up=un(up)
    def F(s,x): return at(s.p+s.d*x,s.d,s.up)
    def on(s,x,q,r): q=np.array(q,float); q=un(q-s.d*(q@s.d)); return at(s.p+s.d*x+q*r,q,s.d)                     # seat on the skin, +z away from the duct, +x along it
B=defaultdict(list)                                                           # (kind, tag) -> frames: collect first, build each shape once
def tubes(leg,r,ri,spans,tag):
    for a,b in spans:
        m.add(tag+'-duct-straight',ring(r,ri,0,b-a,48),'aluminium',leg.F(a),'carries the flow'); B['bead',tag]+=[leg.F(a),leg.F(b)]
        if b-a>60: m.add(tag+'-tape-wrap',wrapped([(0,0,0),(0,0,b-a-24)],r),'white_wrap',leg.F(a+12),'keeps heat off the duct'); m.add('tape-end-band',ring(r+4.2,r+.1,0,9,48),'stainless',[leg.F(a+9),leg.F(b-18)])
        else: m.add('seam-weld',bead([(r,0,3),(r,0,max(8,b-a-3))],2.2,pitch=4.5),'braze',leg.F(a)@R('z',200))
def elbow(c,u,v,Rb,r,ri,tag,ext=12):
    u,v=un(u),un(v); t=math.acos(np.clip(u@v,-1,1)); d=Rb*math.tan(t/2)+ext; P=bend([c-u*d,c,c+v*d],Rb,7.5); nrm=un(np.cross(u,v)); s=sweep(P,circ(r+3),up=nrm); _,tt,X,Y=frames(P,nrm)
    fl=[sweep(P+Y*k*(r+3),[(-3.5,-3),(3.5,-3),(2.5,2.4),(-2.5,2.4)],up=nrm) for k in(-1,1)]; Q=P.copy(); Q[0]-=u; Q[-1]+=v; j=len(P)//2; js=(j//2,j,j+j//2)
    bs=[move(cyl(19,16,16,24,z=-5),at(P[q]+nrm*k*(r+3),nrm*k)) for k in(-1,1) for q in js]; m.add(tag+'-duct-elbow',union(s,*fl,*bs)-sweep(Q,circ(ri),up=nrm),'cast',job='turns the flow')
    B['plug',12]+=[at(P[q]+nrm*k*(r+14),nrm*k) for k in(-1,1) for q in js]; B['elplate',tag].append((P[(j+j//2+j)//2+1]+nrm*(r+3),nrm,tt[j])); return d
def bellows_core(Fs,r,ri,tag):
    b=112; h=56; m.add(tag+'-bellows',bellows(ri+1.2,17,b/9,9,1.6).translate((0,0,-h)),'stainless',Fs,'takes up movement'); m.add(tag+'-flow-sleeve',rev([(ri-.2,-88),(ri-3.4,-84),(ri-3.4,h-2),(ri-1.6,h-2),(ri-1.6,-80),(ri,-74)],48),'stainless',Fs,'keeps the stream off the folds'); m.add('sleeve-weld',ring(ri-.1,ri-2.2,-90,-87.5,48),'braze',Fs)
    m.add('bellows-end-ring',ring(ri+6,ri+.1,0,3,48),'stainless',[F@T(0,0,z) for F in Fs for z in(-h-3,h)])
def bellows_tie(Fs,r,ri,tag):
    """bellows with a cage of six tie rods and a bright split shell"""
    h=56; bellows_core(Fs,r,ri,tag); m.add(tag+'-bellows-cuff',rev([(ri+6,h),(r+7,h),(r+7,h+6),(r+3,h+9),(r+3,88),(r,90),(ri,90),(ri,h+3),(ri+6,h+3)],48),'machined',[F@q for F in Fs for q in(np.eye(4),RX)])
    PL=[F@q@T(0,0,h+9) for F in Fs for q in(np.eye(4),RX)]; m.add(tag+'-cage-plate',flange(r+54,r+3.2,13,6,r+40,15,2,scallop=22),'machined',PL,'anchors the tie rods'); A=[a@q for a in PL for q in around(6,r+40)]
    m.add('cage-tie-rod',cyl(6.2,2*(h+54),seg=12,z=-(h+54)),'steel',[F@q for F in Fs for q in around(6,r+40)],'limits stretch'); m.add('spherical-washer-cup',rev([(8,0),(13,0),(13,4),(11,4),(8,2)],16),'machined',[a@T(0,0,13) for a in A]); m.add('spherical-washer-ball',rev([(7,2.3),(8.2,2.3),(11,4.2),(12,7),(7,7)],16),'ground',[a@T(0,0,13) for a in A])
    m.add('cage-nut',extr(poly(6,11),9)^cyl(11,9,9.6,20),'bolt',[a@T(0,0,20) for a in A]+[a@RX@T(0,0,1.8) for a in A]); m.add('cage-jam-nut',extr(poly(6,11),5)^cyl(11,5,9.6,20),'bolt',[a@T(0,0,29.2) for a in A]); m.add('cage-washer',washer(13),'stainless',[a@RX for a in A])
    e=h+5; split_shell(Fs,[(r+8,-e+3),(r+14,-e+4),(r+21,-34),(r+24,0),(r+21,34),(r+14,e-4),(r+8,e-3)],r,tag+'-bellows-shell',30,(-20,20))
def split_shell(Fs,out,r,name,turn,zs):
    sh=rev(out+[(x-1.8,z*.985) for x,z in out[::-1]],64); sh=sh-union(*[move(cyl(6.5,60,seg=14),M) for M in around(18,r-10,0,start=10,radial=True)]); R1=max(x for x,_ in out); x0=R1+5.5; half=union(sh.trim_by_plane((0,1,0),.6),*[box(14,3,60,1).translate((x*x0,2.2,0)) for x in(-1,1)])-union(*[move(cyl(2.8,20,seg=10,z=-10),at((x*(x0+1),0,z),(0,1,0))) for x in(-1,1) for z in zs])
    m.add(name,half,'ground',[F@R('z',a) for F in Fs for a in(turn,turn+180)],'bright guard over the joint'); E=[F@R('z',turn)@at((x*(x0+1),0,z),(0,1,0)) for F in Fs for x in(-1,1) for z in zs]; m.add('shell-screw',bolt(5,11,'pan',8),'bolt',[e@T(0,0,3.7) for e in E]); m.add('shell-nut',nut(5),'bolt',[e@T(0,0,-3.7)@RX for e in E])
def shell(Fs,r,tag): split_shell(Fs,[(r+.6,-65),(r+4,-64),(r+15,-44),(r+18,0),(r+15,44),(r+4,64),(r+.6,65)],r,tag+'-joint-shell',0,(-22,0,22)); m.add('shell-edge-cushion',ring(r+2.3,r+.05,-4,4,48),'rubber',[F@T(0,0,z) for F in Fs for z in(-60,60)])
def bellows_gim(Fs,r,ri,tag):
    """bellows whose ends hinge on a ring with four pins"""
    h=56; bellows_core(Fs,r,ri,tag); q=((r+12.5,r+18),(r+33,r+38.5)); ol=[(-24,h+14),(24,h+14),(24,40),(15,-8),(9,-15),(-9,-15),(-15,-8),(-24,40)]
    fork=lambda x:[move(extr(ol,q1-q0).translate((0,0,q0)),np.array([[0,0,x,0],[x,0,0,0],[0,1,0,0],[0,0,0,1.]])) for q0,q1 in q]
    yoke=union(rev([(ri+6,h),(r+7,h),(r+39,h+2),(r+39,h+14),(r+8,h+14),(r+3,h+20),(r+3,88),(r,90),(ri,90),(ri,h+3),(ri+6,h+3)],48)^union(cyl(r+16,200,seg=48,z=-10),box(2*r+120,62,300)),*fork(1),*fork(-1))-move(cyl(8.2,2*r+200,seg=16,z=-r-100),R('y',90))
    m.add(tag+'-gimbal-yoke',yoke,'machined',[F@q for F in Fs for q in(np.eye(4),RX@R('z',90))],'carries the pull past the bellows'); m.add(tag+'-gimbal-ring',ring(r+31.7,r+19.3,-16,16,48)-union(*[move(cyl(10.6,2*r+200,seg=16,z=-r-100),R(a,90)) for a in 'xy']),'steel',Fs,'hinge in two planes')
    A=[F@k for F in Fs for k in around(4,r+18.5,radial=True)]; m.add('gimbal-bushing',ring(10.5,8.1,.8,13.2,16),'bronze',A); m.add('gimbal-pin',cyl(8,29,seg=16,z=-7.5)+cyl(12.5,5,seg=20,z=20.2)-box(30,3,4).translate((0,0,25.5)),'ground',A); m.add('pin-keeper',union(box(34,12,2.5,.5),box(12,2.6,3).translate((0,0,-.5))),'stainless',[a@T(0,0,26.5) for a in A]); m.add('keeper-screw',bolt(4,7,'pan',8),'bolt',[a@T(x,0,27.8) for a in A for x in(-14.5,14.5)])
def bandclamp(Fs,r,tag,w=26,mat='stainless',zs=(0,)):
    """two-piece band round the duct on a rubber cushion"""
    o=[(r+2.6,-w/2),(r+7.5,-w/2),(r+7.5,-w/2+4),(r+6,-w/2+5.5),(r+6,w/2-5.5),(r+7.5,w/2-4),(r+7.5,w/2),(r+2.6,w/2)]
    h=(rev(o,48)+(box(2*r+60,9.6,w-1,1)-cyl(r+2.6,w*2,seg=48,z=-w))).trim_by_plane((0,1,0),1.2)-union(*[move(cyl(4.3,30,seg=10,z=-15),at((x*(r+18),0,z),(0,1,0))) for x in(-1,1) for z in zs]); m.add(tag,h,mat,[F@R('z',a) for F in Fs for a in(0,180)],'holds brackets on the duct'); m.add('band-cushion',ring(r+2.5,r+.05,-w/2-2,w/2+2,48),'rubber',Fs)
    E=[F@at((x*(r+18),0,z),(0,1,0)) for F in Fs for x in(-1,1) for z in zs]; m.add('band-bolt',bolt(8,17,'hex',8),'bolt',[e@T(0,0,5.9) for e in E]); m.add('band-washer',washer(8),'stainless',[e@T(0,0,4.8) for e in E]+[e@T(0,0,-5.9) for e in E]); m.add('band-nut',nut(8),'bolt',[e@T(0,0,-5.9)@RX for e in E])
def lay(s,r):
    """bend a flat pattern lying on z=0 down onto a duct of radius r whose axis runs along x"""
    M=s.to_mesh(); v=np.array(M.vert_properties)[:,:3].astype(float); a=v[:,1]/r; q=r+v[:,2]; return solid(np.stack([v[:,0],q*np.sin(a),q*np.cos(a)-r],1),np.array(M.tri_verts))
def sensor(Ms,r):
    """boss on the skin, transducer and plug. Ms: seats on the skin, +z out"""
    cy=move(cyl(r-3,120,seg=48,z=-60),at((0,0,-r),(1,0,0))); m.add('sensor-boss',(cyl(17,20,14,24,z=-6)-cy)-cyl(6,30,seg=12,z=6),'machined',Ms); m.add('boss-weld',(torus(17,3,24,8)-cy),'braze',[M@T(0,0,-.8) for M in Ms])
    m.add('sensor-seal',ring(12,6.2,14,15.2,18),'copper',Ms); m.add('pressure-sensor',union(extr(poly(6,12.4),9,z=15.2),cyl(5.9,9,seg=12,z=7),cyl(10,17,seg=20,z=24),cyl(7.5,3,seg=16,z=41)),'stainless',Ms,'reads the pressure'); m.group(plug(8,20),[M@T(0,0,42) for M in Ms])
def tag_plate(Ms,r,seed,w=60,h=25): m.add('plate-pad',box(w+6,h+6,12,1).translate((0,0,-1.2))-move(cyl(r+.02,200,seg=48,z=-100),at((0,0,-r),(1,0,0))),'rubber',Ms); m.group(dataplate(w,h,seed=seed),[M@T(0,0,4.8) for M in Ms])
def arrow(Ms,r): m.add('flow-arrow',lay(union(*[box(12,18,1.3).translate((x,0,0)) for x in(-48,-34,-20,-6,8)],extr([(15,-20),(55,0),(15,20)],1.3,z=-.65)),r),'red',Ms,'shows which way the stream runs')
def strap(Ms,L,hgt):
    """braid from skin to skin over a joint; Ms on the skin at mid gap, +x along"""
    x=np.linspace(-1,1,25); P=np.stack([x*L/2,x*0,2.6+hgt*np.exp(-(x/.62)**6)],1); s=union(*[sweep(P+(0,y,0),[(1.6*math.cos(a),2.6*math.sin(a)) for a in np.arange(6)*PI/3],up=(0,0,1),twist=0) for y in(-7.5,-2.5,2.5,7.5)],sweep(P,[(-.8,-9),(.8,-9),(.8,9),(-.8,9)],up=(0,0,1))); m.add('bonding-strap',s,'braid',Ms,'electrical bond over the joint')
    E=[M@T(x*(L/2+4),0,0) for M in Ms for x in(-1,1)]; m.add('strap-lug',box(26,20,5,1).translate((0,0,3))-cyl(3.2,20,seg=10,z=-5),'copper',E); m.add('strap-screw',bolt(6,6,'pan',8),'bolt',[e@T(0,0,6.3) for e in E]); m.add('strap-washer',washer(6),'stainless',[e@T(0,0,5.5) for e in E])
def fieldjoint(Fs,r,ri,tag,n,d):
    """flanged joint inside a run: 2 x 54 long"""
    ro=r+d*3.4; rb=r+d*2.05+1; m.add(tag+'-run-flange',endflange(ro,r,ri,22,n,rb,d+1,30).translate((0,0,.9)),'machined',[F@q for F in Fs for q in(np.eye(4),RX)]); m.add('run-seal',ring(rb-d*.8,ri,-.9,.9,48),'teflon',Fs); joint(Fs,n,rb,d,22.9,22.9,'run')
def link(a,b,ra,nm,dn):
    """tie between two pins: clevis, rod ends, jam nuts, hex barrel. pins along dn"""
    a,b=np.array(a,float),np.array(b,float); L=np.linalg.norm(b-a); F=[at(a,b-a,dn),at(b,a-b,dn)]; ry=lambda s: move(s,R('y',90))
    if L<170: m.add('short-link',union(*[ry(cyl(19,15,seg=24,z=-7.5)).translate((0,0,z)) for z in(0,L)],box(9,24,L,1).translate((0,0,L/2)))-union(*[ry(cyl(12,40,seg=20,z=-20)).translate((0,0,z)) for z in(0,L)]),'steel',F[0],'ties the two ducts together')
    else:
        m.add('link-rod-end',union(ry(cyl(19,15,seg=24,z=-7.5)),cyl(9,46,12,16,z=8),cyl(8,72,seg=12,z=20))-ry(cyl(12,40,seg=20,z=-20)),'steel',F); m.add('link-jam-nut',extr(poly(6,16),9)^cyl(16,9,14,20),'bolt',[f@T(0,0,57) for f in F])
        m.add(nm+'-barrel',union(cyl(ra,L-132,seg=24,z=66),*[extr(poly(6,ra*1.3),26,z=z) for z in(66,L-92)],*[rev([(0,z-8),(ra+.1,z-8),(ra+3,z-5),(ra+3,z+5),(ra+.1,z+8),(0,z+8)],24) for z in np.linspace(130,L-130,2)]),'steel',F[0],'sets the spacing')
    m.add('link-ball',(ball(12.6,20)^box(17,60,60))-ry(cyl(8,40,seg=14,z=-20)),'ground',F); f=[q@R('y',90) for q in F]; m.add('link-pin',cyl(7.9,52,seg=14,z=-31)+cyl(13,6,seg=18,z=20),'ground',f); m.add('link-pin-washer',washer(15),'stainless',[q@T(0,0,-21.8) for q in f]); m.add('link-pin-nut',nut(15).trim_by_plane((0,0,-1),-12),'bolt',[q@T(0,0,-21.9)@RX for q in f])
def clevis(p,q,r,dn):
    """fork standing on a duct band. p on duct axis, q unit direction, pin at r+46"""
    M=at(p,q,dn); m.add('link-clevis',union(box(66,50,10,1.5).translate((0,0,r+11.5)),*[(box(9,40,46,3).translate((x*15,0,r+37))) for x in(-1,1)])-union(move(cyl(8.1,80,seg=14,z=-40),at((0,0,r+46),(1,0,0))),*[cyl(4.3,60,seg=10,z=r).translate((x*27,y*18,0)) for x in(-1,1) for y in(-1,1)]),'machined',M,'takes the link pin'); m.add('clevis-bolt',bolt(8,10,'cap',8),'bolt',[M@T(x*27,y*18,r+16.5) for x in(-1,1) for y in(-1,1)]); return np.array(p,float)+un(q)*(r+46)
def lines_on(leg,q,s0,s1,r,rs=(5,6.4),off=44,pitch=24,marks=()):
    """two small tubes running along the duct with a bracket on each band"""
    q=un(q); w=np.cross(leg.d,q)
    for k,t in enumerate(rs):
        o=w*(k-.5)*pitch; e0=leg.p+o+leg.d*(s0+k*18); e1=leg.p+o+leg.d*(s1-k*18); f=r+12+2.9*t; m.add('sense-tube',pipe([e0+q*(r+13),e0+q*(r+off),e1+q*(r+off),e1+q*(r+13)],t,t*.72,r=t*2.6),'stainless',job='small line along the duct')
        for e in(e0,e1): B['tubefit',t]+=[at(e+q*f,-q)]; B['tubeboss',0]+=[at(e+q*r,q,leg.d)]
    for s in marks:
        M=at(leg.p+q*(r+off)+leg.d*s,leg.d,w); m.group(comb(rs,pitch,16,22,5),M); m.add('line-bracket',union(box(70,3,24,.8).translate((0,12.6,0)),*[box(16,off-19,3,.5).translate((x*20,13+(off-19)/2,0)) for x in(-1,1)],*[box(16,3,20,.5).translate((x*20,off-7.6,0)) for x in(-1,1)]),'aluminium',M,'carries the small lines')
# ================================================================ the four ducts
LJ,FJ={},{}; rl,bl=R_LOX_DUCT; rf,bf=R_FUEL_DUCT; X0=254.0; lw,fw=rl+W,rf+W; TXT={}
def stencil(s,h,M,r):
    if (s,h,r) not in TXT: TXT[s,h,r]=[lay(text(s,h,1.3).translate((0,0,-.5)),r),[]]
    TXT[s,h,r][1].append(M)
for i,s in enumerate(S):
    j=JOINTS['lox-pump-outlet'][i]; P=[np.array(p,float) for p in LOX_DUCT[KEY[s]]]; p0=np.array(j['p'],float); c=P[1]; d=elbow(c,(0,s,0),(-1,0,0),LOX_BEND,rl,bl,'lox'); fl=R('z',0 if s<0 else 180)
    A=Leg(p0,(0,s,0),abs(c[1]-p0[1])-d,(0,0,1)); E=Leg((X0,s*VALVE_Y,Z_LOX),(1,0,0),c[0]-X0-d,(0,0,1)); LJ[s]=(A,E); B['tie','lox']+=[A.F(166)]; B['gim','lox']+=[E.F(134)@R('z',45)]
    B['fl','lox-pump']+=[A.F(G)]; B['fl','lox-valve']+=[E.F(0)]; tubes(A,rl,bl,[(62,76),(256,A.L)],'lox'); B['ring','lox']+=[A.F(344)@R('z',90)]
    if s<0: tubes(E,rl,bl,[(224,560),(668,E.L)],'lox'); B['fj','lox']+=[E.F(614)]
    else: tubes(E,rl,bl,[(224,E.L)],'lox')
    B['shell','lox']+=[E.F(E.L-66)]; ss=[300,410,722,928,1050] if s<0 else []; B['band','lox']+=[E.F(x)@R('z',45*s) for x in ss]; q=(0,s,.75)
    if s<0: lines_on(E,q,250,545,lw,marks=(300,410)); lines_on(E,q,690,1078,lw,marks=(722,928,1050))
    B['sensor','lox']+=[E.on(350 if s<0 else 275,(0,-s*.5,1),lw)]+([E.on(810,(0,.3,1),lw)] if s<0 else []); B['plate','lox']+=[E.on(355 if s<0 else 270,(0,s,-.75 if s<0 else .9),lw)@fl]
    B['strap',rl]+=[E.on(140,(0,-s,0),rl)]
    if s<0: B['strapj',rl]+=[E.on(614,(0,-s,.9),rl)]; B['arrow','lox']+=[E.on(975,(0,0,1),lw)@R('z',180),E.on(450,(0,0,1),lw)@R('z',180)]; stencil('LOX 1',46,E.on(828,(0,-1,-.12),lw),lw); stencil('NO STEP',30,E.on(990,(0,-.5,-.6),lw),lw)
    else: stencil('LOX 2',26,E.on(270,(0,1,-.1),lw)@fl,lw)
    # ------------------------------------------------ fuel ducts
    j=JOINTS['fuel-pump-outlet'][i]; Q=[np.array(p,float) for p in FUEL_DUCT[KEY[s]]]; f0=np.array(j['p'],float); Q[0]=f0; Q[-1][2]=Z_FUEL-162.5; ds=[elbow(Q[k],Q[k]-Q[k-1],Q[k+1]-Q[k],FUEL_BEND,rf,bf,'fuel') for k in(1,2,3)]
    A=Leg(f0,(0,s,0),np.linalg.norm(Q[1]-Q[0])-ds[0],(0,0,1)); C=Leg(Q[1]+(0,0,-ds[0]),(0,0,-1),Q[1][2]-Q[2][2]-ds[0]-ds[1],(0,s,0)); v=un(Q[2]-Q[3]); D=Leg(Q[3]+v*ds[2],v,np.linalg.norm(Q[2]-Q[3])-ds[1]-ds[2],(0,0,1)); E=Leg(Q[4],(0,0,-1),Q[4][2]-Q[3][2]-ds[2],(0,s,0)); FJ[s]=(A,C,D,E)
    B['tie','fuel']+=[A.F(166)]; B['gim','fuel']+=[D.F(150)@R('z',45)]; B['fl','fuel-pump']+=[A.F(G)]; B['fl','fuel-valve']+=[E.F(0)]; tubes(A,rf,bf,[(60,76),(256,A.L)],'fuel'); tubes(C,rf,bf,[(0,C.L)],'fuel'); tubes(E,rf,bf,[(57,E.L)],'fuel'); B['ring','fuel']+=[A.F(368)@R('z',90)]
    if s<0: tubes(D,rf,bf,[(0,60),(240,600),(708,D.L)],'fuel'); B['fj','fuel']+=[D.F(654)]
    else: tubes(D,rf,bf,[(0,60),(240,D.L)],'fuel')
    B['shell','fuel']+=[E.F(E.L-70)]+([D.F(D.L-66)] if s<0 else []); ss=[300,440,745,930,1025] if s<0 else [290,375]; B['band','fuel']+=[D.F(x)@R('z',45*s) for x in ss]+[C.F(30),C.F(C.L-30)]; q=(0,s,.8)
    if s<0: lines_on(D,q,262,585,fw,marks=(300,440)); lines_on(D,q,730,1050,fw,marks=(745,930,1025))
    else: lines_on(D,q,258,470,fw,marks=(290,375))
    B['sensor','fuel']+=[D.on(350,(0,-s*.3,1),fw),C.on(82,(-.6*s,s,0),fw)]; B['plate','fuel']+=[D.on(372 if s<0 else 335,(0,s,-.75),fw)@fl]; B['arrow','fuel']+=[D.on(520 if s<0 else 440,(0,0,1),fw)@R('z',180)]+([D.on(840,(0,0,1),fw)@R('z',180)] if s<0 else [])
    B['strap',rf]+=[D.on(150,(0,-s,0),rf)]; stencil('FUEL '+KEY[s],40 if s<0 else 26,D.on(835 if s<0 else 530,(0,s,-.12),fw)@fl,fw); stencil('FUEL '+KEY[s],34,C.on(150,(0,s,0),fw),fw)
    if s<0: B['strapj',rf]+=[D.on(654,(0,-s,.9),rf)]; stencil('NO STEP',26,D.on(960,(0,-.2,1),fw),fw)
for (t,h,r),(sh,Ms) in TXT.items(): m.add('stencil-mark',sh,'stencil',Ms,'label')
# --- shared shapes, once each
DN=dict(lox_pump=25,fuel_pump=23,lox_dome=25,fuel_man=22,inlet=22)
JP=JOINTS['lox-pump-outlet'][0]; m.add('lox-pump-flange',endflange(JP['r'],rl,bl,25-G,JP['n'],JP['rb'],13),'machined',B['fl','lox-pump']); m.add('pump-joint-seal',ring(JP['rb']-9,bl,-G,0,48),'teflon',B['fl','lox-pump'])
m.add('lox-valve-flange',endflange(147,rl,bl,22,20,132,11).translate((0,0,1)),'machined',B['fl','lox-valve']); m.add('valve-inlet-seal',ring(122,bl,-1,1,48),'teflon',B['fl','lox-valve'])
JQ=JOINTS['fuel-pump-outlet'][0]; m.add('fuel-pump-flange',endflange(JQ['r'],rf,bf,23-G,JQ['n'],JQ['rb'],12),'machined',B['fl','fuel-pump']); m.add('pump-joint-seal',ring(JQ['rb']-8,bf,-G,0,48),'teflon',B['fl','fuel-pump'])
m.add('fuel-valve-flange',endflange(121,rf,bf,20,16,106.7,12).translate((0,0,1)),'machined',B['fl','fuel-valve']); m.add('valve-inlet-seal',ring(97,bf,-1,1,48),'teflon',B['fl','fuel-valve'])
joint([F@T(0,0,-G) for F in B['fl','lox-pump']],JP['n'],JP['rb'],12,25,DN['lox_pump'],'pump-joint'); joint([F@T(0,0,-G) for F in B['fl','fuel-pump']],JQ['n'],JQ['rb'],11,23,DN['fuel_pump'],'pump-joint')
joint(B['fl','lox-valve'],20,132,10,23,23,'valve-inlet'); joint(B['fl','fuel-valve'],16,106.7,11,21,21,'valve-inlet')
def plugs(Ms,d): m.add('boss-plug',union(extr(poly(6,d),d*.7,z=1.4)^cyl(d,3*d,seg=20),cyl(d*1.25,2,seg=20,z=1.2),cyl(d*.7,9,seg=12,z=-8)),'stainless',Ms); m.add('boss-plug-seal',ring(d*1.2,d*.72,0,1.2,20),'copper',Ms)
for tag,r,ri,n,d,rw in(('lox',rl,bl,20,10,lw),('fuel',rf,bf,16,9,fw)):
    bellows_tie(B['tie',tag],r,ri,tag); bellows_gim(B['gim',tag],r,ri,tag); fieldjoint(B['fj',tag],r,ri,tag,n,d); shell(B['shell',tag],rw,tag); bandclamp(B['band',tag],rw,'duct-band-half'); bandclamp(B['ring',tag],rw,'polished-clamp-ring',90,'ground',(-30,0,30)); sensor(B['sensor',tag],rw); arrow(B['arrow',tag],rw); strap(B['strap',r],160,46); strap(B['strapj',r],130,44)
    for k,M in enumerate(B['plate',tag]): tag_plate([M],rw,11+k+len(tag))
    for k,(p,q,t) in enumerate(B['elplate',tag]): M=at(p+q*4,q,t); m.add('plate-pad',box(66,30,16,1).translate((0,0,-8)),'cast',M); m.group(dataplate(60,25,seed=90+k),M)
    m.add('girth-weld',wb(r+.6,4.2),'braze',B['bead',tag],'joins two pieces of duct')
plugs(B['plug',12],12)
for t in(5,6.4): m.group(bnut(t),B['tubefit',t])
m.add('tube-boss',cyl(12,17,9.5,20,z=-5),'machined',B['tubeboss',0])
# ================================================================ links between the ducts
for s in S:
    LA,LE=LJ[s]; FA,FC,FD,FE=FJ[s]; a=LA.p+LA.d*280; b=FA.p+FA.d*280; q=un(b-a); bandclamp([at(a,LA.d,np.cross(LA.d,q))],lw,'link-band-half',40,zs=(-11,11)); bandclamp([at(b,FA.d,np.cross(FA.d,q))],fw,'link-band-half',40,zs=(-11,11)); link(clevis(a,q,lw,(0,1,0)),clevis(b,-q,fw,(0,1,0)),12,'link',(0,1,0))
    x=720 if s<0 else 579; a=np.array((x,s*VALVE_Y,Z_LOX)); b=FD.p+FD.d*((x-FD.p[0])/FD.d[0]); q=un(b-a); bandclamp([at(a,(1,0,0),(0,1,0))],lw,'link-band-half',40,zs=(-11,11)); bandclamp([at(b,FD.d,(0,1,0))],fw,'link-band-half',40,zs=(-11,11)); link(clevis(a,(0,s*.71,-.71),lw,(1,0,0)),clevis(b,(0,s,0) if 0 else un(np.array((0,s,0.))-FD.d*(FD.d[1]*s)),fw,(1,0,0)),17,'long-link',(1,0,0))
# ================================================================ valves. local: +z outward along the stem, +x to the inlet
def helix(r,z0,z1,n,w): t=np.linspace(0,1,int(n*18)+1); f=np.clip((t-.12)/.76,0,1); return sweep(np.stack([r*np.cos(2*PI*n*t),r*np.sin(2*PI*n*t),z0+w+(z1-z0-2*w)*f],1),[(w*math.cos(a),w*math.sin(a)) for a in np.arange(8)*PI/4])
def valve(tag,Vs,k,zo,xi,r,ri,J,inn,dn,seed):
    lox=tag=='lox'; K=lambda L:[(x*k,z*k) for x,z in L]; zf=-zo+G; ca=lambda a,q=121:(q*k*math.cos(a),q*k*math.sin(a),0); TR=[PI/12+q*PI/4 for q in range(8)]; HB=[q*PI/12 for q in range(24) if q%3!=1]
    O=K([(140,-230),(160,-190),(172,-130),(176,-60),(176,20),(164,66),(140,88),(134,98),(134,118)]); ribp=K([(112,-234),(140,-232),(172,-190),(186,-130),(190,-60),(190,20),(178,72),(150,94),(120,94)]); ridge=K([(112,-234),(141,-233),(163,-191),(175.5,-130),(179.5,-60),(179.5,20),(167,68),(142,91),(120,91)])
    ribs=[move(vert(ribp,9*k+1),R('z',a)) for a in range(15,360,30)]+[move(vert(ridge,5),R('z',a)) for a in(90,270,180)]; bos=[(45,-95),(50,30),(132,-115),(228,-115),(315,-95),(310,30)]; bs=[move(cyl(20*k+2,40*k,16*k+2,24,z=158*k),R('z',a)@T(0,0,z*k)@R('y',90)) for a,z in bos]
    sc=J['db']*1.35+1; scoop=[move(cyl(sc,34,seg=18)+ball(sc,18).translate((0,0,34)),T(J['rb']*math.cos(a),J['rb']*math.sin(a),zf+23.5)) for a in np.arange(J['n'])*2*PI/J['n']]
    solidb=union(rev([(0,zf),(118*k,zf),(118*k,-240*k)]+O+[(0,118*k)],72),move(cyl(r+16,xi-4,seg=48),R('y',90)),move(rev([(0,60),(r+34,60),(r+18,xi-(60 if lox else 30)),(0,xi-30)],48),R('y',90)),*ribs,*bs,*[ring(186*k,150*k,(z-5)*k,(z+5)*k,72) for z in(-60,20)])
    cav=union(rev([(0,-400*k),(100*k,-400*k)]+K([(100,-182),(112,-182),(112,-160),(150,-125),(157,-60),(157,20),(146,60),(105,84),(105,130),(0,130)]),72),move(cyl(ri,xi+20,seg=48),R('y',90)),*[cyl(k*4.2+.3,40*k,seg=10,z=96*k).translate(ca(a)) for a in np.arange(24)*PI/12])
    f_out=flange(J['r'],99*k,24,J['n'],J['rb'],J['db']+1,2).translate((0,0,zf)); f_in=move(flange(inn[0],ri,inn[3],inn[1],inn[2],inn[4]+1,2),at((xi-1,0,0),(-1,0,0),(0,0,1))); bin_=[move(cyl(inn[4]*1.35,46,seg=16),at((xi-1-inn[3]-45.5,inn[2]*math.cos(a),inn[2]*math.sin(a)),(1,0,0))) for a in np.arange(inn[1])*2*PI/inn[1]]
    core=solidb-cav-union(*scoop,ring(J['r']+40,118*k,zf-1,zf+23.9,48),*bin_); m.add(tag+'-valve-body',union(core,f_out,f_in),'cast',Vs,'main valve casting')
    m.add('valve-outlet-seal',ring(J['rb']-J['db']*.7,99*k,-zo,zf,48),'teflon',Vs); joint([V@T(0,0,-zo) for V in Vs],J['n'],J['rb'],J['db'],24+G,dn,'valve-outlet')
    m.add(tag+'-valve-seat',rev(K([(90,-182),(111.5,-182),(111.5,-160.5),(103,-160.5),(90,-172)]),72),'bronze',Vs,'poppet closes on it'); m.add('seat-insert',torus(97.5*k,2.6*k,48,8).translate((0,0,-167.5*k)),'teflon',Vs)
    m.add(tag+'-valve-poppet',rev(K([(0,-190),(30,-188),(62,-181),(88,-173),(102,-159.5),(102,-150),(96,-146),(60,-140),(34,-124),(27,-100),(26,-62),(0,-62)]),72),'ground',Vs,'moving head of the valve'); m.add('poppet-nut',(extr(poly(6,30*k),16*k,z=-62*k)^cyl(30*k,17*k,26*k,24,z=-62*k)),'machined',Vs)
    m.add(tag+'-valve-stem',rev(K([(0,-120),(16,-120),(16,150),(13,152),(13,196),(11,200),(0,200)]),24),'steel',Vs,'joins poppet and piston'); m.add('poppet-spring',helix(55*k,-137*k,80*k,6.5,6.2*k),'steel',Vs,'pushes the poppet shut'); m.add('spring-seat',ring(66*k,46*k,80*k,84*k,40),'stainless',Vs)
    m.add(tag+'-valve-bonnet',rev(K([(24,20),(40,20),(43,60),(48,84),(104.5,88),(104.5,118),(134,118),(134,132),(74,132),(74,126),(34,126),(34,132),(22,132),(22,86),(24,86)]),72)-union(*[cyl(k*4.2+.3,40*k,seg=10,z=110*k).translate(ca(a)) for a in np.arange(24)*PI/12]),'machined',Vs,'closes the body and guides the stem'); m.add('stem-guide',ring(23.9*k,16.2*k,20*k,85*k,24),'bronze',Vs)
    m.add('stem-seal',ring(21.9*k,16.1*k,0,7*k,24),'teflon',[V@T(0,0,z*k) for V in Vs for z in(90,101,112)]); m.add('stem-seal-ring',ring(21.9*k,16.3*k,0,3*k,24),'bronze',[V@T(0,0,z*k) for V in Vs for z in(97.5,108.5,119.5)]); m.add('bonnet-seal',torus(108*k,1.8*k,48,6).translate((0,0,117.5*k)),'teflon',Vs)
    fin=[]
    for z in range(143,207,12): fin+=[(98,z),(107,z+1.5),(107,z+5),(98,z+6.5)]
    m.add(tag+'-actuator-cylinder',rev(K([(84,132),(107,132),(107,137)]+fin+[(98,209.5),(107,211),(107,215),(84,215)]),72),'cast',Vs,'houses the piston'); m.add('cylinder-liner',ring(83.9*k,81*k,133*k,214*k,72),'ground',Vs)
    m.add(tag+'-actuator-piston',rev(K([(13.2,152),(30,152),(34,160),(70,160),(70,150),(80.6,150),(80.6,158),(77,158),(77,164),(80.6,164),(80.6,172),(77,172),(77,178),(80.6,178),(80.6,186),(66,186),(62,172),(34,172),(30,184),(13.2,184)]),72),'bronze',Vs,'moves the stem'); m.add('piston-ring',ring(80.95*k,77.1*k,.2*k,5.8*k,72),'teflon',[V@T(0,0,z*k) for V in Vs for z in(158,172)]); m.add('piston-nut',extr(poly(6,24*k),13*k,z=184*k)^cyl(24*k,13*k,21*k,20,z=184*k),'bolt',Vs)
    cap=union(rev(K([(0,215),(134,215),(134,226),(110,229),(60,231),(60,236),(0,236)]),72),*[move(vert(K([(50,228),(128,224),(120,232),(60,240),(50,240)]),7*k),R('z',a)) for a in range(-8,350,45)])-union(*[cyl(5*k+.4,60,seg=10,z=205*k).translate(ca(a)) for a in TR],*[cyl(24*k,60,seg=16,z=205*k).translate(ca(a+PI/8,152)) for a in TR]); m.add(tag+'-actuator-cap',cap,'cast',Vs,'closes the cylinder'); m.add('cap-seal',torus(80*k,1.8*k,48,6).translate((0,0,214.6*k)),'teflon',Vs)
    tr=[V@T(*ca(a)) for V in Vs for a in TR]; dt=8.4*k+.4; m.add('actuator-tie-rod',cyl(dt/2,144*k,seg=10,z=98*k),'steel',tr,'clamps cap, cylinder and bonnet'); m.add('tie-rod-nut',nut(dt),'bolt',[a@T(0,0,z*k) for a in tr for z in(227.8,133.5)]); m.add('tie-rod-washer',washer(dt),'stainless',[a@T(0,0,z*k) for a in tr for z in(226.5,132.1)])
    bb=[V@T(*ca(a)) for V in Vs for a in HB]; m.add('bonnet-bolt',bolt(dt,33*k,'12',8),'bolt',[a@T(0,0,133.4*k) for a in bb]); m.add('bonnet-washer',washer(dt),'stainless',[a@T(0,0,132.1*k) for a in bb]); q=[(*ca(a,125)[:2],137*k) for a in(2*PI/12,3*PI/12)]; m.add('bonnet-lockwire',lockwire(*q,r=.5),'stainless',[V@R('z',45*n) for V in Vs for n in range(8)])
    m.add('indicator-housing',union(box(86*k,60*k,22*k,3).translate((0,0,247*k)),cyl(26*k,8*k,seg=30,z=234*k)),'cast',Vs,'shows where the poppet stands'); m.add('indicator-lid',box(80*k,54*k,3,1).translate((0,0,258*k+1.6)),'machined',Vs); m.add('indicator-screw',bolt(4,7,'pan',8),'bolt',[V@T(x*33*k,y*21*k,258*k+3.1) for V in Vs for x in(-1,0,1) for y in(-1,1)]); m.group(plug(11*k+2,40*k+4),[V@R('z',180)@T(43*k,0,247*k)@R('y',90) for V in Vs])
    plugs([V@R('z',a)@T(0,0,z*k)@R('y',90)@T(0,0,198*k) for V in Vs for a,z in bos],13*k+1); t=6.4 if lox else 5
    for V,s in zip(Vs,S):
        Wf=lambda deg,rr,z: V@R('z',-s*deg)@T(rr*k,0,z*k)@R('y',90)
        for deg,z,z2 in((112,150,-40),(148,199,-70),(205,150,-40)):
            M=Wf(deg,96,z); m.add('port-boss',cyl(16*k,26*k,13*k,20),'machined',M); f=M@T(0,0,26*k+2.9*t)@RX; m.group(bnut(t),f); h=100*k; a=pt(M,0,0,26*k+4*t); b=pt(M,0,0,h); M2=Wf(deg,96,z2); e=pt(M2,0,0,h); g=pt(M2,0,0,78*k); m.add('port-tube',pipe([a,b,e,g],t,t*.7,r=t*2.8),'stainless',job='feeds the cylinder'); u=un(e-b); F=at(b+(e-b)*.5,u,-M[:3,2]); m.group(pclamp(t,10,14,5),F); m.add('clamp-post',cyl(4,25*k+8,seg=12),'steel',F@T(t+14,0,-12)@R('y',90) if 0 else F@T(t+10,0,0)@R('y',90)); m.add('port-foot',cyl(15*k,16,12*k,20),'machined',at(pt(M2,0,0,78*k+4),-M2[:3,2]))
    dg=68 if lox else 262
    for q,(V,s) in enumerate(zip(Vs,S)): M=V@R('z',-s*dg)@T(194*k,0,-20*k)@R('y',90)@R('z',90*s if lox else 90); m.add('plate-pad',box(66,30,14,1).translate((0,0,-7)),'cast',M); m.group(dataplate(60,25,seed=seed+q),M)
    # round cover on a cast pad, with an eye bolt either side
    for V,s in zip(Vs,S):
        M=V@R('z',-s*90)@T(0,0,-20*k)@R('y',90); r0=186*k; m.add('cover-pad',union(cyl(56*k,42*k,52*k,40,z=r0-32*k)),'cast',M); m.add('inspection-cover',flange(52*k,1,8,8,43*k,5.5,1).translate((0,0,r0+11*k))+rev([(0,r0+11*k),(30*k,r0+11*k),(30*k,r0+11*k+12),(26*k,r0+11*k+14),(0,r0+11*k+14)],32),'machined',M,'closes the hand hole'); c=[M@q@T(0,0,r0+11*k+8) for q in around(8,43*k)]; m.add('cover-washer',washer(5),'stainless',c); m.add('cover-bolt',bolt(5,14,'hex',8),'bolt',[q@T(0,0,.7) for q in c]); m.add('cover-seal',ring(50*k,38*k,0,.8,40),'copper',M@T(0,0,r0+10*k))
        if lox: m.add('lifting-eye',union(move(torus(13,4.5,24,10),R('x',90)).translate((0,0,24)),cyl(8,10,6),cyl(5,18,seg=10,z=-18),cyl(12,3,seg=20)),'steel',[V@R('z',-s*(90+x))@T(z,0,59)@R('y',90)@T(0,0,0) for x,z in((-22,188),(22,188))])
VL=[at((0,s*VALVE_Y,Z_LOX),(0,s,0),(1,0,0)) for s in S]; VF=[at((0,s*998.2,Z_FUEL),(0,s,0),(0,0,-1)) for s in S]
valve('lox',VL,1.0,VALVE_Y-777.9,X0,rl,bl,JOINTS['lox-valve-dome'][0],(147,20,132,22,10),DN['lox_dome'],31)
valve('fuel',VF,.74,998.2-788.7,162.5,rf,bf,JOINTS['fuel-valve-manifold'][0],(121,16,106.7,20,11),DN['fuel_man'],37)
# sequence valve on the oxygen side, and the slim cylinder that hangs beside each oxygen valve
for s in S:
    y=s*(VALVE_Y+5); M=at((-186,y,Z_LOX+48),(-1,0,0),(0,0,1)); m.add('sequence-mount-pad',box(100,100,40,3).translate((0,0,-20.1)),'cast',M); m.add('sequence-valve-block',union(box(74,84,34,3).translate((0,0,27)),box(98,98,12,2).translate((0,0,6)))-union(*[cyl(4.6,40,seg=10,z=-10).translate((x*41,y_*41,0)) for x in(-1,1) for y_ in(-1,1)]),'cast',M,'passes pressure on once the poppet has moved'); m.add('sequence-block-bolt',bolt(8,16,'cap',8),'bolt',[M@T(x*41,y_*41,12.2) for x in(-1,1) for y_ in(-1,1)])
    m.add('sequence-spool-case',move(cyl(21,120,seg=28,z=-60)+cyl(25,14,seg=28,z=-60)+cyl(25,14,seg=28,z=46),at((0,0,49),(0,1,0))),'machined',M); m.add('sequence-case-nut',extr(poly(6,21),14),'stainless',[M@at((0,k*60,49),(0,k,0)) for k in(-1,1)]); m.group(plug(9,30),M@T(0,0,70)); m.group(dataplate(60,25,seed=50+s),M@T(38,0,28)@R('y',90)@R('z',90)) if 0 else None
    y=s*(VALVE_Y-50); m.add('cylinder-arm',union(box(74,64,30,4).translate((-198,y,Z_LOX-40)),box(20,90,56,4).translate((-174,y,Z_LOX-42))),'cast',job='hangs the slim cylinder on the valve'); H=at((-252,y,Z_LOX-20),(0,0,-1),(1,0,0))
    m.add('hanging-cylinder',rev([(0,0),(40,0),(46,4),(46,20),(75,20),(75,34),(68,38),(68,205),(75,209),(75,222),(68,226),(40,284),(34,292),(28,300),(0,300)],56),'cast',H,'slim cylinder under the valve'); A=[H@q for q in around(12,60)]; m.add('hanging-cylinder-bolt',bolt(7,10,'hex',8),'bolt',[a@T(0,0,20)@RX@T(0,0,1) for a in around(12,60.5,frame=H)]); m.add('hanging-cylinder-band',ring(71,68.1,0,16,56),'ground',[H@T(0,0,z) for z in(80,150)]); m.add('hanging-cylinder-drain',union(extr(poly(6,14),12),cyl(8,24,seg=16)),'stainless',H@T(0,0,300)); m.group(dataplate(60,25,seed=60+s),at((-322.5,y,Z_LOX-132),(-1,0,0),(0,1,0))); m.add('plate-pad',box(64,29,9,1).translate((0,0,-4.6)),'cast',at((-322.5,y,Z_LOX-132),(-1,0,0),(0,1,0)))
    # armoured hose hanging in a U from the oxygen valve's cylinder to the fuel valve's
    a=np.array((94,s*(VALVE_Y+219),Z_LOX-112)); b=np.array((-86,s*(998.2+163),Z_FUEL-46)); h=14; m.add('hose-boss',box(38,16,46,3),'machined',[T(a[0]-6,a[1],a[2]+18),T(b[0]+10,b[1],b[2]+24)]); q0=a-(0,0,18); q1=b-(0,0,18)
    m.group(hose([q0-(0,0,10),(a[0],a[1],b[2]-75),(b[0],b[1],b[2]-75),q1-(0,0,10)],h,70)); m.add('hose-end-nut',extr(poly(6,h*1.55),18),'stainless',[T(*a)@RX,T(*b)@RX]); m.add('hose-tag',ring(h*1.12,h*1.045,0,22,20),'tape',T(a[0],a[1],b[2]-20))
# ================================================================ pump inlet elbows
RI,WO=149.35,161.5
for i,s in enumerate(S):
    J=JOINTS['fuel-inlet'][i]; K=JOINTS['fuel-inlet-top'][i]; c=np.array(J['p'],float); o=-np.array(J['d'],float); a=np.array(K['p'],float); y2=728.; t=(y2-abs(c[1]))/abs(o[1]); b=c+o*t
    P=bend([a-(0,0,G),a-(0,0,70),(PX,s*y2,1010),b,c+o*G],235,6); nx=(1,0,0); _,tt,X,Y=frames(P,nx); O=[sweep(P,circ(WO),up=nx)]; Q=P.copy(); Q[0]-=tt[0]*2; Q[-1]+=tt[-1]*2; L=length(P)
    for k in(-1,1): O+=[sweep(P+X*k*(WO+4),[(-9,-6),(8,-5),(8,5),(-9,6)],up=nx),sweep(P+Y*k*(WO+4),[(-6,-9),(6,-9),(5,8),(-5,8)],up=nx)]
    O+=[move(rev([(WO-6,-7),(WO+11,-5),(WO+11,5),(WO-6,7)],56),M) for M in along(P,118,L-108,7)]; bos=[]
    for x,q,k in((.20,0,1),(.20,0,-1),(.40,0,1),(.40,0,-1),(.57,0,1),(.57,0,-1),(.70,1,1),(.40,1,1)): M=along(P,L*x)[0]; z=un(M[:3,q]*k); bos.append(at(M[:3,3]+z*(WO+17),z,M[:3,2])); O.append(move(cyl(24,30,19,24,z=-30),bos[-1]))
    M1=at(a-(0,0,G),(0,0,-1)); M2=at(c+o*G,o); fl=[]; cut=[]
    for Mx,q in((M1,K),(M2,J)): O.append(move(rev([(WO-6,21),(q['r']-1,21),(q['r']-3,44),(WO,78),(WO-6,78)],56),Mx)); cut+=[move(cyl(q['db']*1.3,60,seg=16),Mx@k@T(0,0,21.9)) for k in around(q['n'],q['rb'])]; cut.append(move(ring(260,WO+.5,-20,21.9,56),Mx)); fl.append(move(flange(q['r'],RI,22,q['n'],q['rb'],q['db']+1,2),Mx))
    m.add('inlet-elbow',union(union(*O)-sweep(Q,circ(RI),up=nx)-union(*cut),*fl),'cast',job='leads the stream from panel to pump'); m.add('inlet-seal',move(ring(J['rb']-8,RI,-G,0,56),M2),'teflon'); joint([M2@T(0,0,-G)],J['n'],J['rb'],J['db'],22+G,DN['inlet'],'inlet')
    cs=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); idx=[q for q in range(len(P)) if L*.55<cs[q]<L-45]
    for off in(-85,-30,30,85): w=math.sqrt((RI+4)**2-off**2); m.add('turning-vane',sweep((P+Y*off)[idx],[(-w,-2.5),(w,-2.5),(w,2.5),(-w,2.5)],up=nx),'machined',job='keeps the stream even round the bend')
    plugs(bos[:5],15); m.add('pressure-sensor',union(extr(poly(6,14),10),cyl(11,17,seg=20,z=10)),'stainless',bos[5:6]); m.group(plug(9,28),bos[5]@T(0,0,27)); m.add('elbow-drain',union(extr(poly(6,16),12),cyl(9,24,seg=16,z=12)),'stainless',bos[6:7]); M=along(P,L*.31)[0]
    for k in(-1,1): z=X[0]*k; F=at(M[:3,3]+z*(WO+12.5),z,(0,1,0) if 0 else (0,-k*1.0,0)); F=at(M[:3,3]+z*(WO+13),z,(0,k,0)); m.add('plate-pad',box(70,34,16,1).translate((0,0,-8)),'cast',F); m.group(dataplate(60,25,seed=70+k+s),F)
m.save()
