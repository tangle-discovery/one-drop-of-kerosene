"""Mounts: gimbal block, outriggers, turbopump supports, the two steering actuators.
Published (cad/f1.py): gimbal centre, dome seat, trunnion and pump pin positions. Everything else is shaped after photographs or assumed, and marked so."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *
m=Mod('mounts',cut='y:0'); ACC={}; KEEP=[]
def put(name,s,mat,M,job=''):
    """collect placements of one shape, so that a repeated part is stored once"""
    M=[M] if isinstance(M,np.ndarray) else list(M); KEEP.append(s); ACC.setdefault((name,id(s),mat),[s,[],job])[1].extend(M)
def flush():
    for (n,_,mat),(s,M,j) in ACC.items(): m.add(n,s,mat,M,j)
X=lambda s: move(s,R('y',90)); Y=lambda s: move(s,R('x',-90))      # turn a part made along z to lie along +x, +y
def rod(p,q,r,r2=None,seg=0): p,q=np.array(p,float),np.array(q,float); return move(cyl(r,float(np.linalg.norm(q-p)),r2,seg),at(p,q-p))
def wrap(P,r): return bead(arc(P,0,360,n=max(16,int(P*1.1)))[:-1],r,True)      # weld bead round a tube of radius P
def thread(r,L,p=4): n=int(L/p); return rev([(0,0)]+[q for k in range(n) for q in((r*.93,k*p),(r,k*p+p*.5))]+[(r*.93,n*p),(0,n*p)],16)
def cotter(r,L):      # split pin along z through a pin of radius r: eye above, legs bent below
    return union(cyl(1.6,2*L,seg=8,z=-L),move(torus(3.6,1.5,12,6),T(0,0,L+3.4)@R('x',90)),rod((0,0,-L+.5),(5,3,-L-6),1.3,seg=6),rod((0,0,-L+.5),(-5,3,-L-6),1.3,seg=6))
def grease(): return [('grease-fitting',union(extr(poly(6,5.2),5),cyl(3,11,2.4,10),ball(2.9,10).translate((0,0,11.5))),'bolt')]
def castle(d): s=nut(d)+cyl(d*.78,d*.35,seg=16,z=d*.8); return s-Manifold.batch_boolean([box(d*2,d*.16,d*.3).transform(R('z',60*k)[:3,:4]).translate((0,0,d*1.02)) for k in range(3)],_ADD)
from manifold3d import OpType; _ADD=OpType.Add
# ================================================================ gimbal block. Universal joint: jaws of the lower seat at +-x, jaws of the upper pad at +-y, a cross between them, a spherical bearing in the middle
def gimbal():
    G=Z_GIMBAL; z0=Z_PAD; zs=z0+2.4; zt=zs+24; C=T(0,0,G); J=JOINTS['gimbal-dome']
    # --- seat shims and lower seat casting
    a0=0; holes=[(J['rb']*math.cos(math.radians(a0+k*22.5)),J['rb']*math.sin(math.radians(a0+k*22.5)),11) for k in range(16)]
    for k,(a,b) in enumerate(((0,.8),(.8,1.6),(1.6,2.4))): put('seat-shim',ring(270-k,150+3*k,a,b,64)-union([cyl(11,9,seg=10,z=-2).translate((x,y,0)) for x,y,_ in holes]),'stainless',T(0,0,z0))
    seat=rev([(58,zs),(268,zs),(270,zs+2),(270,zt-3),(267,zt),(205,zt),(188,zt+5),(158,zt+30),(140,zt+70),(130,G-118),(126,G-98),(126,G+1),(97.6,G+1)]+[(97.6*math.cos(t),G-97.6*math.sin(t)) for t in np.radians(np.linspace(1,56,12))]+[(38,G-90),(38,G-120),(58,G-135),(92,zs+60),(92,zs+30)],72)
    ribs=[]
    for k in range(12):
        a=33.75+22.5*(k%6)+180*(k//6)
        ribs.append(move(extr([(110,zt-6),(228,zt-6),(228,zt+3),(160,zt+72),(134,G-125),(110,G-125)],13,z=-6.5),R('z',a)@R('x',90)))
    jaw=[]
    for s in(1,-1):
        p=[(-66,zt-8),(66,zt-8),(62,G-70),(62,G+22),(40,G+44),(-40,G+44),(-62,G+22),(-62,G-70)]; q=move(extr(p,60,[(0,G,38.05)]),np.array([[0,0,1,163],[1,0,0,0],[0,1,0,0],[0,0,0,1.]])); q=q-move(box(80,40,160,8),T(231,0,G-140))      # weight-saving pocket in the outer face
        w=[move(extr([(100,zt-4),(170,zt-4),(170,G-85),(128,G-110),(118,G-115)],14,z=-7),T(0,y,0)@R('x',90)) for y in(-44,0,44)]; jaw+=[move(q,R('z',0 if s>0 else 180))]+[move(x,R('z',0 if s>0 else 180)) for x in w]
    # keep the ribs outside the bearing cup
    clear=ring(159.5,126.2,G-147,G+90,64)      # room for the folds of the boot
    void=rev([(0,zs-5),(58,zs-5),(92,zs+30),(92,zs+60),(58,G-135),(38,G-120),(38,G-80),(97.6,G-30),(97.6,G+70),(0,G+70)],48)
    S=(union([seat]+ribs+jaw)-void-clear)-union([cyl(11,60,seg=12,z=zs-10).translate((x,y,0)) for x,y,_ in holes]+[cyl(22,40,seg=16,z=zt).translate((x,y,0)) for x,y,_ in holes])
    S=S-union([cyl(5.1,40,seg=10,z=G-30).translate((112*math.cos(a),112*math.sin(a),0)) for a in np.radians(np.arange(12)*30+15)])-union([box(26,16.2,14).translate((s*182,0,zs+.0)) for s in(1,-1)]); put('gimbal-lower-seat',S,'black_steel',np.eye(4),'stands on the dome and carries the ball cup and two jaws')
    put('seat-key',box(25,16,11.5,1),'machined',[T(s*182,0,zs+1) for s in(1,-1)])
    # --- the 16 seat bolts with washers and lockwire
    A=[T(x,y,zt)@R('z',a0+k*22.5) for k,(x,y,_) in enumerate(holes)]; put('gimbal-seat-bolt',bolt(20,zt-z0+44,'12',14),'machined',[a@T(0,0,2.8) for a in A]); put('seat-bolt-washer',washer(20),'stainless',A)
    for k in range(0,16,2): p,q=[np.array([holes[j][0],holes[j][1],zt+16.5]) for j in(k,k+1)]; e=(q-p)/np.linalg.norm(q-p); put('seat-lockwire',lockwire(p+e*14,q-e*14,.8),'stainless',np.eye(4))
    # --- ball, liner, cap
    th=np.radians(np.linspace(-90,24,28)); Rb=93.5
    ball_=rev([(26.03,G-math.sqrt(Rb**2-26**2))]+[(Rb*math.cos(t),G+Rb*math.sin(t)) for t in th if Rb*math.cos(t)>27]+[(74,G+40),(74,G+45),(26.03,G+45)],64).rotate((0,0,2.3)); ball_=ball_-union([move(torus(Rb,2.2,48,8),T(0,0,G-0)@R('x',90)@R('y',k*60+30)) for k in range(0)]+[cyl(4.2,24,seg=10,z=G+24).translate((52*math.cos(a),52*math.sin(a),0)) for a in np.radians(np.arange(6)*60)]); put('gimbal-ball',ball_,'ground',np.eye(4)@R('z',0),'the engine swings on this')
    tl=np.radians(np.linspace(-66,17,20)); put('ball-liner',move(rev([((Rb+.45)*math.cos(t),G+(Rb+.45)*math.sin(t)) for t in tl]+[(97.4*math.cos(t),G+97.4*math.sin(t)) for t in tl[::-1]],64),R('z',1.9)),'teflon',np.eye(4),'slippery lining of the cup')
    tc=np.radians(np.linspace(.9,16.6,8)); cap=rev([(97.6*math.cos(t),G+97.6*math.sin(t)) for t in tc]+[(97,G+31),(120,G+31),(124,G+27),(124,G+1.5)],64)-union([cyl(5.2,60,seg=10,z=G-10).translate((112*math.cos(a),112*math.sin(a),0)) for a in np.radians(np.arange(12)*30+15)]); put('ball-cap',cap,'machined',np.eye(4),'keeps the ball in its cup'); put('cap-screw',bolt(10,50,'cap',10),'bolt',[T(112*math.cos(a),112*math.sin(a),G+31) for a in np.radians(np.arange(12)*30+15)])
    put('cap-dust-ring',rev([(80,G+31.2),(96,G+31.2),(96,G+36),(84,G+38),(80,G+38)],40),'rubber',np.eye(4))
    put('ball-core-plug',rev([(0,G-60),(25.8,G-60),(25.8,G+10),(0,G+10)],24)-cyl(6,200,seg=10,z=G-100),'bronze',np.eye(4)); put('ball-core-snap-ring',ring(25.9,21,0,2.5,24),'bolt',[T(0,0,G+10.1),T(0,0,G-62.6)])
    # --- cross
    cr=cyl(158,60,seg=64,z=-30)+box(298,120,92,9)+box(120,298,92,9); cr=cr-cyl(129,200,seg=64,z=-100)-union([move(cyl(27.05,60,seg=24,z=100),R('z',90*k)@R('y',90)) for k in range(4)])-union([move(box(34,34,200,6),R('z',45+90*k)@T(146,0,0)) for k in range(0)]+[cyl(9,200,seg=12,z=-100).translate((146*math.cos(a),146*math.sin(a),0)) for a in np.radians([35,45,55,125,135,145,215,225,235,305,315,325])]); put('gimbal-cross',cr,'black_steel',C,'links the two pairs of jaws, a universal joint')
    put('cross-tie-stud',cyl(8.9,68,seg=12,z=-34),'bolt',[C@T(146*math.cos(a),146*math.sin(a),0) for a in np.radians([35,45,55,125,135,145,215,225,235,305,315,325])]); put('cross-tie-nut',nut(17)^cyl(40,9),'bolt',[C@T(146*math.cos(a),146*math.sin(a),30)@R('z',math.degrees(a)) for a in np.radians([35,45,55,125,135,145,215,225,235,305,315,325])])
    P4=[C@R('z',90*k)@R('y',90) for k in range(4)]      # +z of these runs out along each pin
    pin=rev([(7,131),(24,131),(27,134),(27,226),(25,228),(7,228)],28)-union([ring(30,25.4,218,220.6,24)]); put('pivot-pin',pin,'ground',P4,'carries one jaw on the cross')
    for a,b,mt in((149.2,150.6,'stainless'),(150.7,152.1,'stainless'),(152.3,157.4,'bronze'),(157.6,162.8,'steel')): put({'stainless':'pin-shim','bronze':'pin-thrust-washer','steel':'pin-spacer'}[mt],ring(44 if mt!='bronze' else 41,27.3,a,b,32),mt,P4)
    put('pin-bearing-race',ring(38,34,166,214,32),'ground',P4); put('pin-bearing-sleeve',ring(29.6,27.05,166,214,28),'bronze',P4); put('pin-bearing-roller',cyl(2.05,44,seg=8,z=168),'ground',[p@T(31.8*math.cos(a),31.8*math.sin(a),0) for p in P4 for a in np.arange(0,2*PI,2*PI/36)]); put('pin-bearing-seal',ring(37.8,27.2,214.3,218,28),'rubber',P4)
    put('pin-snap-ring',ring(31.5,25.6,218.2,220.4,24)-box(12,7,20).translate((30,0,219)),'bolt',P4)
    cp=ring(56,0,223.2,229,40) if False else rev([(0,228.6),(30,228.6),(30,223.2),(54,223.2),(56,225),(56,229),(38,232),(34,238),(0,238)],36); cp=cp-union([cyl(4.2,30,seg=8,z=215).translate((47*math.cos(a),47*math.sin(a),0)) for a in np.radians(np.arange(6)*60)])-cyl(3,40,seg=8,z=210); put('pin-retainer-cap',cp,'machined',P4,'keeps the pin from walking out')
    sc=[p@T(47*math.cos(a),47*math.sin(a),229.3) for p in P4 for a in np.radians(np.arange(6)*60)]; put('retainer-screw',bolt(8,24,'hex',8),'bolt',sc); put('retainer-washer',washer(8),'stainless',[q@T(0,0,-1.2) for q in sc])
    for p in P4:
        for k in range(0,6,2): a,b=[np.array([47*math.cos(x),47*math.sin(x),233.2]) for x in np.radians([60*k,60*k+60])]; e=(b-a)/np.linalg.norm(b-a); put(f'retainer-lockwire',LW,'stainless',p@at((a+b)/2,e,(0,0,1)))
    put('grease-fitting',grease()[0][1],'bolt',[p@T(0,0,238) for p in P4]+[C@R('z',45+90*k)@T(124,0,-60)@R('y',90) for k in range(4)])
    # --- upper pad with its two hanging jaws
    pad=cyl(166,26,seg=72,z=0)+box(124,442,26,5).translate((0,0,13)); pad=pad+union([move(extr([(-62,2),(62,2),(62,-62),(40,-86),(-40,-86),(-62,-62)],60,[(0,-41+0,38.05)]),np.array([[1,0,0,0],[0,0,-s,s*223 if s>0 else -223],[0,s*0+1,0,0],[0,0,0,1.]])) for s in(1,)]) if False else pad
    zp=G+41; J2=[]
    for s in(1,-1): q=extr([(-62,G+45),(-62,G-24),(-40,G-46),(40,G-46),(62,G-24),(62,G+45)],60,[(0,G,38.05)]); J2.append(move(move(q,np.array([[0,0,1,163],[1,0,0,0],[0,1,0,0],[0,0,0,1.]])),R('z',90*s)))
    H8=[(147*math.cos(a),147*math.sin(a)) for a in np.radians(np.arange(8)*45+22.5)]
    pad=pad.translate((0,0,zp))+union(J2)-union([cyl(10.3,60,seg=16,z=zp-10).translate((x,y,0)) for x,y in H8]+[cyl(15.6,20,seg=20,z=zp+9.5).translate((x,y,0)) for x,y in H8]+[cyl(28,60,seg=24,z=zp-10)]+[cyl(74.1,4.1,seg=48,z=zp-.1)]+[cyl(6,60,seg=10,z=zp-1).translate((52*math.cos(a),52*math.sin(a),0)) for a in np.radians(np.arange(6)*60)]+[cyl(9.5,30,seg=14,z=zp+15).translate((52*math.cos(a),52*math.sin(a),0)) for a in np.radians(np.arange(6)*60)]+[box(66,18.2,20).transform((R('z',45+90*k)@T(118,0,26+zp))[:3,:4]) for k in range(4)]); put('gimbal-upper-pad',pad,'black_steel',np.eye(4),'bolts to the vehicle')
    put('pad-key',box(64,18,13,1.2),'machined',[T(0,0,zp+20.6)@R('z',45+90*k)@T(118,0,0) for k in range(4)],'takes side load'); put('pad-key-screw',bolt(6,14,'pan',8),'bolt',[T(0,0,zp+24)@R('z',45+90*k)@T(118+x,0,0) for k in range(4) for x in(-20,20)] if False else [T(0,0,zp+25.4)@R('z',45+90*k)@T(118+x,0,-2) for k in range(4) for x in(-20,20)])
    put('pad-bush',ring(10.2,8.2,-.4,9,16),'bronze',[T(x,y,zp) for x,y in H8]); put('pad-bolt',bolt(16,22,'cap',12),'bolt',[T(x,y,zp+11.8) for x,y in H8]); put('pad-washer',ring(15.4,8.4,0,2,16),'stainless',[T(x,y,zp+9.6) for x,y in H8]); put('ball-stem-screw',bolt(11,34,'cap',10),'bolt',[T(52*math.cos(a),52*math.sin(a),zp+15) for a in np.radians(np.arange(6)*60)]); put('pad-centre-plug',rev([(0,0),(27.8,0),(27.8,18),(22,20),(0,20)],24)-extr(poly(6,9),20,z=12),'machined',T(0,0,zp+4.2))
    # --- boot: folds between the cross and the cup, two clamp bands, screws; a second small one under the pad
    n=6; o=[]; i=[]; zb=G-128; h=92/n
    for k in range(n*2+1): r=134+(17 if k%2 else 0); z=zb+k*h/2; o+=[(r+2.6,z-1.3),(r+2.6,z+1.3)]; i+=[(r,z-.8),(r,z+.8)]
    o=[(136.6,zb-15)]+o+[(136.6,zb+106)]; i=[(133.6,zb-15)]+i+[(133.6,zb+106)]; put('gimbal-boot',rev(o+i[::-1],64),'rubber',np.eye(4),'keeps dirt off the ball')
    put('boot-land',ring(133.5,126,zb-16,zb-3,64)+ring(133.5,129.2,G-31.5,G-20,48),'aluminium',np.eye(4)); put('boot-clamp-band',ring(138.4,136.7,-5,5,64),'stainless',[T(0,0,zb-9),T(0,0,zb+99)]); lug=[('boot-clamp-lug',box(12,16,10,1).translate((143,0,0)),'stainless'),('boot-clamp-screw',move(bolt(5,26,'pan',8),at((144,9,0),(0,1,0))),'bolt')]
    for n_,s,mt in lug: put(n_,s,mt,[T(0,0,z)@R('z',a) for z in(zb-9,zb+99) for a in(45,225)])
    for n_,s,mt in dataplate(60,30): put(n_,s,mt,at((224.2-1,0,G-68),(1,0,0),(0,1,0)) if False else at((0,-223.2,G+31),(0,-1,0),(1,0,0)))
_a=np.radians(60); LW=lockwire((0,0,-17),(0,0,17),.55)
# ================================================================ struts, feet, trunnions
GON=extr([(594/math.cos(PI/12)*math.cos(a),594/math.cos(PI/12)*math.sin(a)) for a in np.arange(12)*PI/6+PI/12],3000,z=-1000)      # the 12-sided bands the feet stand on
_v=594/math.cos(PI/12); _r=[]
for _k in range(12): _w=R('z',15+30*_k); _r.append(move(union(move(box(26,46,3000),T(_v-9-2.2,22.5*math.cos(PI/12),0)@R('z',15)),move(box(26,46,3000),T(_v-9-2.2,-22.5*math.cos(PI/12),0)@R('z',-15))),_w))
GON=GON+union(_r)
HF=62      # height of the foot pin above the band
RACE=X(ring(25,17,-14,14,24)-ball(21.1,20)); BUSH=X((ball(20.9,20)^cyl(30,36,seg=20,z=-18))-cyl(13.05,60,seg=16,z=-30)); FPIN=X(union(cyl(13,92,seg=18,z=-44),cyl(18.5,7,seg=20,z=-51))-cyl(2,60,seg=8,z=-80)); FNUT=X(castle(20)); FWASH=X(ring(21,13.2,0,2.6,20)); COT=cotter(12,17); FB=bolt(12,30,'hex',10); FW=washer(12); EARB=X(ring(17,13.1,0,17.6,18)); SHIMF=X(ring(22,13.3,0,1.3,20)); FLW=lockwire((0,0,-22),(0,0,22),.6); GF=grease()[0][1]
def foot(a,s,z,to,rise=0):
    """one foot on a band; returns the pin centre and the pin direction. Local frame: +z off the band, +x up the engine"""
    f0=round(a/30)*30; t=594*math.tan(math.radians(a-f0)); an=f0 if abs(t)<130 else a; b=math.radians(an); nn=np.array([math.cos(b),s*math.sin(b),0]); ab=math.radians(a); R0=594/math.cos(math.radians(a-f0)); p=np.array([R0*math.cos(ab),s*R0*math.sin(ab),z]); F=at(p+nn*rise,nn,(0,0,1)); pin=p+nn*(HF+rise)
    u=np.array(to)-pin; u/=np.linalg.norm(u); ul=F[:3,:3].T@u; g=math.degrees(math.atan2(ul[1],ul[0])); K=R('z',g)      # fork turned toward the strut
    ho=[(63*math.cos(q),63*math.sin(q)) for q in np.radians(np.arange(6)*60+30)]; base=extr(slab(152,150,16),20+(0 if rise else 30),z=0 if rise else -30)+extr(slab(140,138,14),4,z=20)
    ear=lambda y: extr([(-46,-20),(46,-20),(40,HF-22),(27,HF+17),(14,HF+29),(-14,HF+29),(-27,HF+17),(-40,HF-22)],16,[(0,HF,17.1)]); fk=[move(ear(0),np.array([[1,0,0,0],[0,0,-1,y],[0,1,0,0],[0,0,0,1.]])) for y in(36,-20)]; gs=[box(9,20,34,2).translate((x,y,30)) for x in(-24,24) for y in(-43,43)]
    body=union([base,cyl(47,34,40,32)]+[move(q,K) for q in fk+gs]); body=body-union([cyl(6.6,90,seg=10,z=-45).translate((x,y,0)) for x,y in ho]+[cyl(14,60,seg=16,z=24).translate((x,y,0)) for x,y in ho]+[move(box(140,39.5,80).translate((0,0,24+40)),K)]); body=body-move(GON,np.linalg.inv(F))
    if rise: put('foot-riser',extr(slab(152,150,16),rise-.2,z=-rise+.1)-box(121,101,200),'silver_paint',F,'lifts this foot clear of the spare seat')
    put('strut-foot',body,'silver_paint',F,'holds a strut to the jacket')
    B=[F@T(x,y,24) for x,y in ho]; put('foot-bolt',FB,'bolt',[q@T(0,0,1.7) for q in B]); put('foot-bolt-washer',FW,'stainless',B)
    for k in range(0,6,2): x=[np.array([*ho[j],31]) for j in(k,k+1)]; e=x[1]-x[0]; put('foot-lockwire',FLW,'stainless',F@at((x[0]+x[1])/2+np.array([0,0,1.]),e,(0,0,1)))
    # weld bead round the foot, laid on the band
    ol=np.array(slab(156,154,17,4)); W=[]; Gi=np.linalg.inv(F)
    for q0,q1 in zip(ol,np.roll(ol,-1,0)):
        for f in np.linspace(0,1,max(1,int(np.linalg.norm(q1-q0)/12)),endpoint=False): w=F@np.array([*(q0+(q1-q0)*f),0,1.]); aa=math.degrees(math.atan2(w[1],w[0])); rr=594/math.cos(math.radians((aa+15)%30-15)); h=math.hypot(w[0],w[1]); W.append([w[0]*rr/h,w[1]*rr/h,w[2]])
    put('foot-weld',bead(W,5.5,True),'braze',np.eye(4))
    D=F@K@T(0,0,HF)@R('z',90); put('foot-pin',FPIN,'ground',D); put('pin-washer',FWASH,'stainless',[D@T(36.1,0,0),D@R('z',180)@T(36.1,0,0)]); put('pin-castle-nut',FNUT,'bolt',D@T(38.8,0,0)); put('cotter-pin',COT,'stainless',D@T(38.8+20*1.02,0,0)@R('x',25)); put('ear-bush',EARB,'bronze',[D@T(19.4,0,0),D@R('z',180)@T(19.4,0,0)]); put('foot-pin-shim',SHIMF,'stainless',[D@T(18,0,0),D@R('z',180)@T(18,0,0)])
    put('grease-fitting',GF,'bolt',F@K@T(-30,28,HF+13)@R('y',-52)); return pin,D[:3,0]
_E={}
def ends(rT,rn):
    """shared forged ends, sleeve, nuts for one strut size"""
    if (rT,rn) in _E: return _E[rT,rn]
    eye=(rev([(0,16),(rn*.86,20),(rn*.92,44),(rn+1,56),(rT-3,104),(rT,112),(rT,118),(rT-7,118),(rT-7,138),(0,138)],40)+X(ring(35,20,-17,17,32)))-X(cyl(25.05,80,seg=24,z=-40))-cyl(rT-16,60,rT-14,24,z=92)
    c=rn; soc=rev([(0,0),(c+1,0),(c+3,3),(c+3,14),(c+1,18),(rT-3,64),(rT,72),(rT,78),(rT-7,78),(rT-7,96),(rT-16,96),(rT-16,60),(c*.7,20),(0,20)],40)
    slv=(extr(poly(6,rn*1.16),58)^rev([(0,0),(rn*1.02,0),(rn*1.18,5),(rn*1.18,53),(rn*1.02,58),(0,58)],32))+ring(rn*1.14,rn*.3,14,44,32); slv=slv-union([X(cyl(5,200,seg=10,z=-100)).translate((0,0,29)),Y(cyl(5,200,seg=10,z=-100)).translate((0,0,29))])-cyl(rn*.64,200,seg=16,z=-50)
    jn=(extr(poly(6,rn*1.22),13)^rev([(0,0),(rn*1.05,0),(rn*1.24,3),(rn*1.24,10),(rn*1.05,13),(0,13)],24))-cyl(rn*.64,40,seg=16,z=-5); tab=ring(rn*1.12,rn*.65,0,1.4,24)+box(1.4,12,14).translate((rn*1.09,0,6))
    _E[rT,rn]=(eye,soc,slv,jn,tab,thread(rn*.62,190),wrap(rT+.5,4.2)); return _E[rT,rn]
FOIL={}
def strut(pin,pdir,e,s0,rT,rn,foil=0,s=1):
    """from the foot pin to the socket of the trunnion forging: forged eye, tube, forged end, sleeve and two nuts. s0 = distance from the trunnion centre to the socket face"""
    e=np.array(e,float); L=np.linalg.norm(e-pin); u=(e-pin)/L; A=at(pin,u,pdir); eye,soc,slv,jn,tab,thr,wb=ends(rT,rn); B=at(e,-u,pdir)
    put('strut-eye-end',eye,'silver_paint',A,'forged end, turns on the foot pin'); put('spherical-race',RACE,'bronze',A); put('spherical-bush',BUSH,'ground',A); z1=L-(s0+13+58+13+3+78+3); put('strut-tube',ring(rT,rT-6.5,118.6,z1-.4,40),'silver_paint',A,'the long member'); put('strut-weld',wb,'braze',[A@T(0,0,118.3),A@T(0,0,z1)])
    q=s0; put('jam-nut',jn,'bolt',B@T(0,0,q)); q+=13; put('lock-tab',tab,'stainless',B@T(0,0,q)); q+=1.5; put('adjusting-sleeve',slv,'machined',B@T(0,0,q),'sets the length of the strut'); q+=58; put('lock-tab',tab,'stainless',B@T(0,0,q+1.4)@R('x',180)); q+=1.5; put('jam-nut',jn,'bolt',B@T(0,0,q)); q+=13; put('strut-socket-end',soc,'silver_paint',B@T(0,0,q)); put('strut-thread',thr,'machined',B@T(0,0,s0-50))
    J=B@R('z',75); put('bond-jumper',BJ(rn,rT),'braid',J@T(0,0,s0)); put('bond-lug',box(3,13,16,.8),'copper',[J@T(rn*1.34,0,s0-23),J@T(rT*.86,0,s0+137)]); put('bond-screw',BS,'bolt',[J@at((rn*1.34+1.5,0,s0-23),(1,0,0)),J@at((rT*.86+1.5,0,s0+137),(1,0,0))])
    # plate, and on some struts a riveted wrap of bossed foil (seen on the trolley picture)
    T0,T1=118.6,z1
    if foil and T1-T0>120:
        k=round(T1-T0-50); key=(k,rT)
        if key not in FOIL:
            nz=int(k/9); q=np.arange(40)*2*PI/40; o=[np.stack([(rT+1.0+(1.5*((i+j)%2) if 0<i<nz else 0))*np.cos(q),(rT+1.0+(1.5*((i+j)%2) if 0<i<nz else 0))*np.sin(q),np.full(40,k*i/nz)],1) for i in range(nz+1) for j in [np.arange(40)]]; FOIL[key]=(loft(o)-cyl(rT+.15,k+20,seg=40,z=-10))+box(3,24,k).translate((rT+2.2,0,k/2))-cyl(rT+.15,k+20,seg=40,z=-10)
        put('strut-foil',FOIL[key],'foil',A@T(0,0,T0+25)); put('foil-rivet',RIV,'aluminium',[A@T(0,0,T0+25+z)@at((rT+3.7,y,0),(1,0,0)) for z in np.linspace(8,k-8,max(3,int(k/22))) for y in(-7,7)]); put('foil-strap',STR(rT),'stainless',[A@T(0,0,T0+25+z) for z in np.linspace(12,k-12,max(2,int(k/130)+1))])
    else:
        for n_,sh,mt in PLT: put('strut-'+n_ if n_=='data-plate' else n_,sh,mt,A@T(0,0,T0+50+(T1-T0)*.2)@at((rT-.3,0,0),(1,0,0),(0,1,0)))
        cb=CLIP(rT); [put(n_,sh,mt,A@T(0,0,T0+(T1-T0)*f)@R('z',150)) for f in(.12,.82) for n_,sh,mt in cb]
    return A,L,u
_J={}; BS=bolt(6,9,'hex',8)
def BJ(rn,rT):
    if rn not in _J: _J[rn]=sweep(bend([(rn*1.36,0,-20),(rn*1.7,0,8),(rn*2.25,0,58),(rn*2.0,0,112),(rT*.88,0,136)],60,10),[(2.2,-5),(2.2,5),(-1.2,5),(-1.2,-5)])
    return _J[rn]
RIV=ball(2.4,8).scale((1,1,.7)); PLT=dataplate(56,30); _S={}; _C={}
def STR(r):
    if r not in _S: _S[r]=union(ring(r+4.6,r+2.4,-6,6,36)-box(40,30,30).translate((r,0,0)),ring(r+7.2,r+4.0,-6,6,36)^box(60,34,30).translate((r,0,0)))
    return _S[r]
def CLIP(r):      # split band with two ears, two bolts: lines builders can hang things on it
    if r not in _C:
        b=ring(r+4.5,r+.1,-13,13,36)+box(2*(r+22),13,26,1.5)-cyl(r+.1,60,seg=36,z=-30); b=b-box(200,1.6,60)-union([Y(cyl(4.2,60,seg=8,z=-30)).translate((s*(r+13),0,0)) for s in(1,-1)]); M=[at((s*(r+13),6.5,0),(0,1,0)) for s in(1,-1)]
        _C[r]=[('strut-band',b,'aluminium')]+[('band-bolt',move(bolt(8,22,'hex',8),q),'bolt') for q in M]+[('band-nut',move(nut(8),at((s*(r+13),-6.5,0),(0,-1,0))),'bolt') for s in(1,-1)]
    return _C[r]
def tie(p,q,r=11):      # thin cross brace with a turnbuckle between two strut bands (assumed)
    p,q=np.array(p,float),np.array(q,float); L=np.linalg.norm(q-p); A=at(p,q-p); put('brace-rod',cyl(r,L*.36,seg=14,z=6)+cyl(r*.7,L*.12,seg=12,z=L*.36+5)+cyl(r,L*.36,seg=14,z=L*.64-6)+cyl(r*.7,L*.12,seg=12,z=L*.52),'silver_paint',A); put('turnbuckle',(cyl(r*1.7,L*.17,seg=20,z=L*.415)^extr(poly(6,r*1.75),L*.17,z=L*.415))-box(r*4,r*1.2,L*.09).translate((0,0,L/2)),'machined',A); put('turnbuckle-nut',extr(poly(6,r*1.4),7)-cyl(r*.72,30,seg=10,z=-9),'bolt',[A@T(0,0,L*.415-7.1),A@T(0,0,L*.585+.1)])
    for z,d in((0,1),(L,-1)): put('brace-end',ball(r*1.7,14)+cyl(r*1.25,24,seg=14) if d>0 else ball(r*1.7,14)+cyl(r*1.25,24,seg=14,z=-24),'silver_paint',A@T(0,0,z))
def hub(name,e,U,s0,rn,extra,cuts):
    """trunnion forging: a socket along each strut, webs between them, plus the fork or ring"""
    e=np.array(e,float); o=[ball(rn*2.1,32).translate(tuple(e))]
    for u in U: o.append(rod(e,e+u*s0,rn*1.5,rn*1.18,28))
    for i in range(len(U)):
        for j in range(i):
            if U[i]@U[j]>.55: o.append(Manifold.batch_hull([ball(6,8).translate(tuple(e+q*f)) for q in(U[i],U[j]) for f in(20,s0*.86)]))
    b=union(o+extra)-union([rod(e+u*(s0-52),e+u*(s0+30),rn*.635,seg=16) for u in U]+cuts); put(name,b,'silver_paint',np.eye(4),'gathers the struts at one pin')
    put('hub-weld',bead(arc(rn*1.40,0,360,n=30)[:-1],4,True),'braze',[at(e+u*s0*.52,u) for u in U])
def outriggers():
    h=math.sqrt(.5)
    for k,s in enumerate((-1,1)):
        t=np.array(TRUNNION[k],float); n=np.array([-h,s*h,0]); tt=np.array([n[1],-n[0],0]); e=t-n*96; U=[]; A=[]
        for a,z in ((119,-25),(151,-25),(119,635),(151,635)):
            pin,pd=foot(a,s,z,e); u=(pin-e)/np.linalg.norm(pin-e); U.append(u); A.append(strut(pin,pd,e,150,50,27,foil=(z>0),s=s))
        # fork for the actuator's lower eye: pin across, +-28 mm clear
        F=at(t,tt,n); fk=[];
        for q in(1,-1): fk.append(move(extr([(-110,-44),(-40,-58),(6,-52),(40,-34),(52,-14),(52,14),(40,34),(6,52),(-40,58),(-110,44)],26,[(0,0,27.1)],z=29 if q>0 else -55),F))
        hub('actuator-trunnion',e,U,150,27,fk+[move(box(50,110,116,10),at(t-n*92,n,tt))],[move(cyl(66,57,seg=32,z=-28.5),F)]); put('trunnion-bush',ring(27,22.1,0,30,24)+ring(34,22.1,26.2,30,24),'bronze',[F@T(0,0,29),F@R('x',180)@T(0,0,29)]); put('trunnion-pin',(cyl(22,136,seg=28,z=-62)+cyl(31,10,seg=28,z=-72))-cyl(8,300,seg=12,z=-150)-X(cyl(2.4,80,seg=8,z=-40)).translate((0,0,82-4)),'ground',F@T(0,0,-.5),'holds the actuator'); put('trunnion-nut',castle(30)-cyl(8,300,seg=12,z=-150),'bolt',F@T(0,0,62)); put('trunnion-washer',ring(34,22.3,0,2.6,24),'stainless',F@T(0,0,59.2)); put('trunnion-cotter',cotter(20,26),'stainless',F@T(0,0,62+30.6)@R('x',90)@R('z',30))
        kp=[('pin-keeper',box(46,16,5,1).translate((36,0,-64))-cyl(31.4,400,seg=28,z=-200),'stainless')]; [put(a_,b_,c_,F) for a_,b_,c_ in kp]; put('keeper-screw',bolt(6,14,'hex',8),'bolt',F@T(50,0,-61.4)@R('x',180))
        # braces between neighbours
        mid=lambda i,f: A[i][0][:3,3]+A[i][2]*A[i][1]*f
        for i,j in((0,1),(2,3),(0,2),(1,3)): p,q=mid(i,.40),mid(j,.40); d=(q-p)/np.linalg.norm(q-p); tie(p+d*62,q-d*62,9); [put('brace-lug',cyl(13,16,18,16),'silver_paint',at(x+w*49.5,w)) for x,w in((p,d),(q,-d))]
def pump_supports():
    for k,s in enumerate((-1,1)):
        t=np.array(PUMP_PIN[k],float); e=t+np.array([-70,s*6,0]); U=[]; s0=128 if s>0 else 190
        for a,z in (((36,-25),(62,-25),(62,635),(30,635)) if s>0 else ((0,635),(24,635))):      # No. 1 side: two only, the gas generator stands where the others would go
            pin,pd=foot(a,s,z,e,26 if a==0 else 0); U.append((pin-e)/np.linalg.norm(pin-e)); strut(pin,pd,e,s0,40,22,foil=(z>0),s=s)
        F=at(t,(0,s,0),(1,0,0)); slot=[move(cyl(46,90,seg=36,z=-38),F),move(box(110,84,84,8),F@T(-55,0,4))]; so=union(cyl(29.1,300,seg=24,z=-150),box(0.1,.1,.1)); so=union(so.translate((-7,0,0)),so.translate((7,0,0)),box(14,58,300))      # slotted: lets the pump grow
        hub('pump-support-hub',e,U,s0,22,slot,[move(so,F)]); sb=ring(28.8,24.1,-37,51,24)
        put('support-slide-block',(box(57,57,88,3)^union(cyl(28.8,200,seg=24,z=-100).translate((6.5,0,0)),cyl(28.8,200,seg=24,z=-100).translate((-6.5,0,0)))).translate((0,0,7))-cyl(24.05,300,seg=24,z=-150),'bronze',F); put('pump-support-pin',cyl(24,164,seg=28,z=-84)+cyl(20,30,seg=20,z=78)-cyl(9,400,seg=12,z=-200),'ground',F,'carries the turbopump'); put('support-washer',ring(43,24.3,0,5,32),'silver_paint',[F@T(0,0,52.2),F@T(0,0,-43.2)])
        for j in range(3): put('support-shim',ring(43-j*1.5,24.3,0,1.2,28)-box(60,49,9).translate((-30,0,0)),'stainless',F@T(0,0,57.3+1.3*j)@R('z',40*j))
        put('support-nut',castle(36)-cyl(9,400,seg=12,z=-200),'bolt',F@T(0,0,61.3)); put('support-cotter',cotter(20,30),'stainless',F@T(0,0,61.3+36.7)@R('x',90)); q=[F@T(43*math.cos(x),43*math.sin(x),52+5.3) for x in ()]
        put('hub-keeper-bolt',bolt(10,30,'hex',10),'bolt',[F@T(-80+x,y,46.2+1.2) for x in(-14,14) for y in(-28,28)]); put('hub-keeper-washer',washer(10),'stainless',[F@T(-80+x,y,46) for x in(-14,14) for y in(-28,28)]); put('grease-fitting',GF,'bolt',F@T(0,-46*s,10)@R('x',90*s))
        # the lug on the pump side: a slotted plate that slides between turbine and fuel inlet, with an eye for the pin
        pl=box(112,230,19,2).translate((0,433,464.5))-union([extr(slab(24,60,11.9),60,z=440).translate((x,430,0)) for x in(-28,28)]+[cyl(6.3,60,seg=10,z=440).translate((x,y,0)) for x in(-42,-14,14,42) for y in(332,360)]+[cyl(10,13,seg=16,z=445.5-3).translate((x,y,0)) for x in(-42,-14,14,42) for y in(332,360)])
        ey=Y(cyl(33,43,seg=32,z=540)).translate((0,0,477)); gu=[move(extr([(496,456),(552,446),(552,474),(496,474)],12,z=-6),T(x,0,0)@np.array([[0,0,1,0],[1,0,0,0],[0,1,0,0],[0,0,0,1.]])) for x in(-24,0,24)]
        Lg=at((PX,0,0),(0,0,1),(1,0,0))@R('z',0 if s>0 else 180); put('pump-support-lug',(union([pl,ey]+gu)-Y(cyl(24.1,200,seg=28,z=500)).translate((0,0,477))),'machined',Lg,'takes the pump weight to the pin'); put('lug-bolt',bolt(12,34,'cap',10),'bolt',[Lg@T(x,y,455.4)@R('x',180) for x in(-42,-14,14,42) for y in(332,360)])
        for j in range(3): put('lug-shim',box(110-j*3,56,1.3).translate((0,346,474.75+j*1.4))-union([cyl(6.3,60,seg=10,z=440).translate((x,y,0)) for x in(-42,-14,14,42) for y in(332,360)]),'stainless',Lg)
# ================================================================ steering actuator, outside look only; the shape is assumed. +z from the lower pin to the upper pin, +x away from the engine, pins along y
def actuator():
    o=[]; add=lambda n,s,mt: o.append((n,s,mt)); L=float(np.linalg.norm(np.array(ACT_TOP[0])-np.array(TRUNNION[0])))
    def eye(z,d):      # rod-end bearing; d = way the shank points
        b=(Y(ring(56,38,-24,24,40))).translate((0,0,z)); sh=rod((0,0,z+d*46),(0,0,z+d*112),30,33,28); w=box(50,40,40,8).translate((0,0,z+d*52)); add('rod-end',(b+sh+w)-Y(cyl(38.05,100,seg=36,z=-50)).translate((0,0,z)),'steel'); add('rod-end-race',Y(ring(38,27,-20,20,36)-ball(33.1,28)).translate((0,0,z)),'bronze'); add('rod-end-ball',Y((ball(33,28)^cyl(50,54,seg=28,z=-27))-cyl(22.05,90,seg=24,z=-45)).translate((0,0,z)),'ground')
        add('rod-end-seal',Y(ring(37.8,29,20.4,23.5,28)).translate((0,0,z)),'rubber'); add('rod-end-seal',Y(ring(37.8,29,-23.5,-20.4,28)).translate((0,0,z)),'rubber'); o.append(('grease-fitting',move(GF,at((44*.7,0,z-d*44*.7) if False else (0,-9,z-d*55.5),(0,0,-d))),'bolt'))
    eye(0,1); eye(L,-1)
    # ends, barrel, ties
    Zc=[(118,186),(842,914)]; tr=[(x*76,y*76) for x in(1,-1) for y in(1,-1)]
    for i,(a,b) in enumerate(Zc):
        c=box(196,196,b-a,12).translate((0,0,(a+b)/2)); bs=union([move(cyl(17,9,14.5,20),at(p,d)) for p,d in (((97,55,(a+b)/2),(1,0,0)),((97,-55,(a+b)/2),(1,0,0)),((-97,0,(a+b)/2),(-1,0,0)),((30,-97,(a+b)/2),(0,-1,0)))])
        c=(c+bs)-union([cyl(9.6,200,seg=14,z=a-50).translate((x,y,0)) for x,y in tr])-cyl(56 if i==0 else 33,80,seg=36,z=b-24 if i==0 else a-4)-cyl(78.1,30,seg=40,z=b-14 if i==0 else a-16); c=c-(cyl(24,60,seg=20,z=a-10) if i==0 else cyl(56,26,seg=36,z=a-4)); c=c-union([move(box(90,12,30,3),T(s*98,s*0,(a+b)/2)) for s in()] or [box(.1,.1,.1).translate((0,0,-500))]); add('actuator-end-block',c,'painted_grey')
        for p,d in (((106,55,(a+b)/2),(1,0,0)),((-106,0,(a+b)/2),(-1,0,0)),((30,-106,(a+b)/2),(0,-1,0))): add('port-plug',move(union(extr(poly(6,9.5),8,z=2.5),cyl(12,2.6,seg=16)),at(p,d)),'bolt')
    a,b=172.4,857.6; add('actuator-barrel',union([ring(70,56,a,b,56)]+[ring(77.8,69,a,a+13.4,48),ring(77.8,69,b-13.2,b,48)]+[ring(77,69,z-4,z+4,48) for z in np.arange(232,820,49)]),'painted_grey')
    put_=[]
    for x,y in tr:
        add('tie-rod',cyl(9.2,840,seg=14).translate((x,y,97)),'machined')
        for z,d in((117.8,-1),(914.2,1)): add('tie-rod-nut',move(nut(18),at((x,y,z+d*2.6),(0,0,d))),'bolt'); add('tie-rod-washer',move(washer(18),at((x,y,z),(0,0,d))),'stainless')
    add('piston',ring(55.6,29.8,540,612,44)-union([ring(60,50.5,z,z+6,40) for z in(552,573,594)]),'machined')
    for z in(552,573,594): add('piston-ring',ring(55.9,50.7,z+.3,z+5.7,40),'teflon')
    add('piston-nut',move(castle(30),T(0,0,539.8)@R('x',180)),'bolt'); add('piston-rod',(rev([(0,506),(14.8,506),(14.8,540),(29.7,540),(32,614),(32,L-150),(28,L-140),(0,L-140)],40)-cyl(14,L-190-640,seg=20,z=640)),'ground')
    gl=rev([(33,908),(33,952),(52,952),(56,948),(56,931),(74,929),(74,914.2),(55.8,914.2),(55.8,874),(44,874),(44,908)],44)-union([cyl(4.2,80,seg=8,z=880).translate((66*math.cos(t),66*math.sin(t),0)) for t in np.radians(np.arange(12)*30+15)]); add('rod-gland',gl,'machined'); add('rod-seal',ring(43.8,32.3,876,890,36),'rubber'); add('rod-seal',ring(43.8,32.3,891,907,36),'teflon'); add('wiper-seal',rev([(32.1,966),(34,953),(32.3,952.2),(47,952.2),(47,958),(38,961)],36),'rubber')
    for k in range(12): t=math.radians(30*k+15); add('gland-screw',GS.translate((66*math.cos(t),66*math.sin(t),929.2)),'bolt')
    for k in range(0,12,2): p,q=[np.array([66*math.cos(math.radians(30*j+15)),66*math.sin(math.radians(30*j+15)),933]) for j in(k,k+1)]; e=(q-p)/np.linalg.norm(q-p); add('gland-lockwire',lockwire(p+e*6,q-e*6,.55),'stainless')
    for z,r,d in((112.4,42,-1),(L-139.5,46,1)): add('rod-end-nut',((extr(poly(6,r),24)^rev([(0,0),(r*.88,0),(r*1.0,4),(r*1.0,20),(r*.88,24),(0,24)],24))-cyl(23,60,seg=20,z=-10)).translate((0,0,z-(18 if d<0 else 0))) if False else ((extr(poly(6,r),20)^rev([(0,0),(r*.88,0),(r,4),(r,16),(r*.88,20),(0,20)],24))-cyl(22.6 if d<0 else 27,60,seg=20,z=-20)).translate((0,0,98-.2 if d<0 else L-134)),'bolt')
    add('lower-stud',cyl(22.5,56,seg=24,z=94),'machined')
    # saddle and manifold block
    xb=92; bl=box(96,156,330,8).translate((xb+48,0,500)); hol=[];
    for z in(388,612): add('manifold-saddle',(box(40,112,44,3).translate((72,0,z))-cyl(77.2,300,seg=48,z=z-150))-cyl(70.1,300,seg=48,z=z-150),'aluminium'); add('saddle-strap',(ring(80.5,77.2,z-13,z+13,48)-box(100,122,60).translate((78,0,z)))+box(14,8,26,1).translate((38,66,z))*1 if False else ring(80.4,77.3,z-13,z+13,48)-box(70,112.5,60).translate((78,0,z)),'stainless')
    bos=union([Y(cyl(20,8,17,20)).translate((xb+48,78,z)) for z in(400,460,600)]+[move(cyl(20,8,17,20),at((xb+48,-78,z),(0,-1,0))) for z in(400,540,600)]+[X(cyl(15,7,13,18)).translate((xb+96,y,z)) for y in(-55,55) for z in(360,640)]); rl=union([box(110,3,60,1).translate((xb+48,y,z)) for y in() for z in()] or [box(.1,.1,.1).translate((xb+48,0,500))]); add('servo-manifold',(bl+bos+rl)-union([Y(cyl(8,300,seg=12,z=-150)).translate((xb+48,0,z)) for z in(400,600)]+[cyl(9,300,seg=12,z=350).translate((xb+30,0,0))]),'cast')
    for z in(388,612):
        for y in(-66,66): add('manifold-bolt',move(bolt(10,40,'cap',10),at((xb+96.2,y,z),(1,0,0))),'bolt')
    for y in(76,):
        for z in(400,460,600): add('port-plug',move(union(extr(poly(6,10.5),8,z=2.5),cyl(14,2.6,seg=16)),at((xb+48,86,z),(0,1,0))),'bolt')
    for y in(-55,55):
        for z in(360,640): add('port-plug',move(union(extr(poly(6,7.5),6,z=2),cyl(10,2.2,seg=16)),at((xb+103,y,z),(1,0,0))),'bolt')
    # filter bowls hanging under the block
    for y in(-38,38):
        add('filter-bowl',rev([(0,0),(9,0),(9,9),(24,14),(31,26),(31,112),(35,114),(35,127),(27,127),(27,28),(0,22)],28).translate((xb+48,y,207.6)),'stainless'); add('filter-element',extr([(r*math.cos(t),r*math.sin(t)) for t,r in zip(np.linspace(0,2*PI,48,endpoint=False),[23,18]*24)],92,z=30).translate((xb+48,y,207.6)),'bronze'); add('filter-nut',move(extr(poly(6,13),10),T(xb+48,y,197.4)),'machined'); add('filter-lockwire',lockwire((xb+48,y+20,214+8),(xb+48,y+30,330),.6) if y>0 else lockwire((xb+48,y-20,222),(xb+48,y-30,330),.6),'stainless')
    # two servo valves on the outer face
    for z,kk in((560,0),(440,1)):
        x=xb+96.2; b=box(44,92,96,5).translate((x+22,0,z)); mo=box(30,64,70,8).translate((x+44+15,0,z)); ec=[move(cyl(15,12,13,20),at((x+22,s*46,z+d),(0,s,0))) for s in(1,-1) for d in(-22,22)]; add('servo-valve-body',b,'aluminium'); add('servo-valve-cover',mo+union([box(26,3,56,1).translate((x+59,y,z)) for y in(-34,34)]),'painted_grey')
        for q in ec: add('servo-valve-end-cap',q,'machined')
        for y in(-38,38):
            for d in(-40,40): add('servo-valve-screw',move(bolt(7,30,'cap',8),at((x+44.1,y,z+d),(1,0,0))),'bolt')
        for y in(-24,24):
            for d in(-27,27): add('servo-cover-screw',move(bolt(4.5,10,'pan',8),at((x+74.1,y,z+d),(1,0,0))),'bolt')
        M=at((x+59,(-1)**kk*33+(-1)**kk*3,z+0),(0,(-1)**kk,0),(0,0,1)); [add(n_,move(s_,M),mt) for n_,s_,mt in plug(15)]
        w0=(M@np.array([0,0,48,1]))[:3]; sg=(-1)**kk; o.extend([('actuator-'+n_,s_,mt) for n_,s_,mt in loom([w0,w0+[0,sg*22,0],w0+[-30,sg*34,120 if kk==0 else 200],(60,sg*118,820),(20,sg*118,860)] if False else [w0,w0+[0,sg*30,0],w0+[-10,sg*34,130 if kk==0 else 250],(92,sg*112,700+20*kk),(92,sg*112,790)],7,2.3,30,50,seed=3+kk)])
        jb=box(44,36,56,4).translate((92,sg*112,818.5)); add('junction-box',jb,'connector')
        for d in(-16,16): add('junction-screw',move(bolt(4,10,'pan',8),at((92+d,sg*130.1,834),(0,sg,0))),'bolt')
    # position transducer alongside, its rod tied to the main rod by an arm
    yT=114; add('transducer-housing',rev([(0,250),(16,250),(22,256),(22,300),(25,302),(25,322),(22,324),(22,800),(25,802),(25,830),(9,834),(9,820),(9,300),(0,300)],28).translate((0,yT,0)),'painted_white'); add('transducer-rod',cyl(8,L-150-380,seg=16,z=360).translate((0,yT,0)),'ground'); add('transducer-gland',ring(14,8.1,834.2,846,20).translate((0,yT,0)),'bronze')
    for z in(340,560,775): add('transducer-bracket',(box(46,58,20,3).translate((0,yT-9,z))-cyl(22.05,100,seg=28,z=z-50).translate((0,yT,0)))-cyl(77.1,100,seg=48,z=z-50),'aluminium'); [add('transducer-screw',move(bolt(6,30,'cap',8),at((x,yT+20.1,z),(0,1,0))),'bolt') for x in(-19,19)]
    za=L-172; add('transducer-arm',((cyl(48,26,seg=36,z=za)+extr(slab(40,110,14),16,z=za+5).translate((0,yT-46,0)))-cyl(32.05,100,seg=36,z=za-20))-cyl(8.1,60,seg=16,z=za-20).translate((0,yT,0))-box(3,60,60).translate((0,-50,za+10)),'aluminium'); add('arm-clamp-bolt',move(bolt(8,30,'hex',8),at((14,-41,za+13),(1,0,0))),'bolt')
    for d in(-1,1): add('transducer-rod-nut',move(nut(11),at((0,yT,za+(21.2 if d>0 else 4.8)),(0,0,d)))-cyl(8.05,60,seg=16,z=za-20).translate((0,yT,0))+move(ring(14,8.1,0,7,6),at((0,yT,za+(21.2 if d>0 else 4.8)),(0,0,d))),'bolt')
    M=at((0,yT+0,249.6),(0,0,-1),(0,1,0)); [add(n_,move(s_,M),mt) for n_,s_,mt in plug(13)]; w=(M@np.array([0,0,41,1]))[:3]; o.extend([('actuator-'+n_,s_,mt) for n_,s_,mt in loom([w,w+[0,0,-30],(62,138,190),(112,118,240),(112,112,330),(104,110,560),(92,112,770)],5,2.2,22,50,seed=9)])
    # hydraulic lines: stiff tubes on the -y side and short braided hoses
    def line(P,r,hs=False):
        P=[np.array(p,float) for p in P]
        for p,q in((P[0],P[1]),(P[-1],P[-2])):
            u=(q-p)/np.linalg.norm(q-p)
            for n_,s_,mt in bnut(r): add(n_,move(s_,at(p+u*r*3.0,-u)),mt)
            add('port-boss',move(extr(poly(6,r*2.1),r*.6),at(p-u*0,u)),'machined')
        if hs: [add(n_,s_,mt) for n_,s_,mt in hose([P[0]+(P[1]-P[0])/np.linalg.norm(P[1]-P[0])*r*4.4]+P[1:-1]+[P[-1]+(P[-2]-P[-1])/np.linalg.norm(P[-2]-P[-1])*r*4.4],r*1.25,r*5)]
        else: add('hydraulic-tube',pipe([P[0]+(P[1]-P[0])/np.linalg.norm(P[1]-P[0])*r*2.6]+P[1:-1]+[P[-1]+(P[-2]-P[-1])/np.linalg.norm(P[-2]-P[-1])*r*2.6],r,0,r*3.2),'stainless')
    line([(140,-86,600),(140,-150,600),(140,-150,878),(106,-55,878)],9) if False else line([(140,-86,600),(140,-146,600),(142,-146,878),(142,-55,878),(106,-55,878)],9)
    line([(140,-86,400),(140,-146,400),(142,-146,152),(142,-55,152),(106,-55,152)],9); line([(118,40,665.2),(118,40,740),(150,55,800),(150,55,878),(106,55,878)],8,True) if False else line([(140,-40,665.2),(140,-40,760),(190,-40,810),(190,20,1000),(120,60,1090),(60,64,1010),(60,64,914.4)],10,True)
    line([(160,45,665.2),(160,45,740),(236,45,800),(236,45,980),(160,20,1050),(76,0,1000),(76,0,914.4)],10,True)
    line([(140,-86,540),(140,-120,540),(180,-150,500),(180,-150,330),(120,-128,220),(30,-150,152),(30,-106,152)],8,True)
    # bypass valve and pressure switch on the block's head
    add('bypass-valve',rev([(0,0),(18,0),(20,3),(20,26),(15,30),(15,62),(12,66),(0,66)],24).translate((110,0,665.2)),'machined'); add('bypass-valve-hex',extr(poly(6,21),14,z=30).translate((110,0,665.2))-cyl(15.05,80,seg=24,z=660).translate((110,0,0)),'bolt')
    # lock bar on the engine side, with the red pin and its streamer
    zl=[880,L-150]; add('lock-bar',(box(10,60,zl[1]-zl[0]+20,2).translate((-114,0,(zl[0]+zl[1])/2))+union([box(22,7,zl[1]-zl[0]+16,1.5).translate((-122,y,(zl[0]+zl[1])/2)) for y in(-26.4,26.4)]))-union([X(cyl(17,60,seg=20,z=-150)).translate((0,0,z)) for z in np.arange(1010,L-190,72)]+[X(cyl(5.4,80,seg=10,z=-160)).translate((0,y,z)) for z in(872,898) for y in(-15,15)]),'aluminium')
    for z in(872,898): [add('lock-bar-bolt',move(bolt(10,28,'hex',10),at((-119.2,y,z),(-1,0,0))),'bolt') for y in(-15,15)]
    add('lock-bar-pad',box(12,50,48,1.5).translate((-102.8,0,886)),'aluminium') if False else None
    cl=(cyl(52,34,seg=36,z=L-172-44)+box(80,52,34,4).translate((-70,0,L-172-27)))-cyl(32.05,100,seg=36,z=L-260)-box(60,2.4,60).translate((60,0,L-199)); add('lock-clamp',cl-Y(cyl(6.6,200,seg=12,z=-100)).translate((-88,0,L-199)),'steel'); add('lock-pin',Y(union(cyl(6.4,96,seg=14,z=-42),cyl(12,6,seg=16,z=-46)))  .translate((-88,0,L-199)),'red'); add('lock-pin-ring',move(torus(15,1.7,24,6),T(-88,66,L-199)@R('y',90)),'stainless');
    s_=np.linspace(0,1,26); P=np.stack([-90-14*np.sin(s_*5)*s_,70+16*np.sin(s_*7),L-214-s_*300],1); add('lock-pin-flag',sweep(P,[(-19,-.7),(19,-.7),(19,.7),(-19,.7)],up=(1,0,0)),'red')
    for (p,d,u),sd in zip((((-97.9,40,152),(-1,0,0),(0,1,0)),((140,78.2,530),(0,1,0),(1,0,0)),((0,-98.1,880),(0,-1,0),(1,0,0))),(1,2,3)): [add(('actuator-' if n_=='data-plate' else '')+n_,move(s_,at(p,d,u)),mt) for n_,s_,mt in dataplate(64,34,seed=sd)]
    add('stencil-text',move(text('ACTUATOR',22,.5),at((97.95,0,852),(1,0,0),(0,1,0))),'stencil') if False else add('stencil-text',move(text('NO STEP',20,.5),at((-20,-98.0,166),(0,-1,0),(1,0,0))),'stencil'); add('stencil-text',move(text('LOCK',18,.5),at((-126,0,960),(-1,0,0),(0,0,1))) if False else move(text('SERVO',16,.5),at((188,0,346),(1,0,0),(0,1,0))),'stencil')
    for x,y,z in((92,112,791),(92,-112,791)): add('cable-boot',ring(13,7.6,-26,-2,18).translate((x,y,z))+ring(16,7.6,-4,-.8,18).translate((x,y,z)),'boot')
    return o,L
GS=bolt(8,26,'cap',8)
def actuators():
    o,L=actuator(); A=[]
    for k,s in enumerate((-1,1)): p,q=np.array(TRUNNION[k],float),np.array(ACT_TOP[k],float); A.append(at(p,q-p,(-1,s,0)))
    m.group(o,A)
    for a in A: # stand-in for the vehicle side: pin, washers and nut at the top eye
        F=a@T(0,0,L)@R('x',-90); put('upper-pin',cyl(22,108,seg=28,z=-50)+cyl(31,9,seg=28,z=-59)-cyl(8,300,seg=12,z=-150),'ground',F); put('trunnion-washer',ring(34,22.3,0,2.6,24),'stainless',[F@T(0,0,27.3),F@T(0,0,-29.9)]); put('upper-pin-spacer',ring(30,22.2,0,20,24),'machined',[F@T(0,0,30),F@T(0,0,-50)]); put('trunnion-nut',castle(30)-cyl(8,300,seg=12,z=-150),'bolt',F@T(0,0,50.2))
def gimbal_locks():
    zt=Z_PAD+26.4; za=Z_GIMBAL+41
    for a in(56.25,123.75,236.25,303.75):
        K=R('z',a); p=np.array([213,0,zt+23.]); q=np.array([186,0,za-4.]); u=(q-p)/np.linalg.norm(q-p); L=float(np.linalg.norm(q-p)); A=K@at(p,u,(0,1,0))
        put('lock-lug',(extr([(-17,0),(17,0),(12,26),(6,32),(-6,32),(-12,26)],9,z=-4.5,holes=[(0,23,5.2)]).transform(R('x',90)[:3,:4]))+box(46,30,6,1).translate((0,0,3)),'steel',K@T(213,0,zt)); put('lock-lug',(extr([(-16,8),(16,8),(12,-22),(6,-28),(-6,-28),(-12,-22)],9,z=-4.5,holes=[(0,-15,5.2)]).transform(R('x',90)[:3,:4])),'steel',K@T(186,0,za+11)); put('lock-strap',box(44,34,6,1).translate((-1,0,3))-cyl(166.2,30,seg=72,z=-10).translate((-172,0,0)),'steel',K@T(172,0,za+13)); put('lock-screw',bolt(8,12,'hex',8),'bolt',[K@T(213+x,y,zt+6) for x in(-17,17) for y in(-10,10)])
        put('lock-shackle',union([box(4,22,34,1).translate((x,0,8)) for x in(-7.2,7.2)]+[box(18.4,16,8,1).translate((0,0,27))]),'stainless',[A@R('z',90)@T(0,0,-1)@R('z',90),K@at(q,-u,(0,1,0))]); put('lock-shackle-pin',Y(cyl(5,30,seg=10,z=-15)),'bolt',[K@T(*p),K@T(*q)])
        put('lock-turnbuckle',(cyl(10,74,seg=16,z=76)^extr(poly(6,11),74,z=76))-box(40,9,46).translate((0,0,113)),'machined',A); put('lock-cable',cyl(3.4,L-60,seg=8,z=30),'braid',A); put('lock-cable-ferrule',cyl(6,22,seg=12)-cyl(3.5,60,seg=8,z=-20),'copper',[A@T(0,0,42),A@T(0,0,L-72)])
gimbal(); gimbal_locks(); outriggers(); pump_supports(); actuators(); flush(); m.save()
