import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; from kit import _ADD
from scipy.interpolate import PchipInterpolator
m=Mod('dome',cut='y:0')
# main form after the published section (cad/f1.py lox_dome, injector, baffles). Everything marked assumed is ours, to fill the look.
ZJ=Z_DOME; B=ZJ+1; RIM=ZJ+25.4; RC=14.1*I; AC=2.6*I; AO=AC+.45*I; ZC=ZJ+4.75*I; ZI=Z_FACE; RB=538.5; N=64; ST=360/N; S=144; H=15; Rz=lambda a: R('z',a)
TOR=lambda a,n=40: torus(RC,a,S,n).translate((0,0,ZC))
AND=lambda L: Manifold.batch_boolean(L,_ADD) if len(L)>1 else L[0]
C2=lambda polys: CrossSection([np.array(p,float) for p in polys])
circ=lambda r,n: [(r*math.cos(t),r*math.sin(t)) for t in np.arange(n)*2*PI/n]
def frm(a,p,n,up=(0,0,1)):  # frame at (r,z)=p on angle a, +z along (nr,nz)
    t=math.radians(a); return at((p[0]*math.cos(t),p[0]*math.sin(t),p[1]),(n[0]*math.cos(t),n[0]*math.sin(t),n[1]),up)
def onring(a,e,h=0): c,s=math.cos(math.radians(e)),math.sin(math.radians(e)); return frm(a,(RC+(AO+h)*c,ZC+(AO+h)*s),(c,s),(0,0,1) if e<70 else (-math.cos(math.radians(a)),-math.sin(math.radians(a)),0))
def oncone(a,r=478,h=0): z=1118+(500-r)*.3; return frm(a,(r+.287*h,z+.958*h),(.287,.958),(math.cos(math.radians(a)),math.sin(math.radians(a)),0))
def loc(M,*p): return (M@np.array([*p,1.0]))[:3]
# ---------------------------------------------------------------- where the ports go (assumed positions). ribs stand at 2.8+11.25k, bays between them
bay=lambda k: 8.4375+11.25*k
SENS=[(305,8),(315,8),(14,8),(36,8),(143,8),(186,8),(217,8)]; BLANK=[(354,10),(26,12),(198,10),(156,10),(228,10)]; PLATE=[(325.5,4),(172,4)]
CORE=[(a,78) for a in (8,52,130,170,190,230,310)]; FAN=[(334,45),(342,45),(350,45),(358,45)]
TAP_A0=[('c',bay(15)),('c',bay(14)),('c',bay(13))]; TAP_A1=[('c',bay(3)),('c',bay(2)),('c',bay(1))]; TAP_B0=[('c',bay(4)),('t',46),('t',56)]; TAP_B1=[('c',bay(12)),('t',149),('c',bay(11))]
CAPS=[bay(k) for k in(0,16,18,19,26,28,30)]; DRAIN=[bay(17),bay(20)]; NECK=[(sy,sz) for sy in(-1,1) for sz in(-1,1)]
fr=lambda q,h=0: oncone(q[1],h=h) if q[0]=='c' else onring(q[1],24,h)
TAPQ=TAP_A0+TAP_A1+TAP_B0+TAP_B1; TAPS=[fr(q,H) for q in TAPQ]; FANP=[onring(a,e,H) for a,e in FAN]; q4=[(x,y) for x in(-22,22) for y in(-22,22)]
# ---------------------------------------------------------------- dome body: one casting, thick web, ring channel, slanted holes, ribs, flutes, bosses
f=np.linspace(0,1,22); under=[(.7*I+(17.6-.7)*I*q,max(B,ZJ+76.2*math.sin(PI*min(q/.94,1)**.85))) for q in f]
prof=[(0,B),(17.78,B)]+under[1:-1]+[(447,B),(R_FLANGE,B),(R_FLANGE,RIM-2.5),(556.3,RIM),(551,RIM),(546,1092),(500,1118),(440,1136),(425,ZC),(RC,ZC),(327.7,1211),(273.5,1211),(273.5,1204),(221,1204),(221,1213.4),(0,1213.4)]
body=rev(prof,S)+TOR(AO)
ribp=rev([(549,RIM-2),(546,1097),(505,1126),(470,1150),(449,1185),(440,1200),(400,1190),(420,1110),(520,1078)],S)+(TOR(AO+5.5)^ring(520,312,1140,1300,S))
body=body+(ribp^AND([box(320,11,220,3).translate((430,0,1170)).rotate((0,0,2.8125+11.25*k)) for k in range(32)]))
body=body+rev([(RC+AO-2,ZC-1.6),(RC+AO+1.3,ZC-1),(RC+AO+1.3,ZC+1),(RC+AO-2,ZC+1.6)],S)      # parting line of the casting
Y=[332,385,440,500,560,625,690]; gx=PchipInterpolator(Y,[134,131,126,115,98,72,42]); gz=PchipInterpolator(Y,[ZC,1183,1200,1224,1245,1259,Z_LOX]); gr=PchipInterpolator(Y,[76,76,77,78,80,84,92])
def leg(sx,sy,dr): y=np.linspace(690,332,20); return sweep(np.stack([sx*gx(y),sy*y,gz(y)],1),circ(1,40),gr(y)-dr)
def yoke(sy,dr,y1=761):      # where the two legs meet the flange
    c=lambda x,y,r: [(x+u,sy*y,Z_LOX+v) for u,v in circ(r,48)]; return Manifold.hull_points(np.array(c(0,y1,119-dr)+c(0,735,119-dr)+c(42,689,92-dr)+c(-42,689,92-dr)))
def bosses():
    b=cyl(27,H+22,22,24,z=-22); o=[move(b,M) for M in [onring(a,e) for a,e in SENS+FAN]+[oncone(a) for a in CAPS+DRAIN]+[fr(q) for q in TAPQ]]
    o+=[move(box(64,64,H+22,4).translate((0,0,(H-22)/2)),onring(a,e)) for a,e in BLANK]+[move(box(52,84,26,3).translate((0,0,-5)),onring(a,e)) for a,e in PLATE]+[move(cyl(31,26,27,28,z=-20),onring(a,e)) for a,e in CORE]
    return o+[move(cyl(26,30,22,24,z=-18),at((0,sy*722,Z_LOX+sz*114),(0,0,sz))) for sy,sz in NECK]
legs=[(sx,sy) for sx in(-1,1) for sy in(-1,1)]; y=np.linspace(690,420,14); ridge=[sweep(np.stack([sx*(gx(y)+gr(y)*.999),sy*y,gz(y)],1),[(2,0),(0,1.4),(-2,0),(0,-1.4)]) for sx,sy in legs]
CP=[(364,40),(338,31),(312,22)]; CZ=1258; PORT=[T(*polar(r,c+s*a,CZ)) for r,a in CP for c in(0,180) for s in(-1,1)]      # crown pipes: radius, half span; ports (assumed)
def lf(sx,sy,w,ph,h=0,along=0):      # frame on the skin of an inlet leg: +z out of the skin, +x toward the dome; ph = degrees from the top toward the outer side
    P=np.array([sx*float(gx(w)),sy*w,float(gz(w))]); d=-np.array([sx*float(gx(w,1)),sy,float(gz(w,1))]); d/=np.linalg.norm(d); u=V(0,0,1)-d*d[2]; u/=np.linalg.norm(u); o=np.cross(u,d); o*=np.sign(o[0]*sx); n=math.cos(math.radians(ph))*u+math.sin(math.radians(ph))*o; return at(P+n*(float(gr(w))+h)+d*along,n,d)
LT=[(sx,sy,lf(sx,sy,640.,62,10)) for sx in(-1,1) for sy in(-1,1)]
body=AND([body]+[move(cyl(29,40,25.5,24,z=-40),M) for M in PORT]+[move(cyl(24,24,20,24,z=-24),M) for _,_,M in LT]+[leg(sx,sy,0) for sx,sy in legs]+[yoke(s,0) for s in(-1,1)]+ridge+bosses())
cut=[TOR(AC,36)]+[move(cyl(9.5,60,seg=16,z=-50),M) for M in PORT]+[move(cyl(2.6,16,seg=8,z=-14),M@T(18.6*math.cos(j*PI/3),18.6*math.sin(j*PI/3),0)) for M in PORT for j in range(6)]+[move(cyl(9.05,40,seg=16,z=-30),M) for _,_,M in LT]+[box(32,15,10).translate((sx*182.5,0,1215)) for sx in(-1,1)]+[leg(sx,sy,13.5) for sx,sy in legs]+[yoke(s,14,770) for s in(-1,1)]
for k in range(28): p,q=V(RC-7.6,0,ZC-30.5),V(269.2 if k%2==0 else 345.4,0,ZJ+30.5); cut.append(move(cyl(21.6,np.linalg.norm(q-p),seg=24),Rz(360/28*k)@at(p,q-p)))
cut+=[move(cyl(21.5,60,25,20),T(*polar(RB+1,k*ST,RIM))) for k in range(N)]+[cyl(8.6,60,seg=12,z=B-10).translate(tuple(polar(RB,k*ST,0))) for k in range(N)]
ih=lambda z,h: [cyl(13.05,h,seg=16,z=z).translate(tuple(polar(246.4,k*22.5,0))) for k in range(16)]; cut+=ih(1158,48)
neckM=[at((0,sy*722,Z_LOX+sz*126),(0,0,sz)) for sy,sz in NECK]; seat=[onring(a,e,H) for a,e in SENS]+[oncone(a,h=H) for a in CAPS+DRAIN]+TAPS+FANP+neckM; blM=[onring(a,e,H) for a,e in BLANK]
cut+=[move(cyl(9.05,44,seg=16,z=-30),M) for M in seat]+[move(cyl(20.05,30,seg=24,z=-12),onring(a,e,6)) for a,e in CORE]+[move(cyl(17,60,seg=20,z=-34),M) for M in blM]+[move(cyl(4.2,30,seg=10,z=-10),M@T(x,y,0)) for M in blM for x,y in q4]
cut+=[ring(456,449,B-1,B+4,S),ring(511,504,B-1,B+4,S)]
m.add('dome-body',body-AND(cut),'cast',job='closes the chamber top, spreads the flow from two inlets round a ring channel')
sr=rev([(222,1204.05),(272.5,1204.05),(272.5,1213),(271.4,Z_PAD),(223,Z_PAD),(222,1213)],S)-ring(236.5,234.5,Z_PAD-1,Z_PAD+1,S)-AND(ih(1190,40))
m.add('gimbal-seat-ring',sr,'machined'); m.add('gimbal-threaded-insert',rev([(10.15,0),(13,0),(13,54),(12.6,55),(10.9,55)]+[(10.15+.8*(j%2),54-j*3) for j in range(17)],16),'stainless',around(16,246.4,Z_PAD-55.2))
# inlet flanges: joint with the oxygen valve
F=[at((0,s*777.9,Z_LOX),(0,-s,0),(1,0,0)) for s in(-1,1)]; m.add('inlet-flange',flange(167.6,105,24.9,20,148.6,14)-ring(119.2,90,16,40,64)-ring(131,126,-1,2.4,64),'machined',F)
m.add('inlet-seal-ring',ring(130.8,126.2,.4,2.4,64),'teflon',F); m.add('inlet-flange-weld',bead([(u,v,26.5) for u,v in circ(121,72)],4.5,True),'braze',F)
m.add('yoke-girth-weld',bead([((42 if math.cos(t)>0 else -42)+94*math.cos(t),697,Z_LOX+94*math.sin(t)) for t in np.linspace(0,2*PI,72,endpoint=False)+.01],5,True),'braze',[np.eye(4),Rz(180)])
for sx in(-1,1):
    for w in (584,452): w=float(w); M=at((sx*gx(w),w,gz(w)),(sx*gx(w,1),1,gz(w,1))); m.add('leg-girth-weld',bead([loc(M,u,v,0) for u,v in circ(float(gr(w))+.8,60)],5,True),'braze',[np.eye(4),Rz(180)])
# ---------------------------------------------------------------- injector: steel plate, 31 copper rings (two of them carry the circular blades), 13 fields
RINGS=[(.957,'f',18,.199),(1.558,'o',18,.242),(2.123,'f',18,.281),(2.623,'o',18,.209),
 (3.86,'o',24,.209),(4.40,'f',40,.281),(4.93,'o',48,.242),(5.49,'f',48,.281),(6.05,'o',64,.242),(6.61,'f',64,.281),(7.17,'o',72,.242),(7.73,'f',72,.281),(8.29,'o',88,.242),(8.85,'f',88,.281),(9.42,'o',72,.209),
 (11.72,'o',80,.209),(12.21,'f',112,.281),(12.77,'o',128,.242),(13.33,'f',128,.281),(13.89,'o',144,.242),(14.45,'f',144,.281),(15.01,'o',144,.242),(15.51,'f',144,.281),(16.07,'o',160,.242),(16.63,'f',160,.281),(17.19,'o',176,.242),(17.75,'f',176,.281),(18.31,'o',192,.209),(18.87,'f',192,.228)]
B1,B2=3.24*I,10.57*I; W1,W2=.32*I,.55*I; HW=5.7; ZS=ZI+.31*I; ZG=ZI+.87*I; ZM=ZI+1.95*I; TB=.6*I; RI=R_FACE-1; FT=Z_FLANGE+2; IT=ZJ-1
plate=rev([(0,ZI+.8),(RI,ZI+.8),(RI,FT),(R_FLANGE-2,FT),(R_FLANGE,FT+2),(R_FLANGE,IT-2),(R_FLANGE-2,IT),(447,IT),(441.9,1050),(436.9,1046.5),(0,1046.5)],S); cut=[]
for q,_,_,_ in RINGS: q*=I; cut+=[ring(q+HW+.05,q-HW-.05,ZI-2,ZS,96),ring(q+3,q-3,ZS-.5,ZG,96)]
cut+=[ring(b+w+.05,b-w-.05,ZI-2,ZS+6,96) for b,w in((B1,W1),(B2,W2))]
for k in range(32):      # radial passages, stepped; every second and fourth goes further in (last two steps assumed)
    M=Rz(k*11.25)@at((0,0,ZM),(1,0,0)); c=[cyl(18.5,RI+5-363,seg=20,z=363),cyl(12.7,175,seg=16,z=190)]
    if k%2==0: c.append(cyl(9.4,90,seg=14,z=107))
    if k%4==0: c.append(cyl(9.4,70,seg=14,z=40))
    cut+=[move(x,M) for x in c]
fd=lambda q: (32,18.5) if q>=363 else (32,12.7) if q>=190 else (16,9.4) if q>=107 else (8,9.4); slots=[]
for q,kd,_,_ in RINGS:
    q*=I; n,br_=fd(q)
    if q<2*I: continue
    if kd=='f': cut+=[box(6,min(33,2*br_*.85),ZM-ZG+2).translate((q,0,(ZG+ZM)/2-1)).rotate((0,0,360/n*k)) for k in range(n)]
    elif q<17*I:
        w=math.degrees(math.asin(min((br_+3)/q,.9))); full=360/n
        for k in range(n): t=np.radians(np.linspace(k*full+w,(k+1)*full-w,max(3,int((full-2*w)/4)))); slots.append([((q+2.7)*math.cos(x),(q+2.7)*math.sin(x)) for x in t]+[((q-2.7)*math.cos(x),(q-2.7)*math.sin(x)) for x in t[::-1]])
cut.append(C2(slots).extrude(IT-ZG+3).translate((0,0,ZG-1)))
cut+=[cyl(8.6,60,seg=12,z=FT-10).translate(tuple(polar(RB,k*ST,0))) for k in range(N)]+[ring(RI+3,RI-3.6,1023.4,1027.4,S),ring(RI+3,RI-3.6,972,976,S)]
m.add('injector-plate',plate-AND(cut),'steel',job='holds the copper rings; radial passages feed every other ring')
m.add('injector-rim-seal',ring(RI,RI-3.5,0,3.8,S),'teflon',[T(0,0,1023.5),T(0,0,972.1)])
def orif(q,n):      # hole angles: in pairs, shared out over the fields so that no hole lies under a blade
    if q<B1: return [360/(n/2)*(j+.5)+s*360/n*.42 for j in range(n//2) for s in(-1,1)]
    c,a0=(4,45) if q<B2 else (8,22.5); g=math.degrees((TB/2+8)/q); w=360/c-2*g; h=n//c//2; return [a0+360/c*i+g+w*(j+.5)/h+s*w/h*.21 for i in range(c) for j in range(h) for s in(-1,1)]
for q,kd,n,d in RINGS:
    q*=I; r=d*I/2; seg=int(np.clip(q/3,36,120)); c=CrossSection.circle(q+HW,seg)-CrossSection.circle(q-HW,seg)-C2([[(q*math.cos(math.radians(a))+u,q*math.sin(math.radians(a))+v) for u,v in circ(r,8)] for a in orif(q,n)])
    m.add('copper-ring-fuel' if kd=='f' else 'copper-ring-oxygen',c.extrude(ZS-ZI-.02).translate((0,0,ZI)),'copper')
m.add('face-centre-plug',rev([(0,ZI-1),(9,ZI-1),(11,ZI+.8),(11,ZI+3),(0,ZI+3)],20)-box(12,3,3).translate((0,0,ZI-1)),'machined')
# blades: hollow, rounded tips, small holes (hole rows and hollows assumed)
zb=861.
def blade_ring(rc,w):
    s=rev([(rc-w,zb+4),(rc-w+4,zb),(rc+w-4,zb),(rc+w,zb+4),(rc+w,ZS+5.9),(rc-w,ZS+5.9)],96)-rev([(rc-w*.42,zb+14),(rc+w*.42,zb+14),(rc+w*.42,ZI-14),(rc-w*.42,ZI-14)],96)
    n=int(rc*2*PI/22); return s-AND([cyl(2.0,20,seg=6,z=zb-2).translate(tuple(polar(rc,360/n*k,0))) for k in range(n)])
m.add('baffle-circular-inner',blade_ring(B1,W1),'copper'); m.add('baffle-circular-outer',blade_ring(B2,W2),'copper')
def blade(ra,rb):
    L=rb-ra; b=extr([(-TB/2,zb+4),(-TB/2+4,zb),(TB/2-4,zb),(TB/2,zb+4),(TB/2,ZI-.05),(-TB/2,ZI-.05)],L).rotate((90,0,90)).translate((ra,0,0)); n=int(L/16)
    c=[cyl(2.0,18,seg=6,z=zb-2).translate((ra+L*(k+.5)/n,0,0)) for k in range(n)]+[move(cyl(4,L-24,seg=10),at((ra+12,0,z),(1,0,0))) for z in(zb+16,zb+44,zb+70)]+[move(cyl(1.6,TB+4,seg=6,z=-TB/2-2),at((ra+L*(k+.5)/(n//2),0,zb+44),(0,1,0))) for k in range(n//2)]; return b-AND(c)
A4=[Rz(45+90*k) for k in range(4)]; A8=[Rz(22.5+45*k) for k in range(8)]; m.add('baffle-radial-inner',blade(B1+W1,B2-W2),'copper',A4); m.add('baffle-radial-outer',blade(B2+W2,R_FACE-7.6),'copper',A8)
rootf=lambda ra,rb,s: extr([(0,0),(0,-6),(s*2.2,-2.2),(s*6,0)],rb-ra).rotate((90,0,90)).translate((ra,s*TB/2,ZI-.05)); vf=lambda s: extr([(0,0),(5,0),(1.8,s*1.8),(0,s*5)],ZI-zb-6).translate((0,s*TB/2,zb+5))
for s in(-1,1):
    m.add('blade-root-braze',rootf(B1+W1,B2-W2,s),'braze',A4); m.add('blade-root-braze',rootf(B2+W2,R_FACE-7.6,s),'braze',A8)
    m.add('blade-end-braze',vf(s).translate((B1+W1-.3,0,0)),'braze',A4); m.add('blade-end-braze',vf(s).translate((B2+W2-.4,0,0)),'braze',A8); m.add('blade-end-braze',vf(s).mirror((1,0,0)).translate((B2-W2+.2,0,0)),'braze',A4)
    for rc,w in((B1,W1),(B2,W2)): r0=rc+s*w; m.add('ring-root-braze',rev([(r0,ZI-6),(r0+s*2.2,ZI-2.2),(r0+s*6,ZI),(r0,ZI)],96),'braze')
# ---------------------------------------------------------------- the rim: gaskets, seals, 64 studs
def hexn(af,h,z=0,c=.12): r=af/math.sqrt(3); return extr(poly(6,r),h,z=z)^rev([(0,z),(r*(1-c*.5),z),(r*1.01,z+h*c),(r*1.01,z+h*(1-c)),(r*(1-c*.5),z+h),(0,z+h)],24)
holes=AND([cyl(8.7,10,seg=12,z=-5).translate(tuple(polar(RB,k*ST,0))) for k in range(N)])
m.add('dome-gasket',ring(557,448,0,2,S)-holes-ring(456,449,-1,3,S)-ring(511,504,-1,3,S),'copper',T(0,0,ZJ-1)); m.add('chamber-gasket',ring(557,497,0,2,S)-holes,'stainless',T(0,0,Z_FLANGE))
m.add('dome-seal-ring-inner',torus(452.5,2.8,S,10),'teflon',T(0,0,ZJ+1.9)); m.add('dome-seal-ring-outer',torus(507.5,2.8,S,10),'teflon',T(0,0,ZJ+1.9))
LB=sorted({round(a/ST) for a in [u['a'] for q in ('lines','wiring') for u in LANES[q]['uprights']]}|{24,58,62,2,6}); at_=lambda K,z: [Rz(k*ST)@T(RB,0,z) for k in K]
m.add('rim-stud',stud(16,104)+cyl(5,107,seg=6),'bolt',at_(range(N),1000)); m.add('rim-washer',rev([(8.6,0),(20.4,0),(20.4,1.6),(19.8,2.24),(8.6,2.24)],24),'bolt',at_(range(N),RIM)); m.add('rim-nut',hexn(33,15)+cyl(18.5,3,seg=24)-cyl(7.9,40,seg=12,z=-2),'bolt',at_([k for k in range(N) if k not in LB],RIM+2.24)+at_(LB,RIM+5.24))
m.add('rim-lockwire',lockwire(polar(556.6,0,0),polar(556.6,ST,0)),'stainless',[Rz(k*ST)@T(0,0,RIM+10) for k in range(0,N,2)])
m.add('rim-dowel-pin',cyl(4,40,seg=12)-cyl(1.5,3,seg=8,z=38),'ground',[Rz(ST*(k+.5))@T(553.6,0,RIM-37) for k in (4,20,36,52)])
# ---------------------------------------------------------------- brackets at the lanes, bundles of three small tubes and a loom round the rim (assumed runs)
RT=581; ZT=[1059,1043,1027]; LR,LZ=616,RIM+2.24-1.45; LA=(118,422); near=lambda a: min((a,a+360),key=lambda q: abs(q-284))
br=extr(slab(54,37,18),3).translate((546.5,0,0))+box(3,28,82,1).translate((569.5,0,-38.5))+extr([(568,-14),(568,14),(606,9),(606,-9)],3)
br=br-cyl(8.4,10,seg=14,z=-3).translate((RB,0,0))-cyl(2.7,10,seg=10,z=-3).translate((598.85,0,0))-AND([move(cyl(3.1,20,seg=10,z=-10),at((569.5,0,z-RIM-2.24),(1,0,0))) for z in(1013.2,1072.8)])
m.add('rim-line-bracket',br,'aluminium',[Rz(k*ST)@T(0,0,RIM+2.24) for k in LB])
G=[Rz(k*ST)@T(RT,0,1043)@at((0,0,0),(0,1,0),(0,0,1)) for k in LB]
for n,s,mt in comb([5,5,5],16): m.add('line-'+n,s.translate((0,-3,0)) if 'nut' in n else s,mt,G)
def arcpts(a0,a1,r,z): s=1 if a1>a0 else -1; n=max(2,int((abs(a1-a0)-10)/1.5)); return [polar(r,a0,z)]+[polar(r,a,z) for a in np.linspace(a0+5*s,a1-5*s,n)]+[polar(r,a1,z)]
def tapway(M,drop): return [loc(M,0,0,16.2),loc(M,0,0,52),polar(RT,drop,1138)]
def run(A0,A1,d0,d1):
    for i in range(3): m.add('rim-control-tube',sweep(bend(tapway(fr(A0[i],H),d0[i])+arcpts(d0[i],d1[i],RT,ZT[i])+tapway(fr(A1[i],H),d1[i])[::-1],20,15),circ(5,10)),'stainless')
run(TAP_A0,TAP_A1,(175,171,167.5),(398,402,406)); run(TAP_B0,TAP_B1,(61.5,57.5,53),(159.6,162,164.5))
# port hardware, local origin on the boss face
hexb=hexn
skt=cyl(9,14,seg=16,z=-14); m.add('boss-seat',ring(21,9.1,0,1.2,24),'machined',seat)
m.add('tap-adapter',hexb(24,9,2.6)+skt+cyl(12,1.4,seg=20,z=1.2),'stainless',TAPS+FANP); BN=T(0,0,26.2)@R('x',180); m.group(bnut(5),[M@BN for M in TAPS+FANP],'tap-')
capM=[oncone(a,h=H) for a in CAPS]+[M for M in neckM if M[2,2]>0]; drM=[oncone(a,h=H) for a in DRAIN]+[M for M in neckM if M[2,2]<0]
m.add('port-cap-gasket',ring(17,9.2,1.2,2.6,20),'copper',capM); m.add('port-cap',hexb(30,13,2.6)+cyl(12,5,8,16,z=15.6)+skt,'stainless',capM)
m.add('cap-tether',pipe([(15,2,12),(24,4,16),(27,14,8),(19,17,1.4)],.8,r=6),'stainless',capM); m.add('tether-screw',bolt(4,5,'pan',8),'bolt',[M@T(18.4,17.6,2.) for M in capM])
m.add('drain-plug',hexb(22,16,2.6)+cyl(15,1.4,seg=20,z=1.2)+skt-cyl(1,40,seg=6,z=-20).rotate((90,0,0)).translate((0,0,14)),'bolt',drM); m.add('drain-plug-lockwire',lockwire((11,0,13),(24,6,-6)),'stainless',drM)
# sensors with plugs and cables
senM=[onring(a,e,H) for a,e in SENS]; m.add('sensor-body',hexb(26,10,1.2)+cyl(11,16,seg=20,z=11)+ring(12.4,10,17,20,20)+skt+cyl(8,6,seg=16,z=24),'stainless',senM); m.group(plug(9.5),[M@T(0,0,29) for M in senM],'sensor-')
for (a,e),M in zip(SENS,senM):
    q=near(a); d=-9 if q>284 else 9; m.add('sensor-cable',sweep(bend([loc(M,0,0,58.6),loc(M,0,0,84),polar(LR+4,q+d*.35,1130),polar(LR,q+d*.8,LZ+9.5),polar(LR,q+d*1.8,LZ+9)],26,14),circ(2.9,8)),'cable')
    m.add('cable-boot',cyl(6,20,4.2,14)-cyl(2.95,60,seg=8,z=-5),'red',M@T(0,0,59.8)); m.add('cable-tie',ring(12.4,10.4,-2.4,2.4,16).translate((4.4,0,0)),'tape',at(polar(LR,q+d*1.6,LZ),polar(1,q+d*1.6+90,0),(0,0,1)))
m.group([('rim-loom-'+n,s,mt) for n,s,mt in loom([polar(LR,a,LZ) for a in np.arange(LA[0],LA[1]+.1,1.5)],7,2.0,tie=95)])
C=[Rz(k*ST)@T(LR,0,LZ)@at((0,0,0),(0,1,0),(-1,0,0)) for k in LB if LA[0]<near(k*ST)<LA[1]]; m.group([(n,s.translate((0,3,0)) if 'screw' in n else s,mt) for n,s,mt in pclamp(6.4,d=5)],C,'loom-')
# flanged blank ports
m.add('blank-port-gasket',extr(slab(60,60,8),1.6,[(0,0,17)]+[(x,y,4.6) for x,y in q4]),'teflon',blM); m.add('blank-port-cover',extr(slab(60,60,8),8,[(x,y,4.4) for x,y in q4],z=1.6)+cyl(17,5,13,24,z=9.6)+cyl(16.8,14,seg=24,z=-12),'machined',blM)
m.add('blank-port-bolt',bolt(8,16),'bolt',[M@T(x,y,10.8) for M in blM for x,y in q4]); m.add('blank-port-washer',washer(8),'bolt',[M@T(x,y,9.65) for M in blM for x,y in q4]); m.add('blank-port-lockwire',lockwire((-22,29,15),(22,29,15)),'stainless',[M@R('z',r) for M in blM for r in(0,180)])
# core plugs on the crown
crM=[onring(a,e,6) for a,e in CORE]; m.add('core-plug',cyl(20,11,seg=24,z=-11)+cyl(24,4,22.5,24)-extr(poly(6,8),10,z=-3),'machined',crM); m.add('core-plug-lockwire',lockwire((21,0,3.2),(33,8,-8)),'stainless',crM)
m.group(dataplate(74,44),[onring(a,e,8)@R('z',90) for a,e in PLATE])
# fan of four thin tubes from a small block on the skirt (assumed)
bf=oncone(bay(29),484,2); m.add('fan-block',box(34,78,24,2.5).translate((0,0,12)),'aluminium',bf); m.add('fan-block-screw',bolt(6,26,'cap'),'bolt',[bf@T(x,y,24) for x in(-12,12) for y in(-33,33)])
yy=[-26,-8.7,8.7,26]; m.group(bnut(5),[bf@T(-2,y,38.6)@R('x',180) for y in yy],'fan-')
for w,M in zip(yy,FANP): m.add('fan-tube',sweep(bend([loc(bf,-2,w,28.7),loc(bf,-2,w,58),loc(M,0,0,48),loc(M,0,0,16.2)],24,12),circ(5,10)),'stainless')
# three matched pipes over the crown on each side, one of them braided, with saddles (assumed)
m.add('crown-pipe-gasket',ring(24.5,9.6,0,1.5,24),'copper',PORT); m.add('crown-pipe-flange',flange(24.5,9.7,7,6,18.6,6.4,1)+ring(13,9.7,6.9,13,20),'stainless',[M@T(0,0,1.5) for M in PORT])
hx6=[M@R('z',60*j)@T(18.6,0,8.5) for M in PORT for j in range(6)]; m.add('crown-pipe-bolt',bolt(5,16,seg=8).translate((0,0,.75)),'bolt',hx6); m.add('crown-pipe-washer',washer(5,.75),'bolt',hx6)
PZ=1298
for r,a in CP: ar=[polar(r,q,PZ) for q in np.linspace(-a+5,a-5,int(2*a/1.5))]; m.add('crown-pipe',pipe([polar(r,-a,CZ+3)]+[polar(r,-a,PZ)]+ar+[polar(r,a,PZ),polar(r,a,CZ+3)],9.5,7.9,26),'stainless',[np.eye(4),Rz(180)])
sl=[(n,s,mt) for n,s,mt in hose([polar(338,q,PZ) for q in np.arange(-6.5,12.1,1.2)],13)]; m.group(sl,[np.eye(4),Rz(180)],'crown-')
K=[Rz(a)@T(338,0,PZ)@at((0,0,0),(0,1,0),(1,0,0)) for a in (14.0625,351.5625,194.0625,171.5625)]
for n,s,mt in comb([9.5]*3,26,16): m.add('crown-'+n,s.mirror((0,1,0)).translate((0,4 if 'nut' in n else 0,0)),mt,K)
sad=box(104,24,4,1).translate((338,0,PZ-16.5))+(box(88,9,64).translate((338,0,PZ-49))-TOR(AO+5.6)-ring(700,0,1100,CZ-36)); sad=sad-AND([cyl(3.1,20,seg=10,z=PZ-26).translate((338+x,0,0)) for x in(-44.3,44.3)]); m.add('crown-pipe-saddle',max(sad.decompose(),key=lambda q:q.volume()),'aluminium',[Rz(a) for a in (14.0625,351.5625,194.0625,171.5625)])
m.add('passage-liner',ring(18.45,16.4,0,24,20),'stainless',[Rz(11.25*k)@at((RI-24.5,0,ZM),(1,0,0)) for k in range(32)])
# a pressure pick-up on each inlet leg: tap, tube, transducer in straps, cable to the rim loom (assumed)
tap=[M for _,_,M in LT]; m.add('boss-seat',ring(19.5,9.1,0,1.2,24),'machined',tap); m.add('tap-adapter',hexb(24,9,2.6)+skt+cyl(12,1.4,seg=20,z=1.2),'stainless',tap); m.group(bnut(5),[M@BN for M in tap],'tap-')
for sx,sy,M in LT:
    X=lf(sx,sy,505.,62,26); A=X@at((0,0,0),(1,0,0),(0,0,1)); p=[loc(M,0,0,16.2),loc(M,0,0,42),loc(lf(sx,sy,585.,62,40),0,0,0),loc(A,0,0,-62),loc(A,0,0,-41)]
    m.add('leg-tap-tube',sweep(bend(p,22,14),circ(5,10)),'stainless'); m.group(bnut(5),A@T(0,0,-41),'transducer-')
    m.add('transducer-body',rev([(0,-26),(9,-26),(9,-22),(14,-19),(14,22),(11,25),(11,28),(0,28)],20)+hexb(21,5,-26.4),'painted_grey',A); m.group(plug(9),A@T(0,0,28.2),'transducer-')
    st=ring(16,14.05,-5,5,24)+AND([box(1.95,14,10).translate((-1.,s*22.3,0)) for s in(-1,1)])-AND([move(cyl(2.6,12,seg=8,z=-6),at((-1,s*24,0),(1,0,0))) for s in(-1,1)])
    pad=(box(22,58,10).translate((-13.2,0,0))-cyl(14.05,40,seg=24,z=-20)); BA=[A@T(0,0,z) for z in(-11,14)]
    m.add('transducer-strap',st,'stainless',BA); m.add('transducer-saddle',pad,'aluminium',BA); m.add('transducer-screw',bolt(5,14,'pan',8),'bolt',[b@at((0,s*24,0),(1,0,0)) for b in BA for s in(-1,1)])
    e=loc(A,0,0,57.2); f_=loc(A,0,0,82); a=near(math.degrees(math.atan2(f_[1],f_[0]))%360); d=-9 if a>284 else 9
    m.add('sensor-cable',sweep(bend([e,f_,polar(LR+4,a+d*.5,1125),polar(LR,a+d,LZ+9.5),polar(LR,a+d*1.9,LZ+9)],26,14),circ(2.9,8)),'cable'); m.add('cable-boot',cyl(6,20,4.2,14)-cyl(2.95,60,seg=8,z=-5),'red',A@T(0,0,57.6))
    m.add('cable-tie',ring(12.4,10.4,-2.4,2.4,16).translate((4.4,0,0)),'tape',at(polar(LR,a+d*1.7,LZ),polar(1,a+d*1.7+90,0),(0,0,1)))
m.save()
