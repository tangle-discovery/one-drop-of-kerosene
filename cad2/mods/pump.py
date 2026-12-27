"""Turbopump, pump end: oxygen pump over fuel pump on one shaft, axis (PX,0), z 456 to 1493.8. Works in pump-axis coordinates, shifted to PX on add.
Published shape from cad/f1.py; everything added to fill the look is marked assumed."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *
m=Mod('pump',cut='y:0'); G=T(PX,0,0); S2=(np.eye(4),R('z',180)); rng=np.random.default_rng(7)
def A(name,s,mat,at=None,job=''): L=[np.eye(4)] if at is None else ([at] if isinstance(at,np.ndarray) and at.ndim==2 else list(at)); m.add(name,s,mat,[G@q for q in L],job)
def grp(L,at=None,pre='',job=''):
    for n,s,mt in L: A(pre+n,s,mt,at,job)
def ZR(n,start=0,skip=()): return [R('z',start+360*k/n) for k in range(n) if k not in skip]
cs=lambda d:(math.cos(math.radians(d)),math.sin(math.radians(d)))
# ---------------------------------------------------------------- scrolls (same law as cad/f1.py _scroll)
YO=469.9; TW=12.7
LX=dict(z=Z_LOX,r0=273.05,a=69.85,off=332.7,rd=85.1); FX=dict(z=Z_FUEL,r0=305.4,a=62.23,off=368.3,rd=63.5)
def sec(S,f):
    """centre, outward unit, radius of the passage at fraction f of the 186-degree scroll; f>1 runs along the straight outlet to f=2 at the flange face"""
    if f<=1:
        th=math.radians(186*(1-f)); a=S['a']*math.sqrt(.06+.94*f); rc=S['r0']+a*.8+(S['off']-S['r0']-S['a']*.8)*f; e=V(math.cos(th),math.sin(th),0); return V(0,0,S['z'])+rc*e,e,a
    g=f-1; w=g*g*(3-2*g); return V(S['off'],-YO*g,S['z']),V(1,0,0),S['a']+(S['rd']-S['a'])*w
def scroll(S,d,end=2.0,n=34,k=36,rough=0):
    fs=list(np.linspace(0,1,n))+list(np.linspace(1,end,9)[1:]); q=np.arange(k)*2*PI/k; o=[]; ns=rng.normal(size=(len(fs),k)); ns=(ns+np.roll(ns,1,0)+np.roll(ns,1,1)+np.roll(ns,-1,0)+np.roll(ns,-1,1))/2.2
    for i,f in enumerate(fs): c,e,a=sec(S,f); rr=(a+d+rough*ns[i])[:,None]; o.append(c+rr*(np.cos(q)[:,None]*e+np.sin(q)[:,None]*V(0,0,1)))
    return loft(o)
def srib(S,f,h=8,w=6,k=36):
    """raised rib round the scroll at fraction f"""
    q=np.arange(k)*2*PI/k; o=[]
    for s,u in((-w-4,1),(-w,h),(w,h),(w+4,1)):
        c,e,a=sec(S,f); ff=f+s/(1150 if f<=1 else YO); c,e,_=sec(S,ff); o.append(c+(a+TW+u)*(np.cos(q)[:,None]*e+np.sin(q)[:,None]*V(0,0,1)))
    return loft(o)
def skin(S,f,phi,which=0,h=0):
    """frame on the outside of the scroll, +z along the outward normal. phi: 0 = outermost, 90 = top"""
    c,e,a=sec(S,f); n=math.cos(math.radians(phi))*e+math.sin(math.radians(phi))*V(0,0,1); return S2[which]@at(c+n*(a+TW+h),n,(0,0,1) if abs(phi)<50 else e)
def flash(S): P=np.array([sec(S,f)[0]+sec(S,f)[1]*(sec(S,f)[2]+TW) for f in list(np.linspace(.03,1,50))+list(np.linspace(1,1.9,8)[1:])]); return sweep(P,[(2.6,0),(0,1.6),(-2.6,0),(0,-1.6)])
def bossf(r,h): return cyl(r*1.25,h*.35,r*1.03,20,z=-3)+cyl(r*1.03,h,r,20,z=-3)
# ---------------------------------------------------------------- oxygen pump casing
LB=[]  # bosses on the volutes: (scroll, f, phi, radius)
BOSS_L=[(.36,68),(.42,-22),(.54,72),(.66,-28),(.90,74),(1.10,72),(1.35,-20),(1.62,78),(1.62,-30)]; BOSS_F=[(.36,66),(.44,75),(.56,-62),(.68,72),(.92,-60),(1.10,74),(1.38,-55),(1.66,70),(1.66,-10)]
def lox_casing():
    out=[rev([(112,1163.5),(290,1163.5),(296,1172),(314,1204),(316,1230),(316,1306),(314,1331),(272,1366),(264,1380),(262,1390),(262,1450),(258,1466),(204.7,1466),(180,1300)],96)]
    for M in S2:
        out+=[move(scroll(LX,TW,1.945,rough=.7),M),move(flash(LX),M)]+[move(srib(LX,f),M) for f in(.12,.24,.36,.48,.60,.72,.84,.96,1.22,1.48)]
        out+=[move(cyl(98,30,113,40),M@at((LX['off'],-YO+54,Z_LOX),(0,-1,0)))]
        out+=[move(bossf(15,15),M@skin(LX,f,p)) for f,p in BOSS_L]
    web=extr([(255,1330),(313,1330),(313,1338),(292,1368),(268,1398),(255,1398)],7).translate((0,0,-3.5)).rotate((90,0,0)); out+=[move(web,q) for q in ZR(16,11.25)]
    foot=extr([(240,1166),(289,1166),(311,1204),(311,1238),(240,1238)],7).translate((0,0,-3.5)).rotate((90,0,0)).translate((0,0,0)); out+=[move(foot,q) for q in ZR(36,5)]
    out+=[move(cyl(43.5,11,42,32),R('z',22.5*k)@at((255,0,1417),(1,0,0),(0,0,1))) for k in range(16)]
    b=union(out); cut=[rev([(0,1160),(112,1160),(112,1206),(120,1214),(250,1223),(255.5,1238),(292,1239.5),(292,1302),(258,1316.5),(224,1352.5),(224,1358),(204.7,1364),(204.7,1470),(0,1470)],96),rev([(216,1384),(249,1384),(249,1448),(244,1453),(221,1453),(216,1448)],72),rev([(213,1160),(251,1160),(251,1186),(244,1198),(222,1198),(213,1188)],72)-union([box(60,12,60).translate((232,0,1180)).rotate((0,0,30*k+15)) for k in range(12)])]
    cut+=[move(scroll(LX,0,2.05),M) for M in S2]+[move(cyl(38,40,seg=32),R('z',22.5*k)@at((240,0,1417),(1,0,0))) for k in range(16)]+[move(cyl(8.2,80,seg=12),R('z',15*k)@T(233,0,1330)) for k in range(24)]
    return b-Manifold.batch_boolean(cut,_ADD_)
from manifold3d import OpType; _ADD_=OpType.Add
A('lox-volute-casting',lox_casing(),'pump_cast',job='double-scroll oxygen casing, two outlets')
A('lox-inlet-flange',flange(264.2,204.7,27.8,36,235,12.5,2),'machined',T(0,0,1466))
def outflange(S,ro,t,n,rb,dh): return flange(ro,S['rd'],t,n,rb,dh,1.8,2.5)+ring(rb-dh*1.4,S['rd'],t-1,t+4)
A('lox-outlet-flange',outflange(LX,149.9,24.9,20,129.5,13.2),'machined',[M@at((LX['off'],-YO,Z_LOX),(0,1,0)) for M in S2])
A('lox-diffuser-ring',rev([(254,1291),(291.5,1291),(291.5,1301.5),(258,1315.8),(223.5,1352),(214.6,1352),(214.6,1334),(220,1328),(247,1304)],96),'machined',job='upper wall of the diffuser')
A('diffuser-stud',stud(16,84),'bolt',[R('z',15*k)@T(233,0,1332) for k in range(24)]); A('diffuser-nut',nut(16),'bolt',[R('z',15*k)@T(233,0,1386.4) for k in range(24)]); A('diffuser-washer',washer(15,2.4),'stainless',[R('z',15*k)@T(233,0,1384) for k in range(24)])
A('diffuser-lockwire',lockwire((233,0,1398),(233*cs(15)[0],233*cs(15)[1],1398),.5),'stainless',ZR(12))
# ---------------------------------------------------------------- curved blades
def grid_solid(P,th):
    """thin solid on a camber grid P (n,m,3), th = thickness (n,m)"""
    P=np.asarray(P,float); n,k=P.shape[:2]; N=np.cross(np.gradient(P,axis=0),np.gradient(P,axis=1)); N/=np.linalg.norm(N,axis=2)[:,:,None]; th=np.broadcast_to(th,(n,k))[:,:,None]; W=np.concatenate([(P+N*th/2).reshape(-1,3),(P-N*th/2).reshape(-1,3)]); q=n*k; ix=np.arange(q).reshape(n,k); F=[]
    a,b,c,d=ix[:-1,:-1].ravel(),ix[1:,:-1].ravel(),ix[1:,1:].ravel(),ix[:-1,1:].ravel(); F+=[np.stack([a,b,c],1),np.stack([a,c,d],1),np.stack([a+q,c+q,b+q],1),np.stack([a+q,d+q,c+q],1)]
    B=np.concatenate([ix[:,0],ix[-1,1:],ix[::-1,-1][1:],ix[0,::-1][1:-1]]); C=np.roll(B,-1); F+=[np.stack([B,B+q,C+q],1),np.stack([B,C+q,C],1)]; F=np.concatenate(F); s=solid(W,F); return s if s.volume()>0 else solid(W,F[:,::-1])
def wheel(R1,rh,re,w,h,turn):
    """shrouded wheel, eye toward +z, tip passage centred on z=0. Returns hub, shroud, blade, splitter"""
    R0=R1-1; r1=rh+19; q=np.linspace(0,PI/2,15); H=np.stack([r1+(R0-r1)*(1-np.cos(q)),-w/2+(h+w/2)*(1-np.sin(q))],1); Sh=np.stack([re+(R0-re)*(1-np.cos(q)),w/2+(h-w/2)*(1-np.sin(q))],1); off=Sh+7*np.stack([np.cos(q),np.sin(q)],1)
    hub=rev([(rh,-w/2-20),(rh+34,-w/2-20),(rh+38,-w/2-12),(R0-34,-w/2-9),(R0-30,-w/2-13),(R0-24,-w/2-13),(R0-20,-w/2-9),(R0,-w/2-8)]+[tuple(x) for x in H[::-1]]+[(rh,h)],96); shr=rev([tuple(x) for x in Sh]+[tuple(x) for x in off[::-1]],96)
    def bl(s0,t):
        s=np.linspace(s0,1,20); vv=np.linspace(0,1,7); a=s*PI/2; Hh=np.stack([r1-1+(R0-r1+1)*(1-np.cos(a)),-w/2-1+(h+w/2)*(1-np.sin(a))],1); Ss=np.stack([re+(R0-re)*(1-np.cos(a))+1*np.cos(a),w/2+(h-w/2)*(1-np.sin(a))+1*np.sin(a)],1); P=np.zeros((20,7,3)); T_=np.zeros((20,7))
        for i in range(20):
            for j in range(7):
                rz=Hh[i]*(1-vv[j])+Ss[i]*vv[j]; th=math.radians(turn*(1.22*s[i]-.22*s[i]**2)-math.copysign(14,turn)*vv[j]*(1-s[i])**1.5); P[i,j]=rz[0]*math.cos(th),rz[0]*math.sin(th),rz[1]-(8*vv[j]*(1-s[i])**6 if s0==0 else 0); T_[i,j]=t*min(1,.35+6*(s[i]-s0),.35+5*(1-s[i]))*(1.15-.3*vv[j])
        return grid_solid(P,T_)
    return hub,shr,bl(0,7.4),bl(.45,6.4)
def inducer(ri,ro,L,turn):
    rh=ri+19; n,k=34,7; P=np.zeros((n,k,3)); T_=np.zeros((n,k)); hub=rev([(ri,0),(rh,0),(rh,L-6),(rh-5,L),(ri,L)],48)
    for i in range(n):
        f=i/(n-1); rm=ro-(ro-rh)*.62*max(0,(f-.80)/.20)**1.6
        for j in range(k): v=j/(k-1); r=rh-1.2+(rm-rh+1.2)*v; th=math.radians(turn*f); P[i,j]=r*math.cos(th),r*math.sin(th),5+(L-11)*f+3*v*f; T_[i,j]=(7.2-3.6*v)*min(1,.4+5*f,.3+4*(1-f))
    return hub,grid_solid(P,T_)
TL=T(0,0,Z_LOX); TF=T(0,0,Z_FUEL)@R('x',180); sp=lambda n,M: [M@q for q in ZR(n)]
one=lambda core,blades: union([core]+blades)
h,s,b,b2=wheel(247.7,41,185.4,48.3,99,105); A('lox-impeller',union([h,s]+[move(b,q) for q in ZR(6)]+[move(b2,q) for q in ZR(6,30)]),'machined',TL)      # one casting; splitter count assumed
h,s,b,b2=wheel(290.2,47.2,185.4,40.6,139.7,-105); A('fuel-impeller',union([h,s]+[move(b,q) for q in ZR(6)]+[move(b2,q) for q in ZR(6,30)]),'machined',TF)
h,b=inducer(41,194.3,56.5,-200); A('lox-inducer',union([h]+[move(b,q) for q in ZR(3)]),'ground',T(0,0,1365.2))
h,b=inducer(47.2,195.6,96.5,200); A('fuel-inducer',union([h]+[move(b,q) for q in ZR(3)]),'ground',T(0,0,781)@R('x',180))
def dvane(r0,r1,h,lean):
    P=np.zeros((9,2,3))
    for i in range(9):
        f=i/8; r=r0+(r1-r0)*f; t=math.radians(lean*f**.8); P[i,:]=[(r*math.cos(t),r*math.sin(t),z) for z in(0,h)]
    return grid_solid(P,(1.2+6*np.sin(np.linspace(.08,PI*.9,9))**.7)[:,None])
A('lox-diffuser-vane',dvane(257,290,51,-13),'machined',[T(0,0,1240)@q for q in ZR(24,4)]); A('fuel-diffuser-vane',dvane(298,327,43,-11),'machined',[T(0,0,900.5)@q for q in ZR(26,4)])
# ---------------------------------------------------------------- wear rings and labyrinths
def laby(ri,rb,rt,z0,z1,n):
    P=[(ri,z0),(rb,z0)]; p=(z1-z0)/n
    for k in range(n): z=z0+p*k; P+=[(rb,z+p*.35),(rt,z+p*.42),(rt,z+p*.58),(rb,z+p*.65)]
    return rev(P+[(rb,z1),(ri,z1)],80)
A('lox-wear-ring-rotor',laby(196,200,203,1338,1361,5),'stainless'); A('lox-wear-ring-stator',ring(214.4,203.4,1336,1362,80),'bronze'); A('lox-wear-ring-screw',bolt(5,12,'pan',8),'bolt',[T(209,0,1362)@q for q in [np.eye(4)]] and [R('z',30*k)@T(209.5,0,1362) for k in range(12)])
A('fuel-wear-ring-rotor',laby(196,200,203,785,808,5),'stainless'); A('fuel-wear-ring-stator',ring(214.4,203.4,783,812,80),'bronze'); A('fuel-wear-ring-screw',bolt(5,12,'pan',8),'bolt',[R('z',30*k)@at((209.5,0,783),(0,0,-1)) for k in range(12)])
# ---------------------------------------------------------------- fuel pump casing: volute casting above, inlet casting below
def fuel_casing():
    out=[rev([(112,995),(284,995),(292,990),(331,983),(336,972),(336,866),(331,858),(349,848),(349,831),(226,831),(180,900)],96)]
    for M in S2:
        out+=[move(scroll(FX,TW,1.95,rough=.7),M),move(flash(FX),M)]+[move(srib(FX,f,7),M) for f in(.14,.26,.38,.50,.62,.74,.86,.98,1.26,1.52)]
        out+=[move(cyl(76.2,28,88,40),M@at((FX['off'],-YO+50,Z_FUEL),(0,-1,0)))]+[move(bossf(14,14),M@skin(FX,f,p)) for f,p in BOSS_F]
    gus=extr([(230,985),(330,975),(330,1000),(318,1010),(290,1012),(230,1012)],7).translate((0,0,-3.5)).rotate((90,0,0)); 
    b=union(out); cut=[rev([(0,1000),(112,1000),(112,976),(120,968),(290,958.5),(297.8,945),(328,943.6),(328,900.4),(328,893),(262,862),(228,828),(0,828)],96)]+[move(scroll(FX,0,2.05),M) for M in S2]
    return b-Manifold.batch_boolean(cut,_ADD_)
A('fuel-volute-casting',fuel_casing(),'pump_cast',job='double-scroll fuel casing, two outlets')
A('fuel-outlet-flange',outflange(FX,121.9,22.9,18,102.9,12.2),'machined',[M@at((FX['off'],-YO,Z_FUEL),(0,1,0),roll=10) for M in S2])
A('fuel-diffuser-ring',rev([(298,899),(327.5,899),(327.5,893.5),(262,863),(228,831),(219,831),(219,838),(224,850),(252,878),(290,888)],96),'machined')
S14,C14=math.sin(math.radians(14)),math.cos(math.radians(14)); RIN=149.35; YI,ZI=436.9,665.5
def isec(y): u=np.clip((YI-y)/(YI-274.3),0,1); w=u*u*(3-2*u); return ZI*(1-w)+582.9*w,RIN+(182.9-RIN)*w,RIN+(83.8-RIN)*w
def horn(s,t,ext=0,back=0,rough=0):
    k=44; q=np.arange(k)*2*PI/k; o=[]
    for y in np.linspace(205,YI-60,12): z,a,b=isec(y); r=1+rough/150*rng.normal(size=k); o.append(np.stack([(a+t)*r*np.cos(q),np.full(k,s*y),z+(b+t)*r*np.sin(q)],1))
    c=V(0,s*(YI-back*C14),ZI-back*S14); up=V(0,-s*S14,C14); 
    o.append(c+(RIN+t)*(np.cos(q)[:,None]*V(1,0,0)+np.sin(q)[:,None]*up)); 
    if ext: o.append(o[-1]+ext*V(0,s*C14,S14))
    return loft(o)
def inlet_casing():
    out=[rev([(214,831),(349,831),(349,813),(343,808),(322,804),(262,792),(242,772),(236,745),(244,712),(262,697),(296,688),(314,674),(316,664),(316,500),(312,478),(101.5,478),(101.5,655),(120,655),(180,760)],96)]; core=cyl(270,400,seg=64,z=460)
    for s in(1,-1):
        out.append(horn(s,TW,back=22,rough=.5)-core)
        for y in(330,362): z,a,b=isec(y); k=44; q=np.arange(k)*2*PI/k; out.append(loft([np.stack([(a+TW+u)*np.cos(q),np.full(k,s*(y+dy)),z+(b+TW+u)*np.sin(q)],1) for dy,u in((-9,1),(-5,8),(5,8),(9,1))])-core)
    rb=extr([(305,480),(328,480),(330,500),(330,660),(322,690),(300,716),(292,745),(300,775),(343,809),(238,809),(238,700),(305,680)],8).translate((0,0,-4)).rotate((90,0,0)); out+=[move(rb,q) for q in ZR(24,7.5,skip=(3,4,5,6,7,15,16,17,18,19)) if 1]
    hoop=[rev([(312,z-9),(326,z-6),(326,z+6),(312,z+9)],96) for z in(540,640)]; b=union(out+hoop)
    void=rev([(214.6,835),(214.6,782),(205,776),(197.6,768),(197.6,692),(206,680),(222,674),(270,671),(284,660),(284,490),(272,478.5),(270,474),(130,474),(119,486),(119,650),(108,668),(0,668),(0,835)],96)+ring(0.01+101.4,0,470,700,64)
    b=b-union([void]+[horn(s,0,ext=30)-cyl(240,400,seg=64,z=460) for s in(1,-1)]); keep=rev([(101.5,478),(119,478),(119,650),(101.5,650)],64); st=extr([(110,488),(300,482),(300,560),(200,610),(110,640)],12).translate((0,0,-6)).rotate((90,0,0))
    return union([b,keep]+[move(st,R('z',a)) for a in(38,142,218,322)])     # four struts carry the lower bearing, assumed
A('fuel-inlet-casting',inlet_casing(),'pump_cast',job='two fuel inlets into one plenum, lower bearing housing')
A('fuel-inlet-flange',flange(188,RIN,22,20,175.3,12.2,1.8,3),'machined',[at((0,s*YI,ZI),(0,-s*C14,-S14)) for s in(1,-1)])
A('turbine-side-flange',flange(310,119.5,22,30,295,13,1.5),'machined',T(0,0,456))
# split line of the fuel pump: bolts from below, pads, lockwire
sk=[k for k in range(40) if abs((k*9+4.5)%180-90)<13]; spb=[R('z',9*k+4.5)@at((334,0,808),(0,0,-1)) for k in range(40) if k not in sk]
A('fuel-split-bolt',bolt(12,34,'12',12),'bolt',spb); A('fuel-split-washer',washer(12,2.2),'stainless',spb); A('fuel-split-gasket',ring(326,262,830.2,831.2,72),'teflon')
# ---------------------------------------------------------------- waist: bearing carrier inside a pierced ring
def interstage():
    b=rev([(222,995.5),(283,995.5),(283,1011),(281,1013),(244,1013),(238,1020),(238,1138),(244,1146),(288,1146),(290,1148),(290,1163),(222,1163)],96)-cyl(226,300,seg=72,z=950)
    b=union([b]+[move(cyl(47,10,45,28),R('z',30*k)@at((233,0,1079),(1,0,0))) for k in range(12)]+[move(extr([(236,1012),(280,1012),(278,1018),(252,1036),(252,1124),(284,1146),(236,1146)],7).translate((0,0,-3.5)).rotate((90,0,0)),q) for q in ZR(12,15)])
    return b-union([move(cyl(40,60,seg=28),R('z',30*k)@at((200,0,1079),(1,0,0))) for k in range(12)]+[move(cyl(6.3,30,seg=10),R('z',10*k+5)@T(268,0,z)) for k in range(36) for z in(988,1140)])
A('interstage-ring',interstage(),'pump_cast',job='carries the oxygen pump over the fuel pump')
lo=[R('z',10*k+5)@T(268,0,1013) for k in range(36) if (10*k+5)%30!=15]; hi=[R('z',10*k+5)@at((268,0,1146),(0,0,-1)) for k in range(36) if (10*k+5)%30!=15]
A('interstage-stud',stud(12,46),'bolt',[q@T(0,0,-26) for q in lo]+[q@T(0,0,-26) for q in hi]); A('interstage-nut',nut(12),'bolt',[q@T(0,0,2.2) for q in lo+hi]); A('interstage-washer',washer(12,2.2),'stainless',lo+hi)
def carrier():
    b=rev([(101.2,1000),(206,1000),(208,1002),(208,1012),(206,1014),(168,1014),(158,1022),(154,1036),(154,1120),(160,1134),(172,1144),(206,1147),(208,1149),(208,1163),(101.2,1163)],72)
    rb=extr([(150,1014),(203,1014),(200,1020),(172,1050),(172,1110),(200,1141),(203,1146),(150,1146)],8).translate((0,0,-4)).rotate((90,0,0)); return union([b]+[move(rb,q) for q in ZR(12,15)]+[rev([(150,1070),(166,1073),(166,1087),(150,1090)],72)]+[move(cyl(17,26,seg=16),q@at((146,0,1079),(1,0,0))) for q in ZR(6,0)])-union([ring(112,0,990,1036,64),ring(112,0,1118,1170,64)]+[move(cyl(6,80,seg=10),q@at((95,0,1079),(1,0,0))) for q in ZR(6,0)])
A('bearing-carrier',carrier(),'pump_cast')
cb=[R('z',15*k+7.5) for k in range(24)]; cb=[q for i,q in enumerate(cb) if i%2==0] ; c1=[q@R('z',s)@T(192,0,1014) for q in ZR(12,0) for s in(-8,8)]; c2=[q@R('z',s)@at((192,0,1147.6),(0,0,-1)) for q in ZR(12,0) for s in(-8,8)]
A('carrier-bolt',bolt(10,30,'12',10),'bolt',c1+c2); A('carrier-washer',washer(10,2),'stainless',c1+c2)
A('carrier-lockwire',lockwire((192*cs(-8)[0],192*cs(-8)[1],1021),(192*cs(8)[0],192*cs(8)[1],1021),.5),'stainless',ZR(12))
# ---------------------------------------------------------------- shaft and what is stacked on it
def spline(r,rt,n,z0,z1): P=[((r if (k%4) in(0,3) else rt)*math.cos(2*PI*(k-.5*(k%2)*.4)/(4*n)),(r if (k%4) in(0,3) else rt)*math.sin(2*PI*(k-.5*(k%2)*.4)/(4*n))) for k in range(4*n)]; return extr(P,z1-z0,z=z0)
sh=rev([(17.8,456),(52,456),(52,470),(55.9,474),(55.9,556),(53.5,558.8),(47,558.8),(47,686),(44,687),(44,960),(47,961),(47,1166),(45,1168),(40.6,1168),(40.6,1222),(38,1223),(38,1420),(40.6,1420.3),(40.6,1421),(38,1423),(38,1452),(36,1454),(17.8,1454)],64)
A('main-shaft',union(sh,spline(38,40.8,26,1226,1360),spline(38,40.8,26,1366,1418),spline(44,46.9,30,790,955),spline(44,46.9,30,690,778),spline(48,54.5,24,457,468)),'ground',job='one shaft for both pumps and the turbine')
A('shaft-end-nut',(ring(60,38.05,1424,1444,40)-union([box(12,9,30).translate((60,0,1438)).rotate((0,0,45*k)) for k in range(8)])),'steel'); A('shaft-tab-washer',union([ring(62,40.8,1421.8,1423.8,40)]+[box(8,8,16,.5).translate((61,0,1430)).rotate((0,0,45*k)) for k in range(8)]),'stainless')
A('inducer-spinner',rev([(0,1444.5),(56,1444.5),(57,1449),(52,1462),(40,1474),(22,1481),(0,1483)],48)-cyl(9,30,seg=16,z=1476),'ground'); A('spinner-bolt',bolt(12,40,'cap',12),'bolt',T(0,0,1476))
sl=[('impeller-spacer',47.1,63.4,1170,1219.5,'ground'),('seal-sleeve-upper',47.1,63.4,1131,1169.6,'ground'),('bearing-spacer-inner',47.1,63.4,1030,1037,'ground'),('bearing-spacer-inner',47.1,71,1065.2,1087.8,'ground'),('bearing-spacer-inner',47.1,63.4,1116.2,1130.6,'ground'),('seal-sleeve-middle',47.1,63.4,964,1029.6,'ground'),('seal-sleeve-lower',47.1,63.4,572,684,'ground'),('shaft-sleeve-turbine',56,63.4,475,505.6,'ground')]
for n,ri,ro,z0,z1,mt in sl: A(n,rev([(ri,z0),(ro-1.2,z0),(ro,z0+1.2),(ro,z1-1.2),(ro-1.2,z1),(ri,z1)],56),mt)
A('bearing-race-sleeve',ring(63.4,47.1,1037.2,1065,56),'ground',[np.eye(4),T(0,0,51)]); A('bearing-lock-nut',ring(74,56,542,556,40)-union([box(10,9,30).translate((74,0,549)).rotate((0,0,60*k)) for k in range(6)]),'steel'); A('bearing-tab-washer',union([ring(75,56.1,540.3,541.8,40)]+[box(6,7,13,.4).translate((74,0,547)).rotate((0,0,60*k+30)) for k in range(6)]),'stainless')
key=box(9,6,40,.8); A('drive-key',key,'steel',[R('z',a)@at((47,0,z),(0,0,1)) for a in(90,180,0) for z in(1195,1000,625)])
A('shaft-bore-plug',cyl(17.7,14,seg=32)-cyl(8,6,seg=6,z=9),'stainless',T(0,0,460))
A('retaining-ring',(ring(116,109,0,2.6,56)-box(20,14,9).translate((112,0,0)))+cyl(4.5,2.6,seg=10).translate((112,11,0))+cyl(4.5,2.6,seg=10).translate((112,-11,0)),'steel',[T(0,0,1121)@R('z',30),T(0,0,1026),T(0,0,1158)])
# ---------------------------------------------------------------- bearings
def ballb(z,ri=63.5,ro=101,w=27.6,rb=11.5,n=16):
    m_=(ri+ro)/2; g=rb*1.03; q=np.linspace(-1,1,9)*math.asin(.72); arcs=[(g*math.cos(x),g*math.sin(x)) for x in q]
    inn=[(ri,-w/2),(m_-g*math.cos(q[0]),-w/2)]+[(m_-c,s) for c,s in arcs]+[(m_-g*math.cos(q[0]),w/2),(ri,w/2)]; out=[(ro,-w/2),(m_+g*math.cos(q[0]),-w/2)]+[(m_+c,s) for c,s in arcs]+[(m_+g*math.cos(q[0]),w/2),(ro,w/2)]
    B=[R('z',360*k/n)@T(m_,0,0) for k in range(n)]; cage=rev([(m_-3.4,-w*.42),(m_+3.4,-w*.42),(m_+3.4,w*.42),(m_-3.4,w*.42)],64)-union([move(ball(rb*1.03,18),b) for b in B])
    return [('ball-bearing-inner-race',rev(inn,64),'ground'),('ball-bearing-outer-race',rev(out,64),'ground'),('ball-bearing-cage',cage,'bronze')],ball(rb,20),B
Zb=[T(0,0,1101.8),T(0,0,1051.2)]; P_,bl,B=ballb(0); grp(P_,Zb); A('bearing-ball',bl,'ground',[z@b for z in Zb for b in B])
A('roller-bearing-inner-race',rev([(56,506),(76,506),(76,511),(73.5,512),(73.5,534),(76,535),(76,540),(56,540)],64),'ground'); A('roller-bearing-outer-race',rev([(101.2,506),(91,506),(91,540),(101.2,540)],64),'ground'); rl=[R('z',15*k)@T(82.25,0,512.6) for k in range(24)]
A('bearing-roller',rev([(0,0),(7.6,0),(8.7,1.1),(8.7,19.7),(7.6,20.8),(0,20.8)],16),'ground',rl); A('roller-bearing-cage',ring(85,79.5,508,538,64)-union([move(cyl(9,21.6,seg=14),q@T(0,0,-.4)) for q in rl]),'bronze')
A('bearing-outer-spacer',ring(101,88,1065.4,1087.6,64)-union([move(cyl(5,30,seg=10),q@at((80,0,1076.5),(1,0,0))) for q in ZR(12)]),'machined')
A('preload-spring',rev([(80,0),(100.6,2.4),(100.6,4.2),(80,1.8)],56),'steel',[T(0,0,1027.4)]+[T(0,0,1036.9)@R('x',180)]); A('bearing-shim',ring(100.8,84,0,.8,56),'bronze',[T(0,0,1116.2),T(0,0,540.4),T(0,0,504.8)])
def plate(ri,ro,t,n,rb): return flange(ro,ri,t,n,rb,6.6,.9)
A('bearing-cover-plate',plate(76,111.8,8,16,106.5),'machined',[T(0,0,1117.4)]); A('bearing-cover-screw',bolt(6,14,'cap',8),'bolt',[T(0,0,1125.4)@R('z',22.5*k)@T(106.5,0,0) for k in range(16)])
A('lower-bearing-retainer',plate(78,117,9,16,110),'machined',T(0,0,541.4)); A('lower-bearing-screw',bolt(6,10,'cap',8),'bolt',[R('z',22.5*k)@T(110,0,550.4) for k in range(16)])
# ---------------------------------------------------------------- shaft seals: rotating ring, carbon nose, carrier, springs, housing
def helix(r,wire,h,n): t=np.linspace(0,2*PI*n,n*9+1); return sweep(np.stack([r*np.cos(t),r*np.sin(t),np.linspace(wire,h-wire,len(t))],1),[(wire*math.cos(k*PI/2.5),wire*math.sin(k*PI/2.5)) for k in range(5)])
def seal(M,ri=63.6,ro=111.6):
    """face seal, sealed face toward +z, 34 mm long from the housing back at z=0"""
    A('seal-mating-ring',rev([(ri,25),(ri+24,25),(ri+24,33),(ri+21,34),(ri,34)],56),'ground',M); A('seal-carbon-nose',rev([(ri+3,16),(ri+22,16),(ri+22,21),(ri+17,21.5),(ri+17,24.9),(ri+7,24.9),(ri+7,21.5),(ri+3,21)],56),'rubber',M); A('seal-carrier',rev([(ri+3,12.6),(ri+27,12.6),(ri+27,21),(ri+22.3,21),(ri+22.3,15.8),(ri+3,15.8)],56),'stainless',M)
    A('seal-housing',rev([(ri+2,0),(ro,0),(ro,30),(ri+34,30),(ri+34,22),(ri+30,20),(ri+30,4),(ri+2,4)],64),'machined',M); A('seal-spring',helix(3.6,.75,8.4,5),'steel',[M@R('z',22.5*k)@T(ri+15,0,4.1) for k in range(16)]); A('seal-packing',torus(ri+28.5,1.45,56,8),'teflon',M@T(0,0,17)); A('seal-retaining-ring',ring(ri+33.8,ri+28.6,22,24,56)-box(9,12,9).translate((ri+31,0,23)),'steel',M)
    A('seal-drive-pin',cyl(1.8,11,seg=8),'stainless',[M@R('z',90*k+11)@T(ri+25.5,0,4) for k in range(4)])
Zs=[T(0,0,1170),T(0,0,1164)@R('x',180),T(0,0,963+34)@R('x',180)@T(0,0,0),T(0,0,612)]
seal(Zs[0]); seal(Zs[1]); 
seal(T(0,0,1019)@R('x',180)); seal(T(0,0,498)@R('x',180),ro=101)
seal(T(0,0,640)@R('x',180),ro=101.2) ; A('lower-seal-nose',rev([(66,642),(101,642),(118,651),(107,668),(88,680),(68,683),(66,682)],56),'machined')
A('shaft-labyrinth',laby(63.5,69,73.6,1204.5,1219,4),'bronze'); A('labyrinth-land',rev([(74,1204.5),(111.8,1204.5),(111.8,1213),(90,1217),(74,1217)],56),'machined')
A('shaft-labyrinth',laby(63.5,69,73.6,966,983.5,4),'bronze'); A('labyrinth-land',rev([(74,972),(111.8,972),(111.8,984),(74,984)],56),'machined')
# ================================================================ outside dressing. Counts and routes are assumed to fill the look; positions hug the castings
def port_plug(d=13): return [('port-plug',(extr(poly(6,d*.85),d*.7,z=2.2)^rev([(0,0),(d,0),(d,d*.72),(d*.7,d*.9),(0,d*.9)],24))+cyl(d*.98,2.4,seg=20)-cyl(1.2,60,seg=6,z=-30).rotate((90,0,0)).translate((0,0,d*.62)),'stainless'),('plug-washer',ring(d*1.1,d*.6,-1.5,0,20),'copper')]
tw=lockwire((0,0,0),(22,0,0),.55); pw=[('plug-wire-lug',box(7,9,11,1).translate((30,0,-9)),'pump_cast'),('plug-lockwire',lockwire((9,0,8),(30,0,-3),.55),'stainless')]
grp(port_plug(14)+pw,[skin(LX,f,p,w,13.7) for f,p in BOSS_L for w in(0,1)]); grp(port_plug(13)+pw,[skin(FX,f,p,w,12.7) for f,p in BOSS_F for w in(0,1)])
CM=np.array([[-1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1.]])      # comb laid on a skin frame: screws outward, tubes along the scroll
def run(S,w,f0,f1,phi,h,xs,r,blocks,pre='tap'):
    n=int(26*(f1-f0)+8); F=[skin(S,f,phi,w) for f in np.linspace(f0,f1,n)]
    for i,x in enumerate(xs): A(pre+'-line',sweep(np.array([(q@V(x,0,h,1))[:3] for q in F]),r),'stainless')
    W=max(xs)-min(xs)+r*2+16
    for f,sg in((f0,1),(f1,-1)):
        F0=skin(S,f,phi,w); d=(F[1]-F[0])[:3,3] if sg>0 else (F[-2]-F[-1])[:3,3]; d/=np.linalg.norm(d); A(pre+'-block',box(W,30,h+r+7,2.2).translate((0,0,(h+r+7)/2-4)),'machined',F0@T(0,-sg*12*(1 if F0[:3,1]@d>0 else -1)*(sg),0)); grp(bnut(r),[at((F0@V(x,0,h,1))[:3]+d*r*2.9,-d) for x in xs],pre+'-')
        A(pre+'-block-bolt',bolt(6,20,'cap',8),'bolt',[F0@T(x,-sg*12*(1 if F0[:3,1]@d>0 else -1)*sg,h+r+3) for x in((min(xs)+max(xs))/2,)])
    B=[skin(S,f,phi,w) for f in blocks]; grp(comb([r]*len(xs),xs[1]-xs[0] if len(xs)>1 else 20,12,0,5),[q@T((min(xs)+max(xs))/2,0,h)@CM for q in B],'line-'); A('line-foot',box(W+4,16,h-r-5+4,1.5).translate((0,0,(h-r-5-4)/2)),'pump_cast',[q@T((min(xs)+max(xs))/2,0,0) for q in B])
for w in(0,1):
    run(LX,w,.36,1.55,32,25,(-12,12),6.35,(.42,.54,.66,.78,.90,1.10,1.35)); run(FX,w,.37,1.58,34,25,(-11,11),5.6,(.44,.56,.68,.80,.92,1.12,1.40)); run(LX,w,.48,1.36,-52,22,(0,),7.9,(.54,.66,.78,.90,1.10),'drain'); run(FX,w,.50,1.40,-26,22,(0,),7.9,(.56,.68,.80,.92,1.12),'drain')
# --- waist: rings of small line, radial feeds through the openings
def tring(Rr,r,z,n=72): return torus(Rr,r,n,10).translate((0,0,z))
A('bearing-feed-ring',tring(192,8,1079),'stainless'); A('waist-ring-line',tring(306,11,1036),'stainless'); A('waist-ring-line',tring(312,8,1122),'stainless')
grp(bnut(7),[q@at((206,0,1079),(-1,0,0)) for q in ZR(6)],'feed-'); A('feed-tee',box(26,30,26,3),'machined',[q@T(192,0,1079) for q in ZR(6)]); 
for a in range(0,360,60): A('feed-line',pipe([(200,0,1079),(306,0,1079),(306,0,1040)],7,0,20),'stainless',R('z',a)); 
grp(bnut(7),[R('z',a)@at((306,0,1066),(0,0,-1)) for a in range(0,360,60)],'feed-'); A('ring-tee',cyl(14.5,30,seg=16,z=-15).rotate((90,0,0))+cyl(10,20,seg=12),'machined',[R('z',a)@T(306,0,1036) for a in range(0,360,60)])
for a in range(30,360,60): A('seal-drain-line',pipe([(150,0,1092),(312,0,1092),(312,0,1120)],6.4,0,18),'stainless',R('z',a))
grp(bnut(6.4),[R('z',a)@at((312,0,1098),(0,0,1)) for a in range(30,360,60)],'drain-'); A('ring-tee',cyl(11.5,26,seg=16,z=-13).rotate((90,0,0))+cyl(8.5,16,seg=12,z=-16),'machined',[R('z',a)@T(312,0,1122) for a in range(30,360,60)])
br=box(40,18,2.4,.6).translate((286,0,1147-1.2-15.5))+box(2.4,18,34,.6).translate((304.8,0,1130)); A('ring-bracket',(box(52,20,2.5,.6).translate((288,0,1030.5))-cyl(7,20,seg=12).translate((268,0,1020)))+box(2.5,20,14,.6).translate((313,0,1025)),'aluminium',[R('z',30*k+5) for k in range(12)])
grp(pclamp(11,12,18,5),[R('z',30*k+5)@at((306,0,1036),(0,1,0),(0,0,-1)) for k in range(12)],'ring-'); grp(pclamp(8,12,18,5),[R('z',30*k+20)@at((312,0,1122),(0,1,0),(0,0,1)) for k in range(12)],'ring-')
A('ring-bracket',(box(50,20,2.5,.6).translate((288,0,1131.5+11))-cyl(6.3,20,seg=12).translate((268,0,1135))) ,'aluminium',[R('z',30*k+20) for k in range(12)])
# --- turnbuckle ties across the waist
def under(S,p):
    """half height of the scroll skin above its centre plane at plan position p"""
    h=0
    for M in S2:
        for f in np.linspace(.03,1.9,160):
            c,e,ar=sec(S,f); d=np.linalg.norm((M@V(*c,1))[:2]-p); h=max(h,math.sqrt(max((ar+TW)**2-d*d,0)))
    return h
clv=box(26,22,26,2).translate((0,0,13))-box(9,30,24).translate((0,0,19))+cyl(12,8,seg=14,z=-7)
for k in range(12):
    a_=30*k+15; p=330*V(*cs(a_)); hu,hl=under(LX,p),under(FX,p)
    if k in(2,8) or hu<12 or hl<12: continue
    zu,zl=Z_LOX-hu,Z_FUEL+hl; mid=(zu+zl)/2; L=(zu-zl)/2; Mz=R('z',a_)@T(330,0,mid); two=[Mz,Mz@R('x',180)]
    A('waist-tie-rod',cyl(8,2*L-50,seg=14,z=25-L)+extr(poly(6,14),34,z=-17),'steel',Mz); A('waist-tie-fork',clv,'machined',[q@T(0,0,L-38) for q in two]); A('waist-tie-nut',extr(poly(6,13),8),'bolt',[q@T(0,0,L-53.5) for q in two]); A('waist-tie-lug',box(8.4,24,28,2),'pump_cast',[q@T(0,0,L-7) for q in two]); A('waist-tie-pin',cyl(4.5,34,seg=12,z=-17)+cyl(7,3,seg=12,z=14),'bolt',[q@at((0,0,L-18),(1,0,0)) for q in two]); A('waist-tie-cotter',cyl(1,14,seg=6,z=-7),'stainless',[q@T(-15,0,L-18) for q in two])
# --- speed pickups through the waist, with plugs
A('speed-pickup',cyl(9,150,seg=16)+extr(poly(6,17),14,z=20)+cyl(13,30,seg=16,z=120),'stainless',[R('z',a)@at((157,20,1064),(1,0,0)) for a in(-60,-30,120,210)]); grp(plug(13,46),[R('z',a)@at((307,20,1064),(1,0,0)) for a in(-60,-30,120,210)],'pickup-')
# --- pressure pickups on the scrolls
def pickup(): return [('pressure-pickup',cyl(12,14,seg=14)+extr(poly(6,17),13,z=8)+cyl(14,46,seg=20,z=21)+ring(15.4,10,44,48,20)+cyl(9,8,seg=14,z=66),'stainless'),('pickup-label',ring(14.5,13.9,28,40,20),'tape')]+[(n,q.translate((0,0,73)),mt) for n,q,mt in plug(10.5,36)]
PK=[skin(LX,.62,62,w) for w in(0,1)]+[skin(LX,.76,64,w) for w in(0,1)]+[skin(FX,.74,68,w) for w in(0,1)]+[skin(FX,1.24,66,w) for w in(0,1)]+[R('z',a)@at((314,0,z),(1,0,0)) for a,z in((-7.5,610),(22.5,510),(172.5,610),(-37.5,512))]
A('pickup-boss',bossf(18,10),'pump_cast',PK); grp(pickup(),[q@T(0,0,9) for q in PK])
# --- lifting eyes on the shoulder
eye=torus(19,6.5,28,10).rotate((90,0,0)).translate((0,0,30))+cyl(16,6,14,20)+cyl(9,14,seg=14); A('lifting-eye',eye,'steel',[R('z',a)@at((297,0,1352),(.64,0,.77)) for a in(0,90,180,270)]); A('lifting-boss',cyl(22,24,20,20,z=-24),'pump_cast',[R('z',a)@at((297,0,1352),(.64,0,.77)) for a in(0,90,180,270)])
# --- blank covers and capped stubs on the inlet casting
CV=[R('z',a)@at((316,0,592),(1,0,0),(0,0,1)) for a in(-33,24,156,210)]; A('cover-pad',cyl(54,24,52,36,z=-8),'pump_cast',CV); cov=flange(50,0.01,8,8,41,8.6,1.5)+cyl(28,13,24,28); A('blank-cover',cov,'machined',[q@T(0,0,17.2) for q in CV]); A('cover-gasket',ring(49,30,0,1.2,36),'teflon',[q@T(0,0,16) for q in CV]); cb8=[q@R('z',45*k)@T(41,0,25.2) for q in CV for k in range(8)]; A('cover-bolt',bolt(8,16,'hex',10),'bolt',[q@T(0,0,1.2) for q in cb8]); A('cover-washer',washer(8,1.2),'stainless',cb8)
c45=41*math.cos(PI/4); A('cover-lockwire',lockwire((41,6,30),(c45+4,c45-5,30),.5),'stainless',[q@R('z',90*k) for q in CV for k in range(4)])
def stub(r,L): t=flange(r*2,r*.8,7,6,r*1.5,6.6,1.2); return [('stub-pipe',ring(r,r*.8,-12,L,20),'stainless'),('stub-flange',t.translate((0,0,L-7)),'machined'),('stub-cap',flange(r*2,.01,6,6,r*1.5,6.6,1.2).translate((0,0,L+1))+cyl(r*.9,4,seg=18,z=L+7),'machined'),('stub-gasket',ring(r*1.3,r*.8,L,L+1,20),'teflon'),('stub-weld',torus(r+1,2.4,24,6),'braze')]+[('stub-bolt',move(bolt(6,20,'hex',8),R('z',60*k)@T(r*1.5,0,L+7)),'bolt') for k in range(6)]+[('stub-nut',move(nut(6),R('z',60*k)@at((r*1.5,0,L-7),(0,0,-1))),'bolt') for k in range(6)]+[('stub-lockwire',move(lockwire((r*1.5,2,L+10),(r*1.5*.5+1,r*1.5*.866-2,L+10),.5),R('z',120*k)),'stainless') for k in range(3)]
grp(stub(17,42),[R('z',a)@at((315,0,z),(1,0,0)) for a,z in((7.5,650),(38,650),(-43,655),(187.5,650),(140,650))]); grp(stub(12.7,40),[skin(FX,.86,-88,w) for w in(0,1)]+[skin(LX,.72+.06,-88,w) for w in(0,1)])
# --- plates on pads
dp=dataplate(60,25,1.2,3); PL=[skin(LX,.72,0,w)@R('z',-90) for w in(0,1)]+[skin(LX,1.48-.06,-2,w)@R('z',-90) for w in(0,1)]+[skin(FX,.62+.06,2,w)@R('z',-90) for w in(0,1)]+[skin(FX,1.42,-2+6,w)@R('z',-90) for w in(0,1)]+[R('z',a)@at((316,0,z),(1,0,0),(0,0,1))@R('z',-90) for a,z in((-30-7.5+7.5,515),(0,590),(180,590))]
A('plate-pad',box(70,34,16,1.5),'pump_cast',[q@T(0,0,1) for q in PL]); grp(dp,[q@T(0,0,9) for q in PL])
# --- raised foundry letters
FONT=dict(L='10000100001000010000100001000011111',O='01110100011000110001100011000101110',X='10001100010101000100010101000110001',F='11111100001000011110100001000010000',U='10001100011000110001100011000101110',E='11111100001000011110100001000011111',P='11110100011000111110100001000010000',M='10001110111010110101100011000110001',I='01110001000010000100001000010001110',N='10001110011010110011100011000110001',T='11111001000010000100001000010000100',S='01111100001000001110000010000111110')
FONT['1']='00100011000010000100001000010001110'; FONT['2']='01110100010000100010001000100011111'
def letter(c,h=24,t=2.6):
    p=h/7; o=[]
    for j in range(7):
        i=0; row=FONT[c][5*j:5*j+5]
        while i<5:
            if row[i]=='1':
                k=i
                while k<5 and row[k]=='1': k+=1
                o.append(box((k-i)*p+.6,p+.6,t+3,.5).translate((((i+k)/2-2.5)*p,(3-j)*p,(t-3)/2))); i=k
            else: i+=1
    return union(o)
LT={c:letter(c) for c in FONT}
def word(w,frames_):
    for M in frames_:
        for i,c in enumerate(w):
            if c!=' ': yield c,i-(len(w)-1)/2,M
LP={}
for w,a,z,rr in(('FUEL INLET 1',-37,700-24,0),('FUEL',-8,535+0,0)): pass
for w,a0,z in(('FUEL',-15.5,558),('PUMP',7.5,625),('FUEL',164,625)):
    for i,c in enumerate(w): LP.setdefault(c,[]).append(R('z',a0+(i-(len(w)-1)/2)*5.0)@at((315.6,0,z),(1,0,0),(0,0,1))@R('z',-90))
for S,w,ff,ph in((LX,'LOX',1.0-.0,8),(LX,'OUT1',1.60,6),(FX,'FUEL',1.0,-2),(FX,'OUT1',1.52+.09,18)):
    for wh in(0,1):
        for i,c in enumerate(w.replace('1','12'[wh])): f=ff-(i-(len(w)-1)/2)*(.05 if ff>1 else .0215); LP.setdefault(c,[]).append(skin(S,f,ph,wh)@R('z',-90))
for c,Ms in LP.items(): A('casting-letter',LT[c],'pump_cast',Ms)
# --- lockwire round the rows you can see
def ringwire(rb,z,step,off=0): return lockwire((rb*cs(off)[0],rb*cs(off)[1],z),(rb*cs(off+step)[0],rb*cs(off+step)[1],z),.55)
A('split-lockwire',ringwire(345,797,9),'stainless',[R('z',9*k+4.5) for k in range(0,40,1) if k%2==0 and k not in sk and k+1 not in sk])
A('interstage-lockwire',ringwire(276,1023,10),'stainless',[R('z',30*k-5) for k in range(12)]); A('interstage-lockwire',ringwire(276,1136,10),'stainless',[R('z',30*k-5) for k in range(12)])
# --- family of upright lines on the +x face, standing off both outlet pipes
ys=(-62,-90,-118,-146); rs=(9.5,9.5,6.4,6.4); XU=468; xb=[math.sqrt(316**2-y*y) for y in ys]; zl_=(640,560,520,496)
top=[[(312,-62,1122),(XU,-62,1122)],[(306,-90,1049),(XU,-90,1049)],[(366,-118,1362),(366,-118,1402),(XU,-118,1402)],[(366,-146,1362),(366,-146,1402),(XU,-146,1402)]]
for y,r_,t,z,x in zip(ys,rs,top,zl_,xb):
    A('upright-line',pipe(t+[(XU,y,z),(x+14,y,z)],r_,0,3.2*r_),'stainless'); Mb=at((x-3,y,z),(1,0,0)); A('line-boss',bossf(r_*1.7,9),'pump_cast',Mb); grp(bnut(r_),[at((x+7+2.9*r_,y,z),(-1,0,0))],'line-')
    if t[0][2]>1300: A('line-boss',bossf(r_*1.7,9),'pump_cast',at((366,y,1337),(0,0,1))); grp(bnut(r_),[at((366,y,1346+2.9*r_),(0,0,-1))],'line-')
    else: grp(bnut(r_),[at((t[0][0]+34,y,t[0][2]),(-1,0,0))],'line-'); A('ring-tee',cyl(rs[0]*1.7,26,seg=16,z=-13).rotate((90,0,0))+cyl(12,24,seg=14,z=0).rotate((0,90,0)),'machined',R('z',0)@T(math.sqrt(t[0][0]**2-y*y),y,t[0][2]))
UF=np.eye(4); UF[:3,0]=0,-1,0; UF[:3,1]=1,0,0
for z in(1265,1180,922,836): grp(comb(rs,28,16,0,6),[T(XU,-104,z)@UF],'line-')
grp(comb(rs[1:],28,16,0,6),[T(XU,-118,612)@UF],'line-')
def arm(x0,x1,y,z,w=60,h=14):
    n=max(1,int((x1-x0)/34)); b=box(x1-x0,w,h,2).translate(((x0+x1)/2,y,z)); return b-union([cyl(9,40,seg=16,z=z-20).translate((x0+(i+.5)*(x1-x0)/n,y+q,0)) for i in range(n) for q in(-15,15)]) if n>1 else b
A('line-bracket',arm(410,453.5,-104,1265),'aluminium'); A('line-bracket',arm(434,453.5,-104,922),'aluminium'); A('line-bracket',arm(330,453.5,-104,838,64,12),'aluminium'); A('line-bracket',arm(296,453.5,-100,612,30,12),'aluminium')
# --- pickup looms: one round the neck of the oxygen pump, one round the waist, leaving toward the engine
def lead(M,end,z0): 
    p=(M@V(0,0,z0,1))[:3]; d=M[:3,2]; q=p+d*34; e=np.array(end,float); return [('pickup-lead',sweep(bend([p-d*6,q,(q+e)/2+V(0,0,6),e],30,14),4.2),'cable'),('lead-boot',move(cyl(9.5,34,6,14),at(p-d*8,d)),'boot')]
def arcp(R_,a0,a1,z): return arc(R_,a0,a1,z,int(abs(a1-a0)/8))
grp(loom(np.vstack([arcp(327,-168,168,1374),[(-430,130,1400)]]),7,3.1,40,70),None,'neck-'); grp(loom(np.vstack([arcp(374,-170,-8,1072),]),7,2.9,40,70,seed=2),None,'waist-'); grp(loom(np.vstack([arcp(374,170,-4,1072),]),7,2.9,40,70,seed=3),None,'waist-')
def near(M,R_,z,da=9): p=M[:3,3]; a_=math.degrees(math.atan2(p[1],p[0]))+da; return (R_*cs(a_)[0],R_*cs(a_)[1],z)
for M in PK[:4]: grp(lead(M,near(M,327,1374),9+73+36),None)
for M in PK[4:8]: grp(lead(M,near(M,374,1072),9+73+36),None)
for a in(-60,-30,120,210): M=R('z',a)@at((307,20,1064),(1,0,0)); grp(lead(M,near(M,374,1072,-10),46),None)
sad=box(16,24,3,.6).translate((0,0,0)); A('loom-clip',ring(14.5,11.6,-6,6,18)+box(26,2.4,12,.4).translate((-24,0,0)),'red',[R('z',22.5*k+11.25+6)@at((327,0,1374),(0,1,0),(.9,0,.45)) for k in range(16) if k not in(7,8)]); A('loom-clip',ring(13.5,10.8,-6,6,18)+box(40,2.4,12,.4).translate((-32,0,0)),'red',[R('z',30*k+8)@at((374,0,1072),(0,1,0),(1,0,0)) for k in range(12) if k not in(5,6)])
# --- the recess under the split line: loom, small drain ring, plugs
grp(loom(arcp(317,-172,172,742),7,3.0,40,70,seed=5),None,'inlet-'); clp=[R('z',a)@at((317,0,742),(0,1,0),(-1,0,0)) for a in(-157.5,-127.5,-112.5,-67.5,-52.5,-37.5,-22.5,-7.5,7.5,22.5,37.5,52.5,67.5,112.5,127.5,157.5)]
A('loom-clip',ring(14.2,11.2,-6,6,18)+box(20,2.4,12,.4).translate((21,0,0)),'red',clp)
for M in PK[8:12]:
    p=M[:3,3]; a_=math.degrees(math.atan2(p[1],p[0])); q=(M@V(0,0,118,1))[:3]; o_=V(*cs(a_),0)
    A('pickup-lead',sweep(bend([q-o_*6,q+o_*30,q+o_*30+V(0,0,60),V(332*cs(a_+4)[0],332*cs(a_+4)[1],690),V(319*cs(a_+7)[0],319*cs(a_+7)[1],738)],26,16),4.2),'cable'); A('lead-boot',cyl(9.5,34,6,14),'boot',at(q-o_*8,o_))
A('inlet-drain-ring',tring(316,6.4,774),'stainless'); grp(pclamp(6.4,10,15,5),[R('z',15*k)@at((316,0,774),(0,1,0),(-1,0,0)) for k in range(24) if k not in(5,6,7,17,18,19)],'ring-')
for a in(-45,-15,30,165,200): 
    A('ring-tee',cyl(10.5,24,seg=16,z=-12).rotate((90,0,0))+cyl(8.5,16,seg=12,z=-16),'machined',R('z',a)@T(316,0,774)); A('inlet-drain-line',pipe([(316,0,762),(316,0,712),(338,0,690),(338,0,530)],5.4,0,16),'stainless',R('z',a)); grp(bnut(5.4),[R('z',a)@at((316,0,744),(0,0,1)),R('z',a)@at((338,0,545),(0,0,-1))],'drain-'); A('drain-elbow',box(18,22,22,3).translate((336,0,519))+cyl(10,24,seg=14).rotate((0,-90,0)).translate((336,0,519)),'machined',R('z',a))
    grp(pclamp(5.4,10,14,5),[R('z',a)@at((338,0,z),(0,0,1),(0,1,0)) for z in(640,)],'line-'); A('line-foot',box(18,12,10,1).translate((327,13,640)),'pump_cast',R('z',a))
grp(port_plug(13)+pw,[R('z',a)@at((324,0,z),(1,0,0),(0,0,1)) for a,z in((-45+7,560),(-22.5,498),(-2,505),(11,498),(37,540),(172,520),(190,500),(143,540),(202,650))]); A('plug-boss',bossf(14,11),'pump_cast',[R('z',a)@at((314,0,z),(1,0,0),(0,0,1)) for a,z in((-45+7,560),(-22.5,498),(-2,505),(11,498),(37,540),(172,520),(190,500),(143,540),(202,650))])
SH=[R('z',a)@at((297,0,1352),(.64,0,.77)) for a in(22.5,45,67.5,-22.5,-45,-67.5,112.5,157.5,202.5,247.5)]; A('plug-boss',bossf(14,10),'pump_cast',SH); grp(port_plug(13)+pw,[q@T(0,0,10) for q in SH])
# --- bracket hardware
for x0,x1,z in((436,447,922),(418,447,1265),(340,447,838)): bb=[T(x,-104+q,z+(6 if z==838 else 7)) for x in((x0+6 if z!=838 else 352),x1-1) for q in(-22,22)]; A('bracket-bolt',bolt(6,16,'hex',8),'bolt',[b@T(0,0,1) for b in bb]); A('bracket-washer',washer(6,1),'stainless',bb)
# --- flow arrows on the outlets
ar=extr([(-34,-4),(8,-4),(8,-11),(34,0),(8,11),(8,4),(-34,4)],1.0); A('flow-arrow',ar,'stencil',[skin(S,f,ph,w,.1)@R('z',90 if 1 else 0) for S,f,ph in((LX,1.72,8),(FX,1.78,4)) for w in(0,1)])
m.save()
