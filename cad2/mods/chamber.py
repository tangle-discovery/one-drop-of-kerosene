# Thrust chamber: tube barrel, jacket, bands, fuel manifold ring, return ring. Sizes from layout.py; everything marked "# assumed" is our filling, to match the look of the photographs.
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *
from kit import _ADD; import time; t0=time.time(); m=Mod('chamber'); rng=np.random.default_rng(7); TW=360/N_TUBES; A0=.3      # A0 turns the bundle a little so that a cut at y=0 opens tubes above and below the split
OFF={'band-box-clip':[(-1062,606,-1633),(-670,718,-1054),(-489,1077,-1532),(615,-440,-541),(844,214,-803),(1000,-445,-1313),(1159,237,-1532),(1189,-283,-1633),(1256,-112,-1737)],'band-stud':[(-1238,184,-1622),(-974,267,-1041)],'hoop-straddle-clip':[(-864,-106,-803),(313,-1222,-1737),(377,1203,-1737),(601,-1109,-1737),(787,986,-1737),(961,-817,-1737),(1260,44,-1737)],'manifold-drain-boss':[(-496,-380,810),(-496,380,810)],'sensor-pad':[(-529,-28,505),(-507,155,422),(-296,-440,422),(-249,468,505),(-216,-484,140),(-137,-512,505),(-65,526,422),(-19,530,140),(181,-498,422),(296,-440,505),(504,164,130)],'strap-box-clip':[(-1374,-72,-2073),(-1349,272,-2073),(-1346,-71,-1989),(-1313,-412,-2073),(-1282,-417,-1989),(-1239,599,-2073),(-1201,612,-1989),(-1051,888,-2073),(-1005,-858,-1910),(-858,1005,-1910),(-734,1131,-1989),(-612,-1201,-1989),(-569,1193,-1910),(-529,-1296,-2149),(-441,-1246,-1910),(-417,1282,-1989),(-370,-1243,-1839),(-280,-1319,-1989),(-156,1288,-1839),(-71,1346,-1989),(-15,-1419,-2212),(-14,-1376,-2073),(15,1400,-2149),(71,-1346,-1989),(441,1246,-1910),(502,-1307,-2149),(520,1274,-2073),(536,1314,-2212),(569,-1193,-1910),(748,1089,-1910),(931,-1013,-2073),(961,-1045,-2212),(1071,731,-1839),(1089,-748,-1910),(1190,738,-2149),(1251,573,-2073),(1291,591,-2212),(1295,68,-1839),(1304,-439,-2073)],'strap-clip':[(-1375,-57,-2073),(-1367,159,-2073),(-1349,-271,-2073),(-1336,183,-1989),(-1325,371,-2073),(-1290,-479,-2073),(-1290,390,-1989),(-1251,574,-2073),(-1199,-675,-2073),(-1188,-637,-1989),(-1146,762,-2073),(-1079,-854,-2073),(-1011,851,-1910),(-865,998,-1910),(-851,-1011,-1910),(-682,-1132,-1910),(-637,1188,-1989),(-443,1273,-1989),(-423,1226,-1839),(-390,-1290,-1989),(-238,1327,-1989),(-183,-1336,-1989),(-180,-1284,-1839),(1199,675,-2073)],'tube-boss-saddle':[(599,-997,-1474)],'weld-band-seat-plate':[(-594,0,-25),(-594,0,635),(0,-594,-25),(0,-594,635),(0,594,-25),(0,594,635),(297,-515,-25),(297,-515,635),(515,-297,-25)],'manifold-stub-flange':[(597,-359,908)]}      # small placements left out because a neighbour's bracket or foot stands there
def keep(kind,L): Q=np.array(OFF.get(kind,[(9e9,)*3]),float); return [F for F in L if np.abs(Q-F[:3,3]).max(1).min()>(12 if kind=='band-stud' else 2.5)]
def fan(n,start=0): return [R('z',start+360*k/n) for k in range(n)]
def spin(L): return [R('z',a) for a in L]
def pol(r,z): return np.array([r,0.,z])
def slope(z): return float(tubes_out(z+12)-tubes_out(z-12))/24
def on(a,z,h=0,d='n',r=None,s=None,roll=0):
    """frame on the outside of the tubes (or on radius r with slope s). d='n': +z out of the surface, +x up the engine. d='t': +z round the engine, +x out of the surface"""
    s=slope(z) if s is None and r is None else (s or 0); q=np.array([1,0,-s])/math.hypot(1,s); u=np.array([s,0,1])/math.hypot(1,s); p=pol(float(tubes_out(z)) if r is None else r,z)+h*q
    return R('z',a)@(at(p,q,u,roll) if d=='n' else at(p,(0,1,0),q,roll))
def rib(pts,t): return move(extr([(x,z) for x,z in pts],t,z=-t/2),np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1.]]))       # flat plate standing in the r-z plane
def thin(zs,f,tol=.25):
    """keep only the heights needed to draw f(z) (rows) within tol"""
    zs=np.asarray(zs,float); F=np.atleast_2d(f(zs)); keep=[0]; i=0
    while i<len(zs)-1:
        j=i+1
        while j+1<len(zs) and j-i<40:
            k=np.arange(i,j+2); g=(zs[k]-zs[i])/(zs[j+1]-zs[i]); L=F[:,[i]]+(F[:,[j+1]]-F[:,[i]])*g
            if np.abs(L-F[:,k]).max()>tol: break
            j+=1
        keep.append(j); i=j
    return zs[keep]
# ================================================================ tubes
def tube(zs,w,gap=.985,t=1.25):
    P=np.array([pol(float(wall(z))+w(z)/2,z) for z in zs]); o=np.array(poly(12,.5*gap)); s=np.array([w(z) for z in zs]); a=sweep(P,o,s); b=np.array(poly(8,.5)); Q=P.copy(); Q[0]+=(P[0]-P[1])/np.linalg.norm(P[0]-P[1]); Q[-1]+=(P[-1]-P[-2])/np.linalg.norm(P[-1]-P[-2]); return a-sweep(Q,b,s*gap-2*t)
W1=lambda z: 2*PI*float(wall(z))/(N_TUBES-PI); W2=lambda z: 2*PI*float(wall(z))/(2*N_TUBES-PI)      # round tubes side by side fill the circle exactly: same numbers as tube_wh
ZS,ZE=Z_BIF+22,Z_BIF-22
z1=thin(np.linspace(1005,ZS,330),lambda z:np.array([wall(z)])); z2=thin(np.linspace(ZE,Z_TUBE_END,330),lambda z:np.array([wall(z)]),.3)
m.add('primary-tube',tube(z1,W1),'tube_inconel',fan(N_TUBES,A0),'wall of the chamber above the split')
m.add('secondary-tube',tube(z2,W2,t=1.1),'tube_inconel',fan(2*N_TUBES,A0+TW/4),'wall of the chamber below the split')
def saddle():
    def disc(z,r,x,y,n=14): return [(x+r*c1*math.cos(a),y+r*math.sin(a),z+r*s1*math.cos(a)) for a in np.arange(n)*2*PI/n]
    g=float(wall(ZE)-wall(ZS))/(ZS-ZE); c1,s1=1/math.hypot(1,g),g/math.hypot(1,g); ra,rb=W1(ZS)/2,W2(ZE)/2; xa,xb=float(wall(ZS))+ra,float(wall(ZE))+rb; dy=xb*math.radians(TW/4); h=lambda s,q,e: Manifold.hull_points(np.array(disc(ZS+e,ra*.985-q,xa,0)+disc(ZS-14,ra*.985-q,xa+6,s*ra*.12)+disc(ZE-e,rb*.985-q,xb,s*dy)))
    return union(h(1,0,0),h(-1,0,0))-union(h(1,1.2,.6),h(-1,1.2,.6))
m.add('tube-split-saddle',saddle(),'tube_inconel',fan(N_TUBES,A0),'one tube becomes two')
def groove(zs,w,a): P=np.array([pol(float(wall(z))+w(z)/2+.20*w(z),z) for z in zs]); return move(sweep(P,poly(5,.075),[w(z) for z in zs]),R('z',a))
m.add('tube-braze-fillet',groove(z1,W1,TW/2),'braze',fan(N_TUBES,A0)); m.add('tube-braze-fillet-lower',groove(z2,W2,TW/4),'braze',fan(2*N_TUBES,A0+TW/4))
# ================================================================ body ring, flange, fuel manifold
RF,AF,ZF=FMAN['r'],FMAN['a'],FMAN['z']; tor=torus(RF,AF,96,28); torx=torus(RF,AF+.4,96,28); torin=torus(RF,AF-6,96,28)
body=rev([(495.4,Z_FLANGE),(495.4,1005.6),(513.6,1005.6),(513.6,829),(527,829),(533,842),(533,930),(522,948),(522,988),(527,992.7),(557,992.7),(R_FLANGE,994.5),(R_FLANGE,1026.7),(557,Z_FLANGE),(511,Z_FLANGE),(511,1025.5),(503,1025.5),(503,Z_FLANGE)],192)
rad=lambda n,r,a,b,z,st=0: Manifold.batch_boolean([move(cyl(r,b-a,seg=10),R('z',st+360*k/n)@at((a,0,z),(1,0,0))) for k in range(n)],_ADD)
feed=rad(90,7,500,560,ZF); body=body-feed-Manifold.batch_boolean([cyl(8.8,60,seg=12,z=980).translate(tuple(polar(538.5,k*360/64,0))) for k in range(64)],_ADD)
m.add('chamber-body-flange',body,'machined',job='carries the dome joint, 64 holes')
m.add('manifold-land-ring',ring(566,533,862,908,180)-tor-feed,'machined',job='seat of the fuel ring, 90 feed holes')
def tseg(a0,a1): 
    k=16; c=lambda r: rev([(RF+r*math.cos(2*PI*i/28),ZF+r*math.sin(2*PI*i/28)) for i in range(28)],120,a1-a0); s=move(c(AF)-c(AF-6),R('z',a0)); return s-feed
def horn(q):
    S=[]
    for y,zc,a,b in ((770,922,80,80),(742,919,82,82),(715,909,92,80),(690,897,106,75),(664,887,116,66),(640,885,118,58)): S.append([(( a-q)*math.cos(t),y+(q and (y==770)*4),zc+(b-q)*math.sin(t)) for t in np.arange(32)*PI/16])
    return loft(S)
inl=(move(rev([(RF+AF*math.cos(2*PI*i/28),ZF+AF*math.sin(2*PI*i/28)) for i in range(28)],120,56),R('z',62))+horn(0))-move(rev([(RF+(AF-6)*math.cos(2*PI*i/28),ZF+(AF-6)*math.sin(2*PI*i/28)) for i in range(28)],120,58),R('z',61))-horn(8)-feed
m.add('fuel-inlet-segment',inl,'stainless',fan(2),'ring segment with the duct branch'); m.add('fuel-manifold-side-segment',tseg(22,62),'stainless',spin((0,96,180,276))); m.add('fuel-manifold-end-segment',tseg(-22,22),'stainless',fan(2))
sec=np.array([(RF+(AF+.5)*math.cos(t),0,ZF+(AF+.5)*math.sin(t)) for t in np.arange(48)*PI/24]); w8=[22,62,118,158,202,242,298,338]
m.add('manifold-girth-bead',bead(sec[2:-2] if 0 else sec,4.2,True)-ring(560,500,800,960,64),'braze',spin(w8))
m.add('manifold-long-seam',bead(arc(RF+AF*math.cos(-.5),-20,20,ZF+AF*math.sin(-.5)),3.6),'braze',fan(2)); m.add('manifold-long-seam-side',bead(arc(RF+AF*math.cos(-.5),24,60,ZF+AF*math.sin(-.5)),3.6),'braze',spin((0,96,180,276)))
for s,n in ((1,'upper'),(-1,'lower')): m.add(f'manifold-land-bead-{n}',bead(arc(562,0,360,ZF+s*23.5)[:-1],3.6,True,8),'braze')
J=JOINTS['fuel-valve-manifold'][1]; fl=flange(J['r'],63.5,22,J['n'],J['rb'],12.5,1.6,5); gf=at((0,J['p'][1],J['p'][2]),(0,-1,0)); m.add('fuel-inlet-flange',fl,'machined',[M@gf for M in fan(2)],'joint to the fuel valve')
m.add('fuel-inlet-flange-bead',bead(arc(83,0,360,24)[:-1],4,True),'braze',[M@gf for M in fan(2)])
van=(move(extr(slab(110,96,8),5,z=-2.5),at((0,700,900),(1,0,0),(0,1,0)))); m.add('inlet-splitter-vane',van^horn(7.5),'stainless',fan(2),'parts the flow left and right')       # assumed
# webs from the flange down on the ring, brackets from the jacket up to the ring
web=rib([(523,991.5),(556,991.5),(600,962),(600,930),(523,930)],6)-torx-body; web=max(web.decompose(),key=lambda s:s.volume()); m.add('manifold-upper-web',web,'steel',fan(32,360/128),'ties the ring to the flange')       # assumed
br=rib([(533,744),(546,744),(640,806),(640,830),(575,850),(560,836),(533,790)],7)-torx-move(cyl(11,30,seg=16,z=-15),at((572,0,798),(0,1,0))); br=max(br.decompose(),key=lambda s:s.volume())
BA=[a for a in range(0,360,15) if a%90!=45]; m.add('manifold-bracket-web',br,'steel',spin(BA),'stand-off under the ring')
fo=box(66,44,7,1.5); hol=[(sx*24,sy*13) for sx in(-1,1) for sy in(-1,1)]; fo=fo-union([cyl(4.3,20,seg=10,z=-10).translate((x,y,0)) for x,y in hol]); m.add('manifold-bracket-foot',fo,'steel',[on(a,767,3.2,r=527) for a in BA])
m.add('bracket-foot-bolt',bolt(8,8,seg=8),'bolt',[on(a,767,6.7,r=527)@T(x,y,1.1) for a in BA for x,y in hol]); m.add('bracket-foot-washer',washer(8),'steel',[on(a,767,6.7,r=527)@T(x,y) for a in BA for x,y in hol])
# drain and port bosses with plugs
hexplug=union(extr(poly(6,11),9,z=3),cyl(13,3.2,seg=20),cyl(8,14,seg=12,z=-14)); plugw=ring(13.5,8.2,-1.6,0,20)
def port(name,F,L=20,r=17,wire=True):
    m.add(name+'-boss',rev([(8.2,-3),(r+5,-3),(r+5,2),(r,6),(r,L-1.5),(r-1.5,L),(8.2,L)],28),'machined',F); m.add(name+'-washer',plugw,'copper',[M@T(0,0,L+1.6) for M in F]); m.add(name+'-plug',hexplug,'steel',[M@T(0,0,L+1.6) for M in F])
    if wire: m.add(name+'-lockwire',lockwire((10,0,L+8),(r+3,6,3)),'stainless',F)
def ringpt(a,phi): c,s=math.cos(math.radians(phi)),math.sin(math.radians(phi)); return R('z',a)@at(pol(RF+AF*c,ZF+AF*s),(c,0,s),(0,1,0))
port('manifold-drain',keep('manifold-drain-boss',[ringpt(a,-90) for a in (37,142.5,217.5,322.5)])); port('manifold-port',keep('manifold-port-boss',[ringpt(a,p) for a,p in ((8,50),(54,35),(130,50),(171,20),(196,50),(232,30),(309,40),(331,58),(346,20))]),16,14)
# ================================================================ jacket: three courses of three plates, windows, seams
jin=lambda z: np.maximum(520.,tubes_out(z)+4.5)
def shell(za,zb,deg,extra=()):
    z=thin(np.linspace(za,zb,60),lambda z:np.array([jin(z)]),.2); return rev([(float(jin(q)),q) for q in z]+list(extra)+[(float(jin(q))+7,q) for q in z[::-1]],180,deg)
ZJ=(829,480,90,-193); S0=10; WIN=[S0+20+40*k for k in range(9)]; zw=205; ev=.35
def radial(outline,r0,r1,a,z): return move(extr(outline,r1-r0),R('z',a)@at((r0,0,z),(1,0,0),(0,0,1)))
top=shell(829,480,120-ev); mid=shell(480,90,120-ev)-union([radial(slab(120,96,16),500,560,20+40*k,zw) for k in range(3)])
lipz=[(float(jin(-193))+2,-197),(float(jin(-193))+10,-203),(float(jin(-193))+19,-205),(float(jin(-193))+23,-201),(float(jin(-193))+21,-196.5),(float(jin(-193))+13,-196)]
low=shell(90,-193,120-ev,lipz)
for n,s,a in (('upper',top,S0+60),('middle',mid,S0),('lower',low,S0+60)): m.add(f'jacket-plate-{n}',s,'steel',fan(3,a+ev/2),'outer shell that stiffens the narrow part')
seam=lambda za,zb: bead(np.array([pol(float(jin(z))+7.6,z) for z in np.linspace(za,zb,24)]),4)
m.add('jacket-long-seam-upper',seam(825,729),'braze',fan(3,S0+60)); m.add('jacket-long-seam-mid-a',seam(541,484),'braze',fan(3,S0+60)); m.add('jacket-long-seam-middle',seam(476,94),'braze',fan(3,S0)); m.add('jacket-long-seam-lower',seam(-132,-188),'braze',fan(3,S0+60))
for z in (829,480,90): m.add('jacket-girth-bead',bead(arc(527.3,0,360,z,180)[:-1],4.2,True,9),'braze')
fr=(ring(532,527.05,zw-90,zw+90,180)^radial(slab(164,140,24),500,560,0,zw))-radial(slab(120,96,16),500,560,0,zw); m.add('window-doubler',fr,'steel',spin(WIN),'frame of an access window')      # assumed
COV=WIN[0::2]; cv=(ring(536.5,532.1,zw-90,zw+90,180)^radial(slab(148,124,20),500,560,0,zw)); cv=cv+move(extr(slab(80,50,10),3),at((535.8,0,zw),(1,0,0),(0,0,1))); m.add('window-cover',cv,'aluminium',spin(COV)); cs=[(x,y) for x in(-66,0,66) for y in(-54,54)]+[(-30,-54)]*0+[(x,y) for x in(-33,33) for y in(-54,54)]
m.add('window-cover-screw',bolt(7,8,'pan',8),'bolt',[R('z',a+math.degrees(y/536))@at((536.6,0,zw+x),(1,0,0)) for a in COV for x,y in cs]); m.add('window-frame-nutplate',extr(slab(22,13,5),4),'steel',[R('z',a+math.degrees(y/530))@at((532,0,zw+x),(1,0,0)) for a in WIN[1::2] for x,y in cs])
# T rings on the shell between the weld bands
def tring(z): return rev([(527.05,z-2.5),(545,z-2.5),(545,z-11),(550,z-11),(550,z+11),(545,z+11),(545,z+2.5),(527.05,z+2.5)],180,120-1.2)
ZT=(308,392,452) # assumed
for i,z in enumerate(ZT):
    st=35+i*40; m.add('jacket-t-ring',tring(z),'steel',fan(3,st+.6),'stiffens the shell'); sp=ring(554,550.05,z-9,z+9,180)^move(box(30,86,40),T(552,0,z)); F=fan(3,st); m.add('t-ring-splice',sp,'steel',F); m.add('t-ring-splice-bolt',bolt(7,10,seg=8),'bolt',[M@R('z',b)@at((554,0,z),(1,0,0)) for M in F for b in (-3.6,-1.6,1.6,3.6)])
SA=[a for a in range(5,365,10) if min(abs((a-w+180)%360-180) for w in (318,))>6]; st=lambda z0,z1: (extr([(527.2,-1.6),(540,-1.6),(540,-12),(543,-12),(543,1.6),(527.2,1.6)],z1-z0,z=z0))
BOS=((334,422),(18,422),(97,422),(163,422),(236,422),(290,422),(352,350),(76,350),(142,350),(214,350),(277,350)); far=lambda a,z0,z1: all(not(z0<z<z1) or abs((a-b+180)%360-180)>4 for b,z in BOS)
for z0,z1 in ((319.5,380.5),(403.5,440.5)): m.add('jacket-stringer',st(z0,z1),'steel',[R('z',a) for a in SA if far(a,z0,z1)],'props the T rings')      # assumed
PF=keep('manifold-stub-flange',[ringpt(a,p) for a,p in ((41,18),(146,18),(214,18),(329,18))]); nk=rev([(24,-3),(31,-3),(31,10),(28,16),(28,30),(46,30.5),(47,32),(47,41),(46,42),(24,42)],32); hb=[polar(38,45+90*k-45,0) for k in range(6)]; hb=[polar(38,60*k,0) for k in range(6)]; H6=union([cyl(3.7,30,seg=10,z=25).translate(tuple(q)) for q in hb]); m.add('manifold-stub-flange',nk-H6,'machined',PF,'spare port'); m.add('stub-gasket',ring(46,24,42,43.2,32)-H6,'teflon',PF)
m.add('stub-blank-cap',(rev([(0,43.2),(47,43.2),(47,51),(45,53),(22,53),(18,57),(0,57)],32)-H6),'aluminium',PF); m.add('stub-cap-bolt',bolt(7,22,seg=8),'bolt',[M@T(*q)@T(0,0,54) for M in PF for q in hb]); m.add('stub-cap-washer',washer(7),'steel',[M@T(*q)@T(0,0,53) for M in PF for q in hb]); m.add('stub-cap-nut',nut(7),'bolt',[M@T(*q)@at((0,0,30.4),(0,0,-1)) for M in PF for q in hb]); m.add('stub-cap-lockwire',union([lockwire(hb[k]+V(3,3,57),hb[k+1]+V(3,3,57)) for k in (0,2,4)]),'stainless',PF)
# ================================================================ faceted weld bands
def wband(zc,h,rf,tag):
    vr=rf/math.cos(PI/12); tan=math.tan(PI/12); jo=float(jin(zc-h))+7.05
    for s in (1,-1):
        z=zc+s*(h-4); rj=float(max(jin(z-4),jin(z+4)))+7.1; m.add(f'weld-band-deck-{tag}',extr(poly(12,vr-8.2/math.cos(PI/12),15),8,z=z-4)-cyl(rj,20,seg=180,z=z-10),'steel'); m.add('weld-band-deck-bead',bead(arc(rj+1,0,360,zc+s*(h+1.5),180)[:-1],4.5,True,9),'braze')
    w=2*(rf-8)*tan; fp=extr([(-w/2,-8),(w/2,-8),(rf*tan,0),(-rf*tan,0)],2*h) ; fp=move(fp,T(0,0,-h)); fp=fp-union([move(extr(slab(42,60,19),40,z=-20),at((x,0,zz),(0,1,0),(1,0,0))) for x in(-90,90) for zz in(-h*.42,h*.42)])
    m.add(f'weld-band-face-{tag}',fp,'steel',[R('z',30*k)@at((rf,0,zc),(0,0,1),(0,-1,0)) for k in range(12)],'flat seat for the struts')      # local +y must point outward
    for nm,off,rr in (('corner',(15,),vr-10),('inner',(5,25),(rf-8)/math.cos(math.radians(5))-.6)):
        q=rib([(jo,zc-h+8.05),(rr,zc-h+8.05),(rr,zc+h-8.05),(527.2,zc+h-8.05),(527.2,zc-h+60)],5)-move(cyl(17,40,seg=20,z=-20),at((558,0,zc),(0,1,0)))-shell(480,-193,360)*0 if 0 else rib([(jo,zc-h+8.05),(rr,zc-h+8.05),(rr,zc+h-8.05),(527.2,zc+h-8.05),(527.2,min(zc+h-20,zc-h+60))],5)-move(cyl(17,40,seg=20,z=-20),at((560,0,zc),(0,1,0)))
        m.add(f'weld-band-{nm}-rib-{tag}',q,'steel',spin([30*k+o for k in range(12) for o in off]),'carries the strut load into the shell')
    F=[R('z',a)@at((rf+.1,0,zc),(1,0,0),(0,0,1)) for a in ((0,90,180,270,300,330) if zc<0 else (90,180,270,300))]; F=keep('weld-band-seat-plate',F); bp=[(x,y) for x in(-44,44) for y in(-34,34)]; m.add('weld-band-seat-plate',extr(slab(116,96,8),9,[(x,y,5.4) for x,y in bp])-cyl(13,30,seg=20,z=-5),'machined',F,'spare strut seat')      # assumed
    m.add('seat-plate-bolt',bolt(10,9,seg=8),'bolt',[M@T(x,y,10.6) for M in F for x,y in bp]); m.add('seat-plate-washer',washer(10),'steel',[M@T(x,y,9) for M in F for x,y in bp]); m.add('seat-plate-plug',union(cyl(12.9,9,seg=20),cyl(17,3,seg=20,z=9),extr(poly(6,9),6,z=12)),'aluminium',F)
    # corner straps and their bolts
    c=[(0,4.2),(0,0)]; L=40; ca,sa=math.cos(PI/12),math.sin(PI/12); stp=extr([(vr*1+4.2/ca,0),(vr-L*sa+4.2*ca,L*ca+4.2*sa),(vr-L*sa,L*ca),(vr+.05,0),(vr-L*sa,-L*ca),(vr-L*sa+4.2*ca,-L*ca-4.2*sa)],2*h-16,z=zc-h+8); KC=[k for k in range(12) if k!=(1 if zc<0 else 11)]; m.add(f'weld-band-corner-strap-{tag}',stp,'steel',spin([15+30*k for k in KC]))      # one corner stays bare: a strut foot stands close to it
    zz=[zc+f*(h-24) for f in (-1,-.33,.33,1)]; F=[R('z',15+30*k+s*15)@at((rf+4.3,-s*(rf*tan-24),z),(1,0,0)) for k in KC for s in(-1,1) for z in zz]; m.add('corner-strap-bolt',bolt(9,14,seg=8),'bolt',[M@T(0,0,1.3) for M in F]); m.add('corner-strap-washer',washer(9),'steel',F)
    return
for (zc,h,rf),tag in zip(WELD_BANDS,('lower','upper')): wband(zc,h,rf,tag)
jac=shell(829,-193,360)
def gus(z,s,L=46,r1=578): g=rib([(518,z),(r1,z),(r1,z+s*7),(538,z+s*L),(518,z+s*L)],5)-jac; return max(g.decompose(),key=lambda q:q.bounding_box()[3])
for z,s in ((724.1,1),(545.9,-1),(76.1,1),(-126.1,-1)): m.add('weld-band-gusset',gus(z,s,46 if z>-100 else 50),'steel',fan(24,7.5),'props the deck of the band')
# lifting lugs on the upper band
lg=rib([(533,724.2),(588,724.2),(588,740),(582,778),(572,788),(556,788),(546,778),(533,752)],16)-move(cyl(15,40,seg=20,z=-20),at((564,0,766),(0,1,0))); m.add('lifting-lug',lg,'steel',fan(4,45),'hoist eye')
m.add('lifting-lug-bush',move(ring(20,14.9,-11,11,24),at((564,0,766),(0,1,0)))-lg if 0 else move(ring(14.95,11.5,-10,10,24),at((564,0,766),(0,1,0))),'bronze',fan(4,45))
# ================================================================ rings in the space between shell and waist, seen when cut
for z in (188,150,112,72,30,-12,-54,-92):
    a=float(max(tubes_out(z-9),tubes_out(z+9)))+.6; b=519.6
    if b-a<16: continue
    q=rev([(a,z-9),(a+5,z-9),(a+5,z-2),(b-5,z-2),(b-5,z-9),(b,z-9),(b,z+9),(b-5,z+9),(b-5,z+2),(a+5,z+2),(a+5,z+9),(a,z+9)],180,179.6)
    if b-a>34: q=q-union([cyl(min(12,(b-a)/2-9),30,seg=14,z=z-15).translate(tuple(polar((a+b)/2,k,0))) for k in range(5,180,10)])
    m.add('throat-stiffening-ring',q,'steel',fan(2,90+(z%7)*9),'holds the waist of the tubes')
# ================================================================ bands
BJ=45.
def conic(z,uh,deg):
    s=slope(z); n=np.array([1,-s])/math.hypot(1,s); u=np.array([s,1])/math.hypot(1,s); c=np.array([float(tubes_out(z)),z]); return rev([tuple(c+a*u+h*n) for a,h in uh],178,deg)
_o=[(42.5,.5),(42.5,3.5),(36.5,3.7),(35.5,22),(33.5,28),(29.5,31),(25.5,31),(21.5,28),(19,22.5),(17,21)]; _i=[(19,18),(21.8,20),(24,25.8),(26.5,28),(28.5,28),(31,25.8),(32.5,21.5),(33.5,.5)]; mir=lambda L: [(-x,h) for x,h in L[::-1]]
HAT=_o+mir(_o)+[(-x,h) for x,h in _i[::-1]]+_i      # 85 wide, a rounded rib along each edge, 31 high
FLAT=[(-25,.5),(-25,4.6),(-24,5.5),(24,5.5),(25,4.6),(25,.5)]
YR=(-23.5,23.5); hl=box(27,80,24,2.5)-union([cyl(4.3,60,seg=12,z=-30).translate((-4.5,y,0)) for y in YR]); fl2=box(14.4,46,18,2)-cyl(4.2,60,seg=12,z=-30)
def rod(d,L,hexw): return union(cyl(d/2,L,seg=12,z=-L/2),extr(poly(6,hexw),d*.8,z=-d*.4),*[ring(d*.56,d*.3,s*z-.6,s*z+.6,10) for z in np.arange(L/2-12,L/2-1,2.4) for s in(-1,1)])
hrod,frod=rod(8,92,8.5),rod(8,74,6.6); LH,LF,NH,NF,RH,RFl=[],[],[],[],[],[]; hats=[z for z,h in BANDS if h]; flats=[z for z,h in BANDS if not h]
joint=lambda z: BJ      # all joints in one line
SPL=[]
for z,hat in BANDS:
    r=float(tubes_out(z)); weld=z>-500; j0=joint(z); e=(2 if weld else .75 if hat else 27)/r*180/PI; m.add('hat-band-segment' if hat else 'flat-strap-segment',conic(z,HAT if hat else FLAT,90-2*e),'stainless',fan(4,j0+e),'hoop round the tubes')
    if hat:      # hoop ends meet; a flat plate lies between the ribs over each joint
        w=104/r*180/PI; m.add('hoop-splice-plate',conic(z,[(16.2,21.05),(16.2,23.4),(15.4,24.2),(-15.4,24.2),(-16.2,23.4),(-16.2,21.05)],w),'stainless',fan(4,j0-w/2),'joins the hoop ends'); SPL+=[on(j0+90*k+q/r*180/PI,z,24.25) for k in range(4) for q in(-42,-16,16,42)]
    for k in range(4):
        a=j0+90*k
        if weld or hat: continue
        for s in (-1,1):
            q=(34-12 if hat else 27-9)/r*180/PI; F=on(a+s*q,z,16 if hat else 7.6,'t'); (LH if hat else LF).append(F); g=(34 if hat else 27)/r*180/PI; N=on(a+s*g,z,11.5 if hat else 7.6,'t')@(np.eye(4) if s>0 else R('x',180)); (NH if hat else NF).append(N)
        (RH if hat else RFl).append(on(a,z,11.5 if hat else 7.6,'t'))
    if weld: m.add('strap-butt-bead',move(bead(np.array([[-16,0,6],[16,0,6]]),3),np.eye(4)),'braze',[on(j0+90*k,z) for k in range(4)])
m.add('hoop-splice-screw',bolt(6,6,'pan',8),'bolt',SPL); m.add('hat-band-lug',hl,'steel',LH,'end block of a hoop'); m.add('strap-lug',fl2,'steel',LF); NH=[M@T(0,y,0) for M in NH for y in YR]; RH=[M@T(0,y,0) for M in RH for y in YR]; m.add('band-turnbuckle',hrod,'bolt',RH,'draws the hoop tight'); m.add('strap-turnbuckle',frod,'bolt',RFl)
# nuts sit on the outer side of each lug; the hoop ends there, so they show in the open foot of the hat
m.add('band-turnbuckle-washer',washer(7.8,1.2),'steel',NH); m.add('band-turnbuckle-nut',nut(8),'bolt',[M@T(0,0,1.2) for M in NH]); m.add('strap-turnbuckle-washer',washer(7.2),'steel',NF); m.add('strap-turnbuckle-nut',nut(7.8),'bolt',[M@T(0,0,1.05) for M in NF])
# small clips: foot clips both sides of each hoop, straddle clips, studs with caps
def prof(pts,w): return move(extr(pts,w,z=-w/2),np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1.]]))      # outline (x up the engine, height), width round the engine
fc=prof([(37,3.9),(43,3.9),(43.5,.3),(55,.3),(56,1.6),(55,2.9),(46,2.9),(45,6.4),(37,6.4)],22); sc=prof([(-25.5,.3),(-36,.3),(-37,1.4),(-36,2.8),(-27.5,2.8),(-26.3,8.2),(26.3,8.2),(27.5,2.8),(36,2.8),(37,1.4),(36,.3),(25.5,.3),(25.2,5.6),(-25.2,5.6)],24)
FTA=((8,-611),(98,-741.6),(188,-611),(278,-741.6),(320,-991.8),(250,-1249.7),(64,-1249.7),(172,-991.8),(301,-1120),(28,-1120),(118,-866),(262,-866),(339,-866))      # sensor seats, in the gaps between hoops
def free(L): return [F for F in L if not any(abs(z-F[2,3])<75 and abs((a-math.degrees(math.atan2(F[1,3],F[0,3]))+180)%360-180)*math.hypot(F[0,3],F[1,3])*PI/180<42 for a,z in FTA)]
def clear(a,r,w=62): d=((a-joint(z)+45)%90)-45; return abs(math.radians(d)*r)>w
CL=[];SC=[];HC=[];ST=[]
for z in hats:
    r=float(tubes_out(z)); n=22
    for k in range(n):
        a=360*k/n+rng.uniform(-3,3)
        if clear(a,r): CL.append(on(a,z)); 
        a=360*(k+.5)/n+rng.uniform(-3,3)
        if clear(a,r): CL.append(on(a,z,roll=180))
    for a in (np.arange(0,360,360/51)+2 if abs(z+1737.4)<3 else rng.uniform(0,360,4)[:2]):
        if clear(a,r,70): HC.append(on(a,z))
    if z<-560: ST+=[on(a,z,21) for a in rng.uniform(0,360,5) if clear(a,r,80) and min(abs(a-150),abs(a-205))>5]
for z in flats[3:]: r=float(tubes_out(z)); SC+=[on(a,z) for a in np.arange(0,360,360/40)+(z%5) if clear(a,r,60)]
# box clips, bolted, one about every 350 mm on every hoop, staggered from row to row
ix=[q for q,_ in BANDS].index; near=lambda a,r,L,w: any(abs((a-b+180)%360-180)*r*PI/180<w for b in L); an=lambda F: math.degrees(math.atan2(F[1,3],F[0,3]))%360
def boxclip():
    o=[(-40.8,.4),(-40.8,6.2),(-40,7),(-29.3,7),(-28,8.6),(-26.4,9.8),(26.4,9.8),(28,8.6),(29.3,7),(40,7),(40.8,6.2),(40.8,.4),(25.6,.4),(25.3,5.9),(-25.3,5.9),(-25.6,.4)]; return prof(o,40)-union([cyl(3.3,30,seg=10,z=-5).translate((x,0,0)) for x in(-35.2,35.2)])
def boxclip_hat():
    o=[(-62,.4),(-62,8),(-61,9),(-45.8,9),(-41.5,29),(-37.5,33),(-35,34),(35,34),(37.5,33),(41.5,29),(45.8,9),(61,9),(62,8),(62,.4),(43.2,.4),(43.2,4),(37.4,4),(36.4,22.3),(34.2,28.5),(30,31.2),(-30,31.2),(-34.2,28.5),(-36.4,22.3),(-37.4,4),(-43.2,4),(-43.2,.4)]; return prof(o,40)-union([cyl(4.4,30,seg=10,z=-5).translate((x,0,0)) for x in(-54.3,54.3)])
BH,BF=[],[]
for z,h in BANDS[3:]:
    r=float(tubes_out(z)); n=17 if abs(z+1737.4)<3 else int(round(2*PI*r/350)); a=np.arange(n)*360/n+(ix(z)%2)*180/n+(5.5 if n==17 else 3); a=a[ix(z)%2::2]; (BH if h else BF).extend(on(q,z) for q in a if clear(q,r,85))
def drop(L,w):
    o=[]
    for F in L:
        b=[an(G) for G in BH+BF if abs(G[2,3]-F[2,3])<45]; r=math.hypot(F[0,3],F[1,3])
        if not near(an(F),r,b,w): o.append(F)
    return o
HC=[F for F in HC if abs(F[2,3]+1737.4)<60]; CL,HC,ST,SC=drop(CL,33),drop(HC,35),drop(ST,32),drop(SC,34); CL,HC,ST,SC,BH,BF=[keep(k,L) for k,L in (('hat-foot-clip',CL),('hoop-straddle-clip',HC),('band-stud',ST),('strap-clip',SC),('band-box-clip',BH),('strap-box-clip',BF))]
m.add('band-box-clip',boxclip_hat(),'stainless',BH,'bolted over the hoop'); m.add('strap-box-clip',boxclip(),'stainless',BF,'bolted over the strap')
for nm,F,h,xb,db in (('box-clip',BH,9,54.3,8),('strap-box-clip',BF,7,35.2,6)): G=[M@T(x,0,h) for M in F for x in(-xb,xb)]; m.add(nm+'-washer',washer(db),'stainless',G); m.add(nm+'-bolt',bolt(db,h-1.5,seg=8),'bolt',[M@T(0,0,db*.14+.03) for M in G])
CL=free(CL); m.add('hat-foot-clip',fc,'tube_inconel',CL,'brazed to the tubes, holds the hoop in place'); m.add('strap-clip',sc,'stainless',SC,'brazed over the strap')
_c=[(45,3.8),(45,6.2),(38.8,6.2),(37.8,22.5),(35.2,29.8),(30.4,33.2)]; _d=[(29.7,31.1),(33.8,28.4),(35.8,22.3),(36.8,3.8)]; m.add('hoop-straddle-clip',prof(_c+mir(_c)+[(-x,h) for x,h in _d[::-1]]+_d,26),'tube_inconel',HC,'holds small lines on the hoop')
m.add('band-stud',union(cyl(4,13,seg=10,z=0),cyl(9,2.2,seg=16)),'bolt',ST); m.add('band-stud-nut',nut(8),'bolt',[M@T(0,0,2.3) for M in ST])
# basket weave of bow-tie fingers under the shell, over the three flat straps
def finger(zw,t=4,nu=5):
    S=[]
    for z,w,h in zw:
        ri=float(tubes_out(z))+h; u=np.linspace(-1,1,nu)*w/2/ri; S.append([(( ri+t)*math.cos(a),(ri+t)*math.sin(a),z) for a in u]+[(ri*math.cos(a),ri*math.sin(a),z) for a in u[::-1]])
    return loft(S[::-1])
NF_=48; f1=finger([(-207,66,6),(-222,64,6),(-250,56,6),(-285,48,6),(-320,48,6),(-343,60,6),(-348,72,6),(-376,74,6),(-380,68,6)]); f2=finger([(-344,66,10.4),(-348,72,10.4),(-376,74,10.4),(-386,68,9.5),(-402,54,6.6),(-425,50,6),(-448,60,6),(-453,75,6),(-477,75,6),(-481,69,6)])
m.add('bow-tie-finger-upper',f1,'stainless',fan(NF_,180/NF_),'spreads the edge of the shell over the straps'); m.add('bow-tie-finger-lower',f2,'stainless',fan(NF_))
SF=[(-261.6,180/NF_,16,10.1),(-363.2,0,21,14.5),(-467.4,0,26,10.1)]; m.add('finger-screw',bolt(7,8,'pan',8),'bolt',[on(o+360*k/NF_+s*math.degrees(w/float(tubes_out(z))),z,h) for z,o,w,h in SF for k in range(NF_) for s in(-1,1)])
# ================================================================ sensor bosses on the shell, data plate
pad=box(35,50,8,1.5); BO=[(304,505),(290,422),(334,422),(352,350),(18,422),(47,505),(76,350),(97,422),(118,505),(142,350),(163,422),(183,505),(214,350),(236,422),(255,505),(277,350),(325,130),(18,130),(92,140),(168,130),(246,140),(340,790),(22,790),(67,790),(112,795),(157,790),(203,790),(248,790),(292,790)]
F=keep('sensor-pad',[on(a,z,0,r=530.2) for a,z in BO]); m.add('sensor-pad',pad,'steel',F); port('sensor',[M@T(0,0,4) for M in F],20,14)
FT=[on(a,z) for a,z in FTA]; FT=[F@T(0,0,3) for F in FT]; FT=keep('tube-boss-saddle',FT); m.add('tube-boss-saddle',box(40,46,5,1.2),'tube_inconel',FT); port('tube-sensor',[M@T(0,0,2.4) for M in FT],15,13)
for n,s,mt in dataplate(110,64,1.4,3): m.add('chamber-'+n,s,mt,on(318,352,0,r=527.6,roll=-90)@T(0,0,0) if 1 else 0)
# ================================================================ return ring at the foot of the tubes
zt,zj=Z_TUBE_END-.2,Z_JOINT; w0,w1=float(wall(zt)),float(wall(zj)); RO=1472; out=[(w0,zt),(1465.5,zt),(RO,zt-9),(RO,zj+2),(RO-2,zj),(w1,zj)]; cav=[(w0+7,zt-7),(1462,zt-7),(RO-6,zt-13),(RO-6,zj+13),(w1-5,zj+13)]; QA=20*TW/2      # joints turned off the y=0 cut
q=rev(out,360,90-.1)-move(rev(cav,360,92),R('z',-1))-union([cyl(8.5,12,seg=10,z=zt-9).translate(tuple(polar(w0+12.7,A0+TW/4+TW/2*k,0))) for k in range(89)]); m.add('return-ring-quarter',q,'stainless',fan(4,QA),'turns the tubes back in pairs')
rp=np.array([[1465,0,zt-.5],[RO+.2,0,zt-9.5],[RO+.2,0,zj+3]]); m.add('return-ring-splice-bead',bead(rp,2),'braze',fan(4,QA)); m.add('return-ring-tube-bead',bead(arc(float(tubes_out(zt))+2.5,0,360,zt+1.5,356)[:-1],4,True,14),'braze')
m.parts=[q for q in m.parts if len(q[3])]; m.save(); print(round(time.time()-t0,1),'s')
