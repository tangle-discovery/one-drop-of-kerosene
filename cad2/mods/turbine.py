"""Turbine of the turbopump: hot-gas ring, nozzle ring, two wheels, stator, seals, casing, support cone, outlet.
Published: pitch radius, blade heights and counts, wheel stations (TURB in the layout). Everything marked # assumed is ours, drawn to fill the look."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('turbine')
C0=T(PX,0,0); B=TURB; rp=B['pitch_r']; Z1,ZS,Z2=B['z1'],B['zs'],B['z2']; W=B['w']; HS=85.65; GA=math.degrees(math.atan2(-GG['d'][1],-GG['d'][0]))%360   # GA: angle of the hot-gas inlet, seen from the pump axis
def A(name,s,mat,angs=(0,),job=''): m.add(name,s,mat,[C0@R('z',a) for a in angs],job)
def G(L,angs=(0,),M=None,prefix='',job=''):
    for n,s,mt in L: A(prefix+n,s if M is None else move(s,M),mt,angs,job)
def rnd(n,start=0,skip=0,also=()):  # n angles round the axis, leaving out those nearer than `skip` to the inlet
    return [a for a in ((start+360*k/n)%360 for k in range(n)) if abs((a-GA+180)%360-180)>=skip and all(abs((a-b+180)%360-180)>=w for b,w in also)]
def holes(n,r,d,z0,z1,start=0): return Manifold.batch_boolean([cyl(d/2,z1-z0,z=z0,seg=10).translate((r*math.cos(t),r*math.sin(t),0)) for t in [math.radians(start+360*k/n) for k in range(n)]],kit_ADD)
kit_ADD=OpType.Add
RAD=np.array([[0,0,1,0],[0,1,0,0],[-1,0,0,0],[0,0,0,1]],float)     # drawing x -> down the axis, y -> round the axis, thickness -> outwards
RZ=np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1]],float)      # drawing x -> outwards, y -> up, thickness -> round the axis
def plate(pts,t,c=0): return move(extr(pts,t,z=-t/2),RZ)
def P(r,deg,z): return polar(r,deg,z)
def row(tag,n,r,zt,zb,d,angs=None,start=0,wire=True,head='hex'):
    a=angs if angs is not None else rnd(n,start)
    A(tag+'-bolt',move(bolt(d,zt-zb+d*1.15,head),T(r,0,zt+d*.14)),'bolt',a); A(tag+'-washer',washer(d).translate((r,0,zt)),'stainless',a); A(tag+'-nut-washer',washer(d).translate((r,0,zb-d*.14)),'stainless',a); A(tag+'-nut',move(nut(d),at((r,0,zb-d*.14),(0,0,-1))),'bolt',a)
    if wire:
        s=360/n; h=d*.55+d*.14; p,q=P(r,0,zt+h),P(r,s,zt+h); u=(q-p)/np.linalg.norm(q-p); S=set(round(x,3) for x in a); b=[x for k,x in enumerate(a) if k%2==0 and round((x+s)%360,3) in S]
        A(tag+'-lockwire',lockwire(p+u*d*.9,q-u*d*.9,.55),'stainless',b)
# ---------------------------------------------------------------- stations
r1i,r1o=rp-B['h1']/2,rp+B['h1']/2; r2i,r2o=rp-B['h2']/2,rp+B['h2']/2; rsi,rso=rp-HS/2,rp+HS/2; ZE=Z1+W/2+3.05   # nozzle exit plane
zF1=190.; zF2=108.; zF3=Z_TURB_OUT; RC=497.3; tC=9.2       # assumed: flange stations of the split casing
# ---------------------------------------------------------------- hot-gas ring with its tapered inlet
Rt,at_,tt=R_TORUS,A_TORUS,7.6; JG=JOINTS['gg-turbine']; LJ=541.; TOR=torus(Rt,at_,120,40).translate((0,0,Z_TORUS))
def cone(k0,k1,r0,r1): return move(cyl(r0,k1-k0,r1,48),at((k0*math.cos(math.radians(GA)),k0*math.sin(math.radians(GA)),Z_TORUS),(math.cos(math.radians(GA)),math.sin(math.radians(GA)),0)))
so=cone(Rt+12,505,64.8,100.3)+cone(504.9,LJ-17,100.3,100.3); si=cone(Rt-3,505,57,91.4)+cone(504.9,LJ+2,91.4,91.4)
shell=(TOR+so)-torus(Rt,at_-tt,120,36).translate((0,0,Z_TORUS))-si-ring(r1o,r1i,ZE-9,Z_TORUS-4,120)
A('hot-gas-manifold',shell,'hot',job='ring that spreads the hot gas round the first wheel')
gf=at((LJ*math.cos(math.radians(GA)),LJ*math.sin(math.radians(GA)),Z_TORUS),(-math.cos(math.radians(GA)),-math.sin(math.radians(GA)),0),(0,0,1)); A('inlet-flange',move(flange(JG['r'],91.4,18,JG['n'],JG['rb'],JG['db']+1),gf),'machined',job='joint to the gas generator elbow')
def ring_line(R0,r0,phi): return [(R0+r0*math.cos(t),0,Z_TORUS+r0*math.sin(t)) for t in np.radians(np.linspace(*phi,30))]
A('manifold-seam-weld',bead(ring_line(Rt,at_+.6,(-17,262)),3.6),'braze',rnd(12,10,15),'joins the pressed sections of the ring')
A('manifold-ring-weld',bead(arc(Rt+at_+.4,GA+16,GA+344,Z_TORUS+3),3),'braze'); A('inlet-girth-weld',bead([gf[:3,3]*1+gf[:3,2]*19.5+101*(math.cos(t)*gf[:3,0]+math.sin(t)*gf[:3,1]) for t in np.linspace(0,2*PI,60)[:-1]],3.2,True),'braze')
# weld where the tapered inlet runs into the ring: march outwards on the cone until it leaves the ring
gi=np.linalg.inv(gf); gu=plate([(97,17.9),(127,17.9),(127,22),(97,62),(86,62)],5)-move(so,gi)
for k in range(9): A('inlet-flange-gusset',move(gu,gf@R('z',10+40*k)),'hot')
ax=np.array((math.cos(math.radians(GA)),math.sin(math.radians(GA)),0)); sd=np.array((-ax[1],ax[0],0)); L=[]
for t in np.linspace(0,2*PI,73)[:-1]:
    for k in np.arange(Rt+12,540,.7):
        r=64.8+(k-Rt-12)/(505-Rt-12)*35.5; q=ax*k+(sd*math.cos(t)+np.array((0,0,1))*math.sin(t))*r
        if math.hypot(math.hypot(q[0],q[1])-Rt,q[2])>at_: break
    L.append(q+(0,0,Z_TORUS))
A('inlet-saddle-weld',bead(L,5.2,True),'braze',job='inlet to ring')
A('inlet-stiffener',plate([(470,Z_TORUS-60),(500,Z_TORUS-94),(504,Z_TORUS-106),(462,Z_TORUS-84),(430,Z_TORUS-82)],7)-TOR-move(so,R('z',-GA)),'hot',[GA],'web between ring and inlet')
# ---------------------------------------------------------------- nozzle ring and vanes
nzo=rev([(r1o+.0,ZE),(r1o,Z_TORUS-20),(483,Z_TORUS-20),(483,224),(500,211),(508,203),(543.5,203),(545,201.5),(545,zF1+1),(544,zF1),(RC+.3,zF1),(RC+.3,204.5),(484.2,205.5),(484.2,ZE)],160)-torus(Rt,at_+.05,120,40).translate((0,0,Z_TORUS))-holes(96,528,13,zF1-2,206,1.875)
nzi=rev([(404,ZE),(r1i,ZE),(r1i,Z_TORUS-60),(404,Z_TORUS-60),(404,266),(396,262),(396,246),(404,242)],140)-torus(Rt,at_+.05,120,40).translate((0,0,Z_TORUS))
FR=ring(700,506,0,215,160); A('nozzle-ring-outer',nzo-FR,'hot',job='outer wall of the nozzle ring'); A('nozzle-ring-flange',nzo^ring(700,506.06,0,215,160),'machined',job='upper casing flange'); A('nozzle-ring-flange-weld',bead(arc(506.5,0,357,206,120),2.6,True),'braze'); A('nozzle-ring-inner',nzi,'machined',job='inner wall of the nozzle ring')
nv=[(-.75,.55),(-.45,.47),(-.2,.33),(.35,.05),(.75,-.45),(.70,-.52),(.2,-.16),(-.3,.05),(-.8,.35),(-.83,.45)]; nv=[(x*I,y*I) for x,y in nv]
A('nozzle-vane',move(extr(nv,B['h1']-.1),T(r1i+.05,0,ZE+.85*I)@RAD),'hot',rnd(B['nn']),'turns the gas on to the first wheel')
A('manifold-turning-vane',plate([(r1i+.05,258),(r1o-.05,258),(r1o-.05,298),(r1i+.05,282)],2.6),'hot',rnd(30,6),'spreads the gas into the nozzle ring'); A('nozzle-ring-weld',bead(arc(484.5,0,355,Z_TORUS-24.5,90),2.6,True),'braze'); A('nozzle-ring-inner-weld',bead(arc(403,0,355,Z_TORUS-74.5,90),2.4,True),'braze')
A('manifold-gusset',plate([(470,206),(523,203),(524,211),(502,280),(493,356),(470,356)],6)-TOR-rev([(r1o,ZE),(r1o,Z_TORUS-20),(483.05,Z_TORUS-20),(483.05,224),(500.05,211),(508,203.05),(560,203.05),(560,170),(RC,170)],160)-move(cyl(9,40,z=-20,seg=16),at((497,0,238),(0,1,0))),'hot',rnd(24,3.75,17),'stiffens the ring against its flange')
# ---------------------------------------------------------------- blades and wheels
def bucket(c,h,camber,th,twist=0):
    N=9; U=[];D=[]
    for i in range(N): s=-1+2*i/(N-1); y=camber*(1-s*s); w=th*(.10+.90*(1-s*s)); U.append((c/2*s,y+w/2)); D.append((c/2*s,y-w/2))
    return extr(U+D[::-1],h,twist=twist,div=4)
def fir(rr,e=0): h=[(3.2,5.2),(6,7.4),(9,4.9),(13,6.3),(16,3.9),(20,4.9),(23.5,2.2)]; return [(rr-d,w+e) for d,w in h]+[(rr-24-e*2,w0) for w0 in ()]+[(rr-d-(e if d>23 else 0),-(w+e)) for d,w in h[::-1]]
def blade(rr,ro,n,zc,camber,th):
    p=2*PI*rr/n; po=2*PI*(ro-3)/n; b=move(bucket(W*.96,ro-rr-2,camber,th,-6),T(rr-1,-camber*.55,zc)@RAD); s=[b,extr(fir(rr),W-1.0,z=zc-W/2+.5),box(4.2,p-.5,W,.7).translate((rr-2.1,0,zc)),box(2.6,po-.45,W*.94,.5).translate((ro-3.3,0,zc))]
    s+=[box(2.6,po-.45,1.3,0).translate((ro-1.6,0,zc+k)) for k in(-11,0,11)]; return union(*s)
A('wheel-1-blade',blade(r1i,r1o,B['n1'],Z1,9.1,5.2),'steel',rnd(B['n1']),'first wheel, 119 blades'); A('wheel-2-blade',blade(r2i,r2o,B['n2'],Z2,9.1,5.0),'steel',rnd(B['n2']),'second wheel, 109 blades')
def disc(zc,rr,n,td):
    w=td/2; c=W/2; q=[(0,zc-w),(rr-60,zc-w*.92),(rr-34,zc-c+.4),(rr-5.5,zc-c+.4),(rr-4.3,zc-c+1.6),(rr-4.3,zc+c-1.6),(rr-5.5,zc+c-.4),(rr-34,zc+c-.4),(rr-60,zc+w*.92),(0,zc+w)]
    s=rev(q,160); f=extr(fir(rr,.15)+[(rr+3,-5.3)]+[(rr+3,5.3)],W+4,z=zc-W/2-2); return s-Manifold.batch_boolean([f.rotate((0,0,360*k/n)) for k in range(n)],kit_ADD)
d1=disc(Z1,r1i,B['n1'],31.75); d2=disc(Z2,r2i,B['n2'],29.21); zd1b,zd1t,zd2b,zd2t=Z1-15.87,Z1+15.87,Z2-14.6,Z2+14.6
for r0,r1 in((104,112),(136,143),(186,200),(232,238),(318,330)): e=1.3 if r0!=186 else 2.4; d2=d2+rev([(r0-1.5,zd2b+.6),(r1+1.5,zd2b+.6),(r1,zd2b-e),(r0,zd2b-e)],140); d1=d1+(rev([(r0-1.5,zd1t-.6),(r1+1.5,zd1t-.6),(r1,zd1t+e),(r0,zd1t+e)],140) if r0>104 else Manifold())     # turned lands, assumed
d2=d2-union(*[rev([(r,zd2b-9),(r+3,zd2b-9),(r+3,zd2b+1.4),(r,zd2b+1.4)],120) for r in(120,212,262,290)])
hb=holes(12,72,15,40,240)+holes(24,160,11,40,240,7.5)
A('wheel-1-disc',d1-hb,'ground',job='first wheel'); A('wheel-2-disc',d2-hb,'ground',job='second wheel')
for tag,zc,rr,n in(('wheel-1',Z1,r1i,B['n1']),('wheel-2',Z2,r2i,B['n2'])): A(tag+'-blade-lock-pin',move(cyl(2.2,9,seg=8)+ball(3.2,8).scale((1,1,.5)),at((rr-28.5,0,zc-W/2+3),(0,0,-1))).translate((0,0,-1.4)),'bolt',rnd(n),'keeps the blade root from sliding')
# curvic coupling between the wheels
def tooth(z0,z1,w0,w1,r0,r1): return Manifold.hull_points(np.array([[r*math.cos(s*w/195),r*math.sin(s*w/195),z] for r in(r0,r1) for z,w in((z0,w0),(z1,w1)) for s in(-1,1)]))
nt=40; hp=PI*195/nt; up=ring(210.8,180.3,ZS+5,zd1b,120)+Manifold.batch_boolean([tooth(ZS+5.5,ZS-4.4,hp*.62,hp*.34,180.5,210.6).rotate((0,0,360*k/nt)) for k in range(nt)],kit_ADD); lo=ring(210.8,180.3,zd2t,ZS-5,120)+Manifold.batch_boolean([tooth(ZS-5.5,ZS+4.4,hp*.62,hp*.34,180.5,210.6).rotate((0,0,360*(k+.5)/nt)) for k in range(nt)],kit_ADD)
A('curvic-coupling-upper',up,'ground',job='toothed face joint that centres the wheels'); A('curvic-coupling-lower',lo,'machined')
# tie bolts to the shaft end, lock plates; clamp bolts of the coupling
A('wheel-spacer',ring(96,48,zd2t,zd1b,64)-holes(12,72,15,90,180),'steel',job='spacer between the wheel hubs')
A('wheel-tie-bolt',bolt(14,zd1t+17-zd2b,'12').rotate((180,0,0)).translate((72,0,zd2b-3)),'bolt',rnd(12),'holds both wheels to the shaft end')
A('tie-bolt-lock-plate',(extr(slab(24,46,6),1.6,holes=[(0,-18.6,7.4),(0,18.6,7.4)])+box(3,16,9,.5).translate((-13.2,0,-3.5))).translate((71,0,zd2b-1.7-1.2)),'stainless',[a+15 for a in rnd(6)],'bent up against the bolt heads')
a24=rnd(24,7.5); A('clamp-nut-lock-plate',(extr(slab(20,58,5),1.4,holes=[(0,-20.95,5.6),(0,20.95,5.6)])+box(2,14,8,.4).translate((-10.4,0,-3))).translate((158.6,0,zd2b-1.45)),'stainless',[a+7.5 for a in a24[::2]],'locks the nuts in pairs'); A('coupling-clamp-bolt',move(bolt(10,zd1t-zd2b+14),T(160,0,zd1t+1.5)),'bolt',a24); A('coupling-clamp-washer',washer(10,1.5).translate((160,0,zd1t)),'stainless',a24); A('coupling-clamp-nut-washer',washer(10,1.4).translate((160,0,zd2b-2.9)),'stainless',a24); A('coupling-clamp-nut',move(nut(10),at((160,0,zd2b-2.9),(0,0,-1))),'bolt',a24)
A('balance-weight',box(16,26,7,1.5).translate((300,0,zd2b-3.2)),'steel',[14,37,122,200,266,331],'trims the balance of the wheel'); A('balance-weight-screw',move(bolt(6,12,'cap'),at((300,0,zd2b-6.6),(0,0,-1))),'bolt',[14,37,122,200,266,331])
A('hub-centre-cap',rev([(0,zd2b-.1),(52,zd2b-.1),(52,zd2b-6),(40,zd2b-13),(18,zd2b-17),(0,zd2b-17)],48),'machined')
# shaft end above the wheels
zl=zd1t+.2; A('shaft-end',rev([(18,zl),(88.9,zl),(88.9,zl+17),(86,zl+19),(70,zl+20),(56,zl+28),(56,454),(54,455.8),(18,455.8)],72)-holes(12,72,14.4,zl-1,zl+16.5),'ground',job='turbine end of the shaft, wheels bolt under it')
A('shaft-sleeve',ring(63.5,56.05,zl+36,440,64)+union(*[ring(65.8,60,z,z+1.6,64) for z in np.arange(zl+44,zl+92,6)]),'ground',job='runs inside the hot-gas seal')
# ---------------------------------------------------------------- stator and seals between the wheels
ns=B['ns']; A('stator-vane',move(bucket(24.2,HS+1,-7.1,3.4),T(rsi-.5,3.6,ZS)@RAD),'hot',rnd(ns),'130 vanes between the wheels')
seg=360/13
def sector(ro,ri,z0,z1,a0,a1,n=12): return extr([tuple(ro*np.array((math.cos(t),math.sin(t)))) for t in np.radians(np.linspace(a0,a1,n))]+[tuple(ri*np.array((math.cos(t),math.sin(t)))) for t in np.radians(np.linspace(a1,a0,n))],z1-z0,z=z0)
s13=rnd(13); A('stator-outer-segment',sector(RC-.4,rso,ZS-13,ZS+13,.12,seg-.12)-sector(RC+5,RC-5,ZS-3,ZS+3,seg/2-1,seg/2+1),'machined',s13,'carries ten vanes'); A('stator-inner-segment',sector(rsi,rsi-9,ZS-13,ZS+13,.12,seg-.12),'machined',s13)
A('stator-key',box(9,15,5.6,.6).translate((RC-.4,0,ZS)),'steel',[a+seg/2 for a in s13],'stops the stator turning')
dia=rev([(228,ZS-9),(236,ZS-9),(244,ZS-5),(360,ZS-5),(372,ZS-13),(rsi-9.1,ZS-13),(rsi-9.1,ZS+13),(384,ZS+13),(378,ZS+5),(244,ZS+5),(236,ZS+9),(228,ZS+9)],140)
A('interstage-diaphragm',dia-holes(26,383,6.4,ZS-20,ZS+20),'machined',job='closes the space between the wheels'); A('diaphragm-rib',plate([(243,ZS-4.9),(365,ZS-4.9),(352,ZS-14),(262,ZS-14)],5),'machined',rnd(26,3)); A('diaphragm-screw',move(bolt(6,20),T(382.5,0,ZS+13)),'bolt',rnd(26))
A('labyrinth-land',ring(227.9,221.8,ZS-20,ZS+20,120),'bronze',job='soft land for the labyrinth fins'); A('labyrinth-sleeve',ring(215,210.9,ZS-28,ZS+28,120)+union(*[rev([(214,z-1.6),(221.2,z-.3),(221.2,z+.3),(214,z+1.6)],120) for z in ZS+np.arange(-3,4)*5.6]),'ground',job='inter-stage labyrinth seal, seven fins')
def honey(ri,ro,z0,z1,n,cell):
    a=360/n; s=sector(ro,ri,z0,z1,.06,a-.06,8); H=[]; dz=cell*.8660; ny=int((z1-z0-3)//dz); da=math.degrees(cell/ri); na=int((a-.4)//da)
    for j in range(ny):
        for k in range(na-(j%2)):
            t=(k+.5+(j%2)*.5+((a/da)-na)*.5)*da; H.append(move(extr(poly(6,cell*.50),ro-ri-1.4+2,z=ri-2),R('z',t)@RAD).translate((0,0,z0+1.5+dz*(j+.5)+(z1-z0-3-ny*dz)/2)))
    return s-Manifold.batch_boolean(H,kit_ADD)
A('honeycomb-strip-1',honey(r1o+.76,484.1,164,205.4,36,5.6),'stainless',rnd(36),'tip seal of the first wheel'); A('honeycomb-strip-2',honey(r2o+.76,503.6,66,107.6,36,5.6),'stainless',rnd(36),'tip seal of the second wheel')
A('tip-seal-carrier',rev([(484.3,155),(RC-.2,152),(RC-.2,204.2),(484.3,204.2)],160),'machined',job='holds the first honeycomb ring')
# ---------------------------------------------------------------- casing
uc=rev([(RC,zF2),(538.6,zF2),(540,zF2+1.4),(540,zF2+10),(538.5,zF2+11.5),(512,zF2+11.5),(RC+tC,zF2+17),(RC+tC,zF1-17),(512,zF1-12),(543.5,zF1-12),(545,zF1-10.5),(545,zF1-1.4),(543.6,zF1),(RC,zF1)],160)-holes(96,528,13,zF1-20,zF1+3,1.875)-holes(90,526,11.6,zF2-2,zF2+14,1)
lc=rev([(503.7,zF2),(538.6,zF2),(540,zF2-1.4),(540,zF2-9.6),(538.5,zF2-11),(518,zF2-11),(512.6,zF2-17),(512.6,60),(RC+tC,52),(RC+tC,zF3+36),(512,zF3+24),(563,zF3+22),(565,zF3+20),(565,zF3+1.5),(563.5,zF3),(RC,zF3),(RC,65.8),(503.7,65.8)],160)-holes(36,541,14.2,zF3-3,zF3+30)-holes(90,526,11.6,zF2-14,zF2+2,1)
FR=ring(700,512.8,-200,300,160); A('casing-upper',uc-FR,'hot',job='casing over the first wheel and the stator'); A('casing-lower',lc-FR,'hot',job='casing over the second wheel')
FR=ring(700,512.86,-200,300,160)
for q in (uc^FR).decompose()+(lc^FR).decompose(): A('casing-flange-ring',q,'machined',job='bright rim that takes the bolts')
PNL=356.25; aS=rnd(12,11.25,17,[(191.25,1)]); aR=[296.25,326.25,86.25,116.25]; nr=lambda a,L: min([abs((a-b+180)%360-180) for b in L]+[999])
a96=rnd(96,1.875); fS=[a for a in a96 if nr(a,aS)<2]; fR=[a for a in a96 if nr(a,aR)<2]; fP=[a for a in a96 if nr(a,[PNL+1.875,PNL+151.875])<.1]; row('nozzle-flange',96,528,203,zF1-12,12,[a for a in a96 if a not in fS+fR+fP])
for q,h in((fS,209),(fR,208),(fP,207)): row('nozzle-flange',96,528,h,zF1-12,12,q,wire=False)     # these also hold the feet of struts, racks and panels
row('casing-flange',90,526,zF2+11.5,zF2-11,11,start=1)
A('casing-flange-gasket',ring(539,533.5,-.5,.5,140).translate((0,0,zF2)),'copper')
A('casing-upper-rib',plate([(RC+tC-1,zF2+13),(530,zF2+11),(514,zF2+30),(512,zF1-32),(530,zF1-12),(RC+tC-1,zF1-14)],5)-rev([(400,60),(RC+tC-.05,60),(RC+tC-.05,zF1-17),(512,zF1-12.02),(600,zF1-12),(600,200),(400,200)],160)-rev([(400,60),(600,60),(600,zF2+11.52),(512,zF2+11.52),(RC+tC-.05,zF2+17),(400,zF2+17)],160),'hot',rnd(60,3)[::2],'stiffens the casing between the flanges')
a45=rnd(45,3); rib=plate([(505,zF2-11.5),(534,zF2-11.05),(534,zF2-15),(524,60),(516,38),(505,38)],5.5)-rev([(400,120),(518,120),(518,zF2-11),(512.55,zF2-17),(512.55,60),(RC+tC-.05,52),(RC+tC-.05,0),(400,0)],160)
TAPS=[10,40,100,150,190,250,305,320]+[q+k for k in(0,150) for q in(288.75,281.25,273.75,266.25,331,335.5,340)]
A('casing-lower-rib',rib,'hot',[a for a in a45 if nr(a,TAPS)>2.3],'stiffens the casing between the flanges')
sk=rev([(RC+tC,44),(515,40),(546,27),(557,6),(562,4),(562,1.5),(555,3),(544,23.5),(514,36),(RC+tC,38)],160); A('casing-skirt',sk,'hot',job='overhanging ring that shades the outlet flange')
A('skirt-weld',bead(arc(RC+tC+2,0,357,46,120),2.4,True),'braze'); A('outlet-flange-gusset',plate([(RC+tC-.5,zF3+24),(512,zF3+24),(554,zF3+22),(554,zF3+28),(522,18),(RC+tC-.5,33)],6)-rev([(400,60),(RC+tC-.05,60),(RC+tC-.05,zF3+36),(512,zF3+24.02),(600,zF3+22),(600,-90),(400,-90)],160),'hot',rnd(36,5),'props the outlet flange')
# ---------------------------------------------------------------- support cone to the pump
JP=JOINTS['pump-turbine']; zj=JP['p'][2]
cw=[(266,441),(267,424),(295,384),(311,340),(334,286),(396,252)]; co=[(396.2,262),(343,294),(320,344),(304,388),(276.5,427),(276,441)]
sc=rev([(238,zj-16),(238,zj-1),(239,zj),(308.5,zj),(JP['r'],zj-1.5),(JP['r'],zj-15),(309,zj-16)],128)+rev(cw+co,128)
sc=sc-ring(287.1,267.9,zj-.8,zj+1,96)-holes(JP['n'],JP['rb'],JP['db']+1,zj-20,zj+3)-Manifold.batch_boolean([move(cyl(21,80,z=-40,seg=24),R('z',22.5*k+4)@at((307.5,0,362),(.94,0,.34))) for k in range(16)]+[move(cyl(13,80,z=-40,seg=20),R('z',22.5*k+15.25)@at((352,0,279),(.45,0,.89))) for k in range(16)],kit_ADD)-holes(24,250,8.6,zj-20,zj-3,7.5)
A('support-cone',sc,'cast',job='carries the turbine from the pump')
A('support-cone-port-rim',move(ring(25,21.1,-2,6.5,24),at((307.5,0,362),(.94,0,.34))).translate((3,0,1)),'machined',[22.5*k+4 for k in range(16)])
A('support-cone-rib',plate([(268,440),(240,440),(262,410),(286,372),(302,335),(322,288),(334,286),(311,340),(295,384),(267,424)],7).translate((-.3,0,0)),'cast',[22.5*k+15.25 for k in range(16)],'stiffens the cone from inside')
# the pump's casting stands right over this bolt circle, so the bolts go up from below
a30=rnd(30); A('pump-joint-gasket',ring(287,268,0,.78,96).translate((0,0,zj-.79)),'copper')
A('pump-joint-bolt',move(bolt(JP['db'],37.4),at((JP['rb'],0,zj-17.7),(0,0,-1))),'bolt',a30,'holds the turbine to the pump'); A('pump-joint-washer',washer(JP['db'],1.65).translate((JP['rb'],0,zj-17.68)),'stainless',a30)
p,q=P(JP['rb'],0,zj-24.4),P(JP['rb'],12,zj-24.4); u=(q-p)/np.linalg.norm(q-p); A('pump-joint-lockwire',lockwire(p+u*10.5,q-u*10.5,.55),'stainless',a30[::2])
# seal cone and hub round the shaft
ic=rev([(66.6,244),(100,244),(100,262),(97,284),(262,428),(262,440-.1),(236,440-.1),(236,430),(228,414),(84,292),(66.6,292)],128)-Manifold.batch_boolean([move(cyl(17,80,z=-40,seg=24),R('z',30*k+7.5)@at((178,0,360),(-.66,0,.75))) for k in range(12)],kit_ADD)-holes(24,250,8.6,420,443,7.5)
A('seal-cone',ic,'cast',job='holds the hot-gas seal round the shaft'); A('seal-cone-rib',plate([(110,302),(236,411),(228,428),(200,414),(112,330)],6)-rev([(66.6,244),(100,244),(100,262),(97,284),(262,428),(262,440),(236,440),(236,430),(228,414),(84,292),(66.6,292)],128),'cast',[30*k+22.5 for k in range(12)]); A('seal-cone-bolt',move(bolt(8,24),at((250,0,427.8),(0,0,-1))),'bolt',rnd(24,7.5)); A('seal-cone-washer',move(washer(8,.9),at((250,0,428),(0,0,-1))),'stainless',rnd(24,7.5))
A('hot-gas-seal-ring',ring(66.5,64.2,250,256,64)-box(80,1.2,20).translate((60,0,253)),'bronze',(0,),'split ring seal'); A('seal-retainer',ring(98,66.8,236,243.9,72)-holes(16,84,6.4,230,250),'machined'); A('seal-retainer-bolt',move(bolt(6,14),at((84,0,236),(0,0,-1))),'bolt',rnd(16))
# diaphragm and heat shields between the first wheel and the cone
A('shield-diaphragm',rev([(100.2,250),(395.6,250),(395.6,244.5),(100.2,244.5)],140)-holes(24,140,7,240,255)-holes(24,330,7,240,255,7.5),'hot',job='closes the space above the first wheel'); A('diaphragm-stiffener',plate([(101,250.1),(322,250.1),(312,260),(250,266),(140,274),(103,266)],5)-ic-sc,'hot',rnd(24,3.75))
for k,z in enumerate((238,231,224)): A(f'heat-shield-plate-{k+1}',rev([(104 if k==0 else 98,z),(372-6*k,z),(378-6*k,z+4),(379.2-6*k,z+3.4),(373-6*k,z-1.2),(104 if k==0 else 98,z-1.2)],120)-holes(24,140,7,z-3,z+3)-holes(24,330,7,z-3,z+3,7.5)-holes(36,236,16,z-3,z+3,5*k),'stainless',job='thin plate that keeps heat from the pump')
for r,s0 in((140,0),(330,7.5)):
    a=rnd(24,s0); A('shield-standoff-stud',cyl(3.3,42,z=214,seg=10).translate((r,0,0)),'bolt',a,'spaces the shield plates')
    for z0,z1 in((238.05,244.4),(231.05,236.7),(224.05,229.7)): A('shield-spacer',ring(6,3.4,z0,z1,12).translate((r,0,0)),'stainless',a)
    A('shield-nut',move(nut(6.4),at((r,0,222.7),(0,0,-1))),'bolt',a); A('shield-nut',nut(6.4).translate((r,0,250.1)),'bolt',a)
# ---------------------------------------------------------------- outlet: tail cone, straightening struts, drains. All assumed
A('tail-cone',rev([(384,60),(384,8),(300,-34),(214,-60),(214,-57),(299,-30.6),(381.2,9.8),(381.2,60)],128)-holes(24,262,20,-70,10,7.5),'hot',job='closes the hub of the outlet'); A('tail-cone-lip',torus(212,4,96,10).translate((0,0,-58.6)),'hot'); A('tail-cone-hoop',ring(381.1,374,52,57,128),'hot')
A('tail-cone-rib',plate([(381.1,48),(381.1,10),(299,-30.5),(226,-53),(226,-44),(300,-12),(362,24),(368,48)],4),'hot',rnd(16,11.25),'stiffens the tail cone')
A('tail-cone-bead',union(*[sweep([(371,0,1.6),(300,0,-34.4),(240,0,-52)],[(-5,-1),(5,-1),(3,2.2),(-3,2.2)],up=(0,1,0))]),'hot',rnd(24),'pressed rib'); A('tail-cone-hoop-weld',bead(arc(300,0,356,-35,90),2.2,True),'braze')
A('tail-cone-seam-weld',bead([(384.6,0,40),(384.8,0,8),(342,0,-13.5),(300,0,-34.8),(222,0,-58.3)],2.2),'braze',[5,95,185,275])
LW=[(492.6+1.6*math.sin(z/17*2*PI),z) for z in np.linspace(-64,-1,23)]; A('outlet-liner',rev(LW+[(r+1.3,z) for r,z in LW[::-1]],140),'hot',job='waved sheet that shields the outlet wall'); A('outlet-liner-clip',box(4.4,18,9,.8).translate((494.9,0,-3)),'stainless',rnd(36,5)); A('outlet-liner-rivet',move(ball(3.4,10).scale((1,1,.55)),at((492.6,0,-3),(-1,0,0))),'bolt',rnd(36,5))
foil=lambda e: [(-26+e*1.6,0),(-20+e*.5,3.4-e),(-8,4.9-e),(8,3.8-e),(26-e*4,.35),(26-e*4,-.35),(8,-3.8+e),(-8,-4.9+e),(-20+e*.5,-3.4+e)]
a16=rnd(16,11.25); A('outlet-strut',move(extr(foil(0),RC-384.2)-extr(foil(1.5),200,z=-20),T(384.1,0,31)@RAD),'hot',a16,'straightens the gas and holds the tail cone')
for r in(385.4,RC-1.6): A('outlet-strut-weld',move(bead([(x*1.05,y*1.25+(.6 if y>0 else -.6 if y<0 else 0),0) for x,y in foil(0)],1.7,True),T(r,0,31)@RAD),'braze',a16)
A('strut-pad',box(5,14,42,1).translate((RC+tC+2.4,0,14)),'machined',a16)
for z in(2,26): A('strut-pad-bolt',move(bolt(8,14),at((RC+tC+4.9,0,z),(1,0,0))),'bolt',a16)
def rad(r,z,M=None): return at((r,0,z),(1,0,0),(0,0,1))
DR=[40,160,300]; A('drain-boss',move(cyl(15,15,13),rad(RC+tC-.6,-12)),'machined',DR,'lets the casing drain'); G(bnut(7),DR,rad(RC+tC+36,-12)@R('x',180),'drain-'); A('drain-plug-cap',move(extr(poly(6,10),9)+cyl(6.9,14,z=-6,seg=12),rad(RC+tC+36,-12)),'stainless',DR)
# ---------------------------------------------------------------- struts between the flange and the ring
p0,p1=np.array((511,0,225.)),np.array((501.5,0,364.)); u=(p1-p0)/np.linalg.norm(p1-p0); Ls=np.linalg.norm(p1-p0)
foot=lambda x0,x1,w,t: box(x1-x0,w,t-.1,1).translate(((x0+x1)/2,0,203.05+t/2))-union(*[cyl(6.5,20,z=198,seg=12).translate((527.72,y,0)) for y in(-17.28,17.28)])
A('strut-clevis',(foot(503,541,60,6)+union(*[(box(16,4.5,24,1).translate((511,y,218))+move(cyl(8,4.5,z=-2.25,seg=20),at((511,y,225),(0,1,0)))) for y in(-6.7,6.7)]))-move(cyl(4.1,40,z=-20,seg=12),at(p0,(0,1,0))),'steel',aS,'foot of the ring support, held by two flange bolts')
A('strut-lug',union(*[(plate([(478,352),(503,353),(511,360),(510,370),(501,375),(474,378)],4.6).translate((0,y,0))) for y in(-7,7)])-TOR-move(cyl(4.1,40,z=-20,seg=12),at(p1,(0,1,0))),'hot',aS,'ears welded to the ring')
eye=lambda: ring(8.6,4.1,-4.35,4.35,20); A('strut-rod-end',move(eye(),at(p0,(0,1,0)))+move(cyl(5.4,34,z=7.5,seg=14),at(p0,u)),'steel',aS); A('strut-rod-end',move(eye(),at(p1,(0,1,0)))+move(cyl(5.4,34,z=7.5,seg=14),at(p1,-u)),'steel',aS)
A('manifold-support-strut',move(rev([(0,30),(7,30),(9,36),(9,Ls-36),(7,Ls-30),(0,Ls-30)],20)+extr(poly(6,11.5),14,z=Ls/2-7)-cyl(5.45,14,z=29,seg=14)-cyl(5.45,14,z=Ls-43,seg=14),at(p0,u)),'stainless',aS,'holds the ring, lets it grow'); 
for p,q in((p0,1),(p1,-1)): A('strut-jam-nut',move(nut(10)-cyl(5.5,30,z=-9,seg=14),at(p+q*u*21,q*u)),'bolt',aS); A('strut-pin',move(bolt(8,27),at(p+(0,-9.9,0),(0,-1,0))),'bolt',aS); A('strut-pin-nut',move(nut(8),at(p+(0,9.9,0),(0,1,0))),'bolt',aS)
# ---------------------------------------------------------------- small tubes: pressure lines (6 in a rack), seal drains (3), vent pipes (2), on both visible sides. Routes assumed
def cp(r,a,z): return tuple(P(r,a,z))
def tang(r,a,z,s=1): t=math.radians(a); return at(P(r,a,z),(-s*math.sin(t),s*math.cos(t),0),(0,0,1))
def radial(r,a,z,s=1): t=math.radians(a); return at(P(r,a,z),(s*math.cos(t),s*math.sin(t),0),(0,0,1))
BK=(0,150); RT=533.; lines=[(6,240,288.75,0),(6,258,281.25,0),(6,276,273.75,0),(6,294,266.25,0),(5,312,270,1),(5,330,285,1)]
for r,z,a,ringtap in lines:
    e=PNL-math.degrees((2+2.95*r)/RT); arcp=[cp(RT,x,z) for x in np.linspace(a+6,e,int((e-a-6)/3.5)+2)]
    if ringtap: b0=499.5; st=b0+2.95*r; pts=[cp(st,a,Z_TORUS),cp(RT,a,Z_TORUS),cp(RT,a+.8,z)] if z<320 else [cp(st,a,Z_TORUS),cp(RT-6,a+1,Z_TORUS-2)]; G(bnut(r),BK,radial(st,a,Z_TORUS,-1),'line-'); A('ring-tap-boss',move(cyl(11,14,9.5),radial(486,a,Z_TORUS))-TOR,'machined',BK)
    else: b0=521.; st=b0+2.95*r; pts=[cp(st,a,62),cp(554,a,62),cp(554,a,z),cp(RT+4,a+2.6,z)]; G(bnut(r),BK,radial(st,a,62,-1),'line-'); A('casing-tap-boss',move(cyl(13,16,11),radial(505.5,a,62)),'machined',BK)
    A('pressure-line',pipe(pts+arcp,r,r-1.2),'stainless',BK,'small line to the service panel'); G(bnut(r),BK,tang(RT,e,z),'line-'); c=PNL+math.degrees(2/RT); A('blanking-cap',move(cyl(r*1.9,r*3.2,seg=16)+cyl(r*2.2,r*.8,seg=16),tang(RT,c,z)),'red',BK,'covers an open end')
    if not ringtap:
        A('line-marker-band',ring(r+.6,r+.02,0,9,16).translate(cp(554,a,152)),'yellow_paint',BK); A('line-marker-band',ring(r+.6,r+.02,0,9,16).translate(cp(554,a,163)),'red',BK)
        G(pclamp(r,9,10,5),BK,at(cp(554,a,92),(0,0,1),-np.array(cp(1,a,0))),'riser-')
sp=plate([(505,203),(552,203),(556,208),(556,340),(548,350),(516,350),(505,330)],4)+(foot(505,549,60,4)-box(200,60,60).translate((527,-32,205))); A('service-panel',sp,'painted_grey',[PNL,PNL+150],'carries the ends of the small lines')
rk=comb([6,6,6,6,5,5][::-1],18,14,22,5); Mr=at((RT,0,285),(0,1,0),(0,0,-1)); G(rk,aR,Mr,'line-rack-'); A('line-rack-post',box(9,14,146,1).translate((517.3,0,276.2))+foot(507,541,60,5),'aluminium',aR,'stands the rack on the flange')
nrm=np.array((.82,0,.572)); q0=np.array((290.5,0,407.))
for a0,a1 in((318,331),(330,335.5),(342,340)):
    r=8; w=554/math.cos(math.radians(a1-335.5)); h=q0+nrm*(8+2.95*r); pts=[cp(h[0],a0,h[2]),cp(h[0]+12,a0,h[2]+7),cp(352,a0,436.5),cp(520,a1,436.5),cp(w,a1,433),cp(w,a1,62),cp(521+2.95*r,a1,62)]
    A('seal-drain-line',pipe(pts,r,6.6,18),'stainless',BK,'drains the space round the shaft seal'); G(bnut(r),[a0,a0+150],at(h,-nrm),'drain-line-'); A('drain-line-boss',move(cyl(15,12,13,20),at(q0-nrm*3,nrm))-rev(cw+co,128),'machined',[a0,a0+150]); G(bnut(r),BK,radial(521+2.95*r,a1,62,-1),'drain-line-'); A('casing-tap-boss',move(cyl(15,16,13),radial(505.5,a1,62)),'machined',BK)
    A('drain-line-bellows',(bellows(8.05,3.2,4,9,.6)+ring(10.5,8.05,-7,1,20)+ring(10.5,8.05,35,43,20)).translate(cp(w,a1,360)),'stainless',BK,'expansion joint')
dk=comb([8,8,8],554*math.tan(math.radians(4.5)),14,21,6)
for z in(230,335,150): G(dk,[335.5,125.5],at((554,0,z),(0,0,1),(0,1,0)),'drain-rack-')
A('drain-rack-bracket',box(2.6,96,34,.8).translate((542.2,0,220.2)),'aluminium',[335.5,125.5]); 
for a0,a1 in((30,25.5),(42,30.5),(186,190.5),(198,195.5)):
    r=12.5; h=q0+nrm*13; pts=[cp(h[0]-.5,a0,h[2]-.3),cp(h[0]+20,a0,h[2]+13),cp(352,a0,439.5),cp(498,a1,439.5),cp(522,a1,430),cp(522,a1,258),cp(494,a1,258)]
    A('seal-vent-pipe',pipe(pts,r,10.8,26),'stainless',job='carries seal leakage out to the nozzle ring'); A('vent-pipe-pad',move(cyl(21,8,seg=24),at(q0-nrm*3,nrm))-rev(cw+co,128),'machined',[a0]); G(bnut(9)[1:2],[a0],at(q0+nrm*5,nrm)@np.diag((1.4,1.4,.9,1)),'vent-pipe-')
    A('vent-pipe-flange',move(flange(27,12.6,8,6,20.5,6.4,1),radial(485.5,a1,258)),'machined'); A('vent-pipe-seat',move(cyl(27,14,seg=32)-cyl(11,40,z=-5,seg=20),radial(471.4,a1,258))-rev([(300,100),(483.02,100),(483.02,400),(300,400)],160),'machined')
    A('vent-pipe-bolt',move(bolt(6,13),T(0,0,8.9)),'bolt') if 0 else m.add('vent-pipe-bolt',bolt(6,13),'bolt',[C0@radial(485.5,a1,258)@M@T(0,0,8.9) for M in around(6,20.5)]); m.add('vent-pipe-washer',washer(6),'stainless',[C0@radial(485.5,a1,258)@M@T(0,0,8.05) for M in around(6,20.5)])
    A('vent-pipe-bellows',(bellows(12.55,5,5.5,8,.8)+ring(16,12.55,-9,1,24)+ring(16,12.55,43,53,24)).translate(cp(522,a1,325)),'stainless',job='expansion joint'); G(pclamp(12.5,12,16,6),(0,),at(cp(522,a1,298),(0,0,1),cp(1,a1+90,0)),'vent-pipe-')
# ---------------------------------------------------------------- thermocouples, leads, plugs with red boots, loom round the ring. Assumed
TC=[(10,18.75),(40,48.75),(100,108.75),(150,161.25),(190,198.75),(250,258.75),(305,311.25),(320,318.75)]; ta=[a for a,_ in TC]; tb=[b for _,b in TC]
A('thermocouple-boss',move(cyl(12,15,10),rad(505.5,62)),'machined',ta,'seat of a temperature probe'); A('thermocouple-gland',move((extr(poly(6,8.6),9)^rev([(0,0),(9,0),(9,7.5),(7,9),(0,9)],20))+cyl(5,14,seg=14),rad(520.4,62)),'stainless',ta); A('thermocouple-probe',move(cyl(2.4,85,seg=10),rad(455,62)),'stainless',ta) if 0 else A('thermocouple-probe',move(cyl(2.4,56,seg=10),rad(484,62)),'stainless',ta)
A('thermocouple-lead-collar',move(cyl(4.6,9,3.8,14),rad(534.5,62)),'stainless',ta)
for a,b in TC:
    s=1 if b>a else -1; h=hose([cp(541,a,62),cp(556,a,63),cp(556,a+s*.6,84),cp(556,b,150),cp(556,b,190)],3,12,False); G(h,(0,),prefix='thermocouple-')
    G(loom([cp(555,b,240),cp(555,b,338),cp(532,b+s*1.5,366),cp(503,b+s*4,384)],3,1.7,20,45),(0,),prefix='thermocouple-')
A('connector-bracket',(box(24,20,2.4,.6).translate((553,0,204.3))+box(2.2,20,22,.6).translate((546.3,0,194.4)))-cyl(7.2,20,seg=20).translate((555,0,195)),'aluminium',tb,'holds the plug on the flange rim'); A('connector-bracket-screw',union(*[move(bolt(4,5,'pan'),at((547.5,y,186.5),(1,0,0))) for y in(-6,6)]),'bolt',tb)
A('receptacle',(rev([(3.05,189),(6,189),(7,192),(7,207.2),(3.05,207.2)],20)+ring(8.6,6.5,199.4,203,20)).translate((555,0,0)),'connector',tb); G(plug(7,24),tb,T(555,0,207.3)); A('plug-boot',rev([(6.2,0),(8,0),(8.4,3),(8.2,11),(6.4,17),(5.6,26),(4.2,27),(4.2,14),(6.05,9)],20).translate((555,0,222)),'boot',tb,'rubber boot over the cable end')
LM=dict(r=497,z=388); 
for a0,a1,sd in((247,343.5,2),(350.5,562,5)):
    G(loom(arc(LM['r'],a0,a1,LM['z'],int((a1-a0)/5)),7,2.9,0,46,('cable','cable','cable_tan','cable'),sd),(0,),prefix='ring-'); n=int((a1-a0)/12); A('loom-clip',move(ring(12,9.4,-6,6,20)+box(20,9,2.4,.4).translate((-15,0,0))+box(3,18,14,.8).translate((-21,0,0)),at((LM['r'],0,LM['z']),(0,1,0),(1,0,0)))-TOR,'boot',list(np.linspace(a0+5,a1-4,n)),'keeps the loom off the hot ring')
A('junction-box',box(32,66,42,3).translate((497,0,388))-TOR,'painted_grey',[347],'gathers the probe wires'); A('junction-box-lid',box(3,60,37,1).translate((514.6,0,388)),'machined',[347]); A('junction-box-screw',move(bolt(4,10,'pan'),at((516.2,0,0),(1,0,0))).translate((0,24,403)) if 0 else union(*[move(bolt(4,10,'pan'),at((516.1,y,388+z),(1,0,0))) for y in(-25,25) for z in(-14,14)]),'bolt',[347])
G([('gland',(extr(poly(6,14),10)+cyl(11.5,17,seg=18))-cyl(8.9,40,z=-9,seg=18),'connector')],(347,),at((497,33.1,388),(0,1,0)),'junction-box-'); G([('gland',(extr(poly(6,14),10)+cyl(11.5,17,seg=18))-cyl(8.9,40,z=-9,seg=18),'connector')],(347,),at((497,-33.1,388),(0,-1,0)),'junction-box-')
# ---------------------------------------------------------------- shields over the ring, ports, plates
sg=[57,80,146.5,169.5,250,273,296,356.5]
for k,(r0,r1,z,w) in enumerate(((326,480,433,11),(342,462,441,10))):
    pl=sector(r1,r0,z,z+1.2,-w,w)+union(*[box(r1-r0-36,5,3,.9).translate(((r0+r1)/2,0,z+1.4)).rotate((0,0,x)) for x in(-w*.6,0,w*.6)]); A('manifold-heat-shield',pl-Manifold.batch_boolean([cyl(3.4,30,z=z-15,seg=10).translate(cp(r,x,0)) for r in(372,436) for x in(-w*.3,w*.3)],kit_ADD),'stainless',sg,'thin plate between the hot ring and the pump')
for r in(372,436):
    zt=Z_TORUS+math.sqrt(at_**2-(r-Rt)**2)
    for x in(-3.15,3.15): aa=[a+x for a in sg]; A('manifold-shield-stud',cyl(3,449-zt+1,z=zt-1,seg=10).translate((r,0,0)),'bolt',aa); A('manifold-shield-spacer',ring(5.6,3.05,434.3,440.9,12).translate((r,0,0)),'stainless',aa); A('manifold-shield-nut',nut(6).translate((r,0,442.3)),'bolt',aa); A('manifold-shield-nut',move(nut(6),at((r,0,432.9),(0,0,-1))),'bolt',aa)
aP=[a for a in rnd(15,9)]; A('inspection-cover',box(7,34,24,1.5).translate((RC+tC+3.2,0,142)),'machined',aP,'covers a look-in port'); A('inspection-cover-bolt',union(*[move(bolt(5,9),at((RC+tC+6.6,y,142+z),(1,0,0))) for y in(-11.5,11.5) for z in(-7,7)]),'bolt',aP); A('inspection-cover-lockwire',union(*[lockwire((RC+tC+9.5,y,137),(RC+tC+9.5,y,147),.4) for y in(-11.5,11.5)]),'stainless',aP)
for a,sd in((326,3),(290,4),(62,6)): G(dataplate(60,25,1.2,sd),(a,),at((Rt+(at_+.8)*math.cos(.26),0,Z_TORUS+(at_+.8)*math.sin(.26)),(math.cos(.26),0,math.sin(.26)),(0,1,0)))
for a,sd in((310,5),(110,7)): G(dataplate(60,25,1.2,sd),(a,),at((512.7,0,80),(1,0,0),(0,1,0)))
m.save()
