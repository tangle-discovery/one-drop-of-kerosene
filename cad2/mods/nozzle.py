"""Nozzle extension: dark outer skin with five pale channel hoops and a heavier rim, 23 rows of long lapped strips inside, held by Z clips. Photographs: LOOK.md item 7."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('nozzle')
import manifold3d
g=np.random.default_rng(7); J=JOINTS['manifold-nozzle']; TS=2.0; TI=1.6                  # sheet thicknesses # assumed
fr=lambda z:(Z_JOINT-z)/(Z_JOINT-Z_EXIT)
W=lambda z: float(wall(z)); Si=lambda z: W(z)+22-9*fr(z)+17*max(0,1-(Z_JOINT-min(z,Z_JOINT))/62)**1.5; S=lambda z: Si(z)+TS          # hot face, inside and outside of the outer skin
RZ=lambda d: R('z',d)
def jit(d,a=.1,b=.4): return T(*g.uniform(-b,b,2),g.uniform(-b,b)*.6)@RZ(d+g.uniform(-a,a))   # small irregular offsets
def gridsolid(secs):
    """solid through 2-D (r,z) outlines standing at given angles: secs=[(deg,outline)...]"""
    n=len(secs); k=len(secs[0][1]); P=np.array([[ (r*math.cos(math.radians(d)),r*math.sin(math.radians(d)),z) for r,z in s] for d,s in secs]).reshape(-1,3); F=[]
    i=np.arange(n-1)[:,None]*k; q=np.arange(k)[None]; l=(q+1)%k; F=np.concatenate([np.stack([i+q,i+l,i+k+l],-1).reshape(-1,3),np.stack([i+q,i+k+l,i+k+q],-1).reshape(-1,3)])
    def cap(s):
        s=np.array(s,float); a=np.sum(s[:,0]*np.roll(s[:,1],-1)-np.roll(s[:,0],-1)*s[:,1]); ix=np.arange(k) if a>0 else np.arange(k)[::-1]; t=ix[np.asarray(manifold3d.triangulate([s[ix]]))]; return t if a>0 else t[:,::-1]
    F=np.vstack([F,cap(secs[0][1])[:,::-1],cap(secs[-1][1])+(n-1)*k]); s=solid(P,F); return s if s.volume()>0 else solid(P,F[:,::-1])
def arcs(sec,a0,a1,step=1.25): n=max(2,int(round((a1-a0)/step))+1); return gridsolid([(d,sec) for d in np.linspace(a0,a1,n)])
def thick(L,t):
    """outline of a sheet of thickness t laid on the left of the polyline L"""
    L=np.array(L,float); d=np.diff(L,axis=0); d/=np.linalg.norm(d,axis=1)[:,None]; N=np.stack([-d[:,1],d[:,0]],1); q=[L[0]+N[0]*t]
    for i in range(1,len(L)-1): v=N[i-1]+N[i]; q.append(L[i]+v*t*2/(v@v)*1.0)
    q.append(L[-1]+N[-1]*t); return np.vstack([L,np.array(q)[::-1]])
def slope(z): return (S(z+15)-S(z-15))/30
def on(deg,z,h=0,roll=0):
    """seat on the outer skin, +z of the part outward, +x up"""
    s=slope(z); n=np.array([1,-s])/math.hypot(1,s); a=math.radians(deg); r=S(z)+h*n[0]; return at((r*math.cos(a),r*math.sin(a),z+h*n[1]),(n[0]*math.cos(a),n[0]*math.sin(a),n[1]),(0,0,1),roll)
def crown(d,i,h=0,x=0):
    """seat on the flat top of hoop i: h above it, x up from its middle"""
    z,w,p,t=WH[i]; M=on(d,z); q=np.array([S(z)+1+p+t,z]); a=math.radians(d); M[:3,3]=(q[0]*math.cos(a),q[0]*math.sin(a),z); return M@T(x,0,h)
def clear(d,z,pad=0):
    """free of the drain line (-60 degrees, another builder's) and of the lettering"""
    e=(d+180)%360-180; return abs(e+60)>2.65+pad and not lettered(e,z,pad)
def lettered(d,z,pad=0): e=(d+180)%360-180; return abs(e+43.5)<11.6+pad and abs(z-ZL)<62
def frame_t(deg,z,h):
    """x round the engine, y outward, z up the skin"""
    M=on(deg,z,h); Q=np.eye(4); Q[:3,1]=M[:3,2]; Q[:3,2]=M[:3,0]; Q[:3,0]=np.cross(Q[:3,1],Q[:3,2]); Q[:3,3]=M[:3,3]; return Q
HOOP=[Z_JOINT-267.6*k for k in range(1,6)]; ZR=Z_JOINT-267.6*6; WH=[(z,38,50,2.5) for z in HOOP]+[(ZR,50,56,3.2)]     # five hoops 38 wide, 50 proud, and the rim
FOOT=11; LB=5; ZL=(HOOP[4]+ZR)/2      # height of the lettering on the skin
def near_hoop(z,q=4): return any(abs(z-h)<w/2+FOOT+q for h,w,_,_ in WH)
# ------------------------------------------------------------- inner hot wall
NR=23; h=np.linspace(33,111,NR); ZT=Z_JOINT-17.0; ZB=Z_EXIT+5; h*=(ZT-ZB)/h.sum(); lowz=ZT-np.cumsum(h); NS=7; SP=360/NS; ncl=12; clips=[]; dots=[]
for k in range(NR):
    b=lowz[k]; a=(ZT if k==0 else lowz[k-1])+(max(8,.14*h[k]) if k else 6); f=fr(b); slot=5-2*f; off=TI+slot; start=(k*1.3 if k<11 else 14+(k-11)*18.7)
    zs=[a,a-.3*(a-b),a-.62*(a-b),b+6]; ri=lambda z: W(z)+off*(z-b)/(a-b)
    for j in range(NS):
        p=g.uniform(0,6.28,4); A=g.uniform(.9,1.7); L=SP+.75; st=sorted(set(np.round(np.concatenate([np.arange(0,L-1.2,1.5),[L-1.12,L-1.02,L]]),3)))      # last degree steps inward and laps the next strip
        def sec(d,k=k):
            dz=A*(math.sin(d*.33+p[0])+.6*math.sin(d*.91+p[1])); dr=.8*math.sin(d*.27+p[2])+.45*math.sin(d*.77+p[3])+(-(TI+.7) if d>L-1.05 else 0)
            w=lambda z: ((a-z)/(a-b))**2; inn=[(ri(z)+(dr*w(z) if d<=L-1.05 else dr),z+dz*w(z)) for z in zs+[b]]; out=[(r+TI,z) for r,z in inn[:-1]]; r,z=inn[-1]
            return inn+[(r+2*TI,z),(r+2*TI,z+5),(out[-1][0],z+5.6)]+out[::-1]
        m.add('inner-strip',gridsolid([(d,sec(d)) for d in st]),'shingle',jit(start+j*SP,.08,.3),job='lapped strip of the hot wall')
    zc=a-.36*(a-b); ro=lambda z: ri(z)+TI; w=9; t=1.5
    m.add('strip-clip',arcs([(ro(zc+w),zc+w),(ro(zc+w)+t,zc+w),(ro(zc)+t,zc),(Si(zc),zc),(Si(zc-w),zc-w),(Si(zc-w)-t,zc-w),(Si(zc-t)-t,zc-t),(ro(zc-t),zc-t)],-.42,.42,.84),'stainless',[RZ(start+j*SP+(q+.5)*SP/ncl) for j in range(NS) for q in range(ncl)],job='holds the strip off the skin')
    A=[start+j*SP+(q+.5)*SP/ncl for j in range(NS) for q in range(ncl)]; clips.append((zc,A))
    for d in A:
        for e in(-.24,.24): c,s=math.cos(math.radians(d+e)),math.sin(math.radians(d+e)); z=zc+4.5; dots.append(at((ri(z)*c,ri(z)*s,z),(-c,-s,0)))
SPOT=rev([(0,-.4),(3.6,-.4),(3.4,.35),(2.0,.95),(0,1.0)],8); WELD=rev([(0,-1.7),(4.4,-1.7),(4.2,.35),(2.4,1.05),(0,1.1)],8)
m.add('strip-spot-weld',SPOT,'shingle',dots,job='clip foot welded to strip')
# line of dark slots just under the ring where the tubes end
r0=W(Z_JOINT); seg=arcs([(r0+1,Z_JOINT-1),(r0+3.4,Z_JOINT-1),(W(ZT-4)+6.6,ZT-4),(W(ZT-4)+4.2,ZT-4)],0.05,14.95)
seg=seg-union([move(extr(slab(25.4,10,3),40,z=-20),at((r0*math.cos(math.radians(q)),r0*math.sin(math.radians(q)),Z_JOINT-9.2),(math.cos(math.radians(q)),math.sin(math.radians(q)),0),(0,0,1),90)) for q in np.arange(.75,15,1.5)])
m.add('slot-ring-segment',seg,'hot',[jit(15*k,.02,.15) for k in range(24)],job='row of slots over the first strip')
m.add('slot-ring-splice',arcs([(r0+3.6,Z_JOINT-1.4),(r0+5.2,Z_JOINT-1.4),(r0+5.4,Z_JOINT-3.4),(r0+3.8,Z_JOINT-3.4)],-.6,.6,.6),'stainless',[RZ(15*k) for k in range(24)])
# ------------------------------------------------------------- outer skin
edge=[Z_JOINT-6]+HOOP+[Z_EXIT+22]; NP=12; spots=[]
for b in range(6):
    oo=-3 if b==LB else 0      # this row of seams is shifted so that the lettering stands on one plain panel
    zt,zb=edge[b]+(7 if b else 0),edge[b+1]-(7 if b<5 else 0); zz=np.linspace(zt,zb,7)
    for v in range(3):
        L=30.5; sk=[]; x=1.0
        while x<27 and not(b==LB and v==1): sk.append((x,g.choice([.5,.8,1.1]))); x+=g.uniform(1.1,2.9)                          # fine upright streaks # assumed
        if not sk: sk=[(x,0) for x in np.arange(1.2,28,1.25)]
        st=[(0,0)]+[q for x,e in sk for q in ((x,0),(x+.14,e),(x+.5,e),(x+.64,0))]+[(28.7,0),(28.9,TS+.3),(L,TS+.3)]
        lift=.35*(b%2)
        m.add('skin-panel',gridsolid([(d,[(Si(z)+e+lift,z) for z in zz]+[(S(z)+e+lift,z) for z in zz[::-1]]) for d,e in st]),'shingle',[jit(30*k+oo+5,.03,.2) for k in range(v,NP,3)],job='outer skin')
    bay=[z for z in np.arange(edge[b]-(32 if b else 62),edge[b+1]+30,-24)]
    for k in range(NP):
        d=30*k+oo+5
        for z in bay: 
            if not near_hoop(z): spots+=[on(d-1.0,z,TS+.4),on(d+.15,z,TS+.4)]
    # narrow raised sheets between the seams: the fine upright streaks # assumed
    ZA,ZC=edge[b]-(24 if b else 60),edge[b+1]+(24 if b<5 else 60); zz=np.linspace(ZA,ZC,5)
    for k in range(NP):
        for lo,hi in((6.0,19.0),(21.0,33.6)):
            x=lo+g.uniform(0,.5)
            while x<hi:
                w=float(g.choice([.28,.4,.55,.9,1.5],p=[.3,.25,.2,.15,.1])); 
                if x+w>hi: break
                if not(b==LB and lettered(30*k+oo+x+w/2,ZL,w/2)): tz=1.3+g.choice([0,.5]); m.add('streak-panel',arcs([(S(z)+1.1,z) for z in zz]+[(S(z)+tz+.6,z) for z in zz[::-1]],0,w,.75),'shingle',RZ(30*k+oo+x),job='upright sheet on the skin')
                x+=w+g.uniform(.35,1.5)
    # upright splice straps between the laps
    za,zc=edge[b]-(27 if b else 58),edge[b+1]+(28 if b<5 else 60); zz=np.linspace(za,zc,6)
    m.add('splice-strap',arcs([(S(z)+1.0,z) for z in zz]+[(S(z)+3.0,z) for z in zz[::-1]],-.72,.72,.72),'shingle',[jit(30*k+oo+20,.12,.2) for k in range(NP) if not(b==LB and k==10)],job='covers an upright seam')
    for k in range(NP):
        if b==LB and k==10: continue
        for z in np.linspace(za-9,zc+9,12): spots+=[on(30*k+oo+20+e,z,3.0) for e in(-.45,.45)]
for zc,A in clips:
    for z in (zc-5,):
        if not near_hoop(z,2) and z<Z_JOINT-62 and z>Z_EXIT+40: spots+=[on(d+e,z,1.7) for d in A for e in(-.25,.25)]
m.add('skin-spot-weld',WELD,'shingle',[M for M in spots if not lettered(math.degrees(math.atan2(M[1,3],M[0,3])),M[2,3])],job='rows of welds in the skin')
# ------------------------------------------------------------- hoops and rim
def hat(z,w,p,t,lift=.4,feet=True,cham=5):
    s=lambda q: S(q)+lift+.6; hi,lo=z+w/2,z-w/2; F=FOOT if feet else 0; top=max(s(hi),s(lo))+p
    L=([(s(hi+F),hi+F)] if feet else [])+[(s(hi),hi),(s(hi)+p-cham,hi),(s(hi)+p,hi-cham),(s(lo)+p,lo+cham),(s(lo)+p-cham,lo),(s(lo),lo)]+([(s(lo-F),lo-F)] if feet else []); q=np.array(L); o=thick(q,t); 
    return o
RIV=rev([(0,-1),(3.4,-1),(3.4,.4),(2.5,1.9),(0,2.4)],10); hs=[]; cr=[]
for i,(z,w,p,t) in enumerate(WH):
    m.add('rim-channel' if i==5 else 'hoop-channel',arcs(hat(z,w,p,t),.12,59.88,1.25),'hot',[jit(60*k+8*i,.03,.4) for k in range(6)],job='stiffens the skin')
    n=300
    for e in(1,-1):
        zf=z+e*(w/2+FOOT*.55); hs+=[on(360*k/n,zf,1.0+t+.2) for k in range(n)]
    # splice saddles over the hoop joints
    zq=[z+w/2+t+.4,z-w/2-t-.4]; s=lambda q:S(q)+1; c=5
    L=[(s(zq[0])+9,zq[0]),(s(zq[0])+p-c+2,zq[0]),(s(zq[0])+p+t+.4,zq[0]-c-1),(s(zq[1])+p+t+.4,zq[1]+c+1),(s(zq[1])+p-c+2,zq[1]),(s(zq[1])+9,zq[1])]
    m.add('hoop-splice',arcs(thick(L,2.2),-2.3,2.3,1.15),'hot',[RZ(60*k+8*i) for k in range(6)],job='joins two hoop lengths')
    for k in range(6):
        for e in(-1.6,-.65,.65,1.6):
            for x in(-w*.24,w*.24): cr.append(crown(60*k+8*i+e,i,2.7,x))
m.add('hoop-spot-weld',SPOT,'hot',hs,job='dotted line along each edge of a hoop')
m.add('splice-washer',washer(6),'bolt',cr); m.add('splice-bolt',bolt(6,8,seg=8),'bolt',[M@T(0,0,.9)@RZ(g.uniform(0,60)) for M in cr],job='holds the splice')
# square tabs with one hole: 14 round on the upper four hoops, 56 on the fifth and the rim
tab=extr(slab(32,32,3,3),4,holes=[(3,0,5.5)]); tabs=[]; tr=[]
for i,(z,w,p,t) in enumerate(WH):
    n=14 if i<4 else 56
    for k in range(n):
        d=360*(k+.5)/n+3; 
        if min(abs((d-8*i)%60),60-abs((d-8*i)%60))<2.9: d+=2.6
        M=crown(d,i,.1,w/2+1)@R('z',g.uniform(-2,2)); tabs.append(M); tr+=[M@T(-11,y,4) for y in(-10,10)]
m.add('hoop-tab',tab,'hot',tabs,job='square tab with one hole'); m.add('tab-rivet',RIV,'bolt',tr)
# ------------------------------------------------------------- rolled lip at the exit
cz,Rr=Z_EXIT+13.4,12.4; ze=Z_EXIT+58; r1=lambda z: Si(z)-2.3
roll=[(r1(ze),ze),(r1(cz+6),cz+6)]; c0=r1(cz)+Rr; roll+=[(c0+Rr*math.cos(a),cz+Rr*math.sin(a)) for a in np.radians(np.linspace(180,475,15))]
m.add('exit-lip',arcs(thick(roll,2.0),.1,29.9,1.25),'hot',[jit(30*k+12,.03,.25) for k in range(12)],job='rolled edge at the exit')
sl=[(c0+(Rr+.5)*math.cos(a),cz+(Rr+.5)*math.sin(a)) for a in np.radians(np.linspace(190,440,13))]
m.add('lip-joint-sleeve',arcs(thick(sl,-1.4),-.8,.8,.8),'hot',[RZ(30*k+12) for k in range(12)],job='covers the joint in the lip')
m.add('lip-rivet',RIV.scale((.8,.8,.8)),'bolt',[on(360*k/240,z,.6) for k in range(240) for z in (Z_EXIT+31,)],job='lip to skin')
zs=Z_EXIT+27; m.add('exit-spacer',arcs([(W(zs)+TI+1.2,zs+7),(W(zs)+TI+2.6,zs+7),(W(zs)+TI+2.8,zs-5),(Si(zs-6)-2.6,zs-6),(Si(zs-7.5)-2.6,zs-7.5),(W(zs-7.5)+TI+1.4,zs-7.5)],-.35,.35,.7),'stainless',[RZ(360*k/84+start) for k in range(84)],job='keeps the exit gap even')
# ------------------------------------------------------------- top flange and joint
FT=14; zf=Z_JOINT-2; ri0=S(Z_JOINT-20)+1.2; fl=move(flange(J['r'],ri0,FT,J['n'],J['rb'],J['db']+1.2),T(0,0,zf-FT))
m.add('top-flange',fl,'machined',job='bolts to the exhaust manifold')
m.add('joint-gasket',move(flange(J['r']-3,ri0+2,2,J['n'],J['rb'],J['db']+1.5,c=.2),T(0,0,zf)),'copper')
zk=np.linspace(zf-FT+.2,Z_JOINT-52,5); sk=[(S(z)+1.3,z) for z in zk]+[(S(z)+4.3,z) for z in zk[::-1]]
m.add('flange-skirt',arcs(sk,.05,59.95),'hot',[RZ(60*k) for k in range(6)],job='ties the flange to the skin')
m.add('skirt-rivet',RIV,'bolt',[on(360*(k+.5*q)/180,z,4.2) for k in range(180) for q,z in enumerate((Z_JOINT-32,Z_JOINT-45))])
zt=zf-FT-.1; rs=S(zt)+4.4; gus=extr([(rs,0),(J['r']-5,0),(J['r']-5,-11),(S(zt-32)+12,-32),(S(zt-32)+4.4,-32)],5,holes=[(1528.4,-7.9,2.6)],z=-2.5)
m.add('flange-gusset',move(move(gus,at((0,0,0),(0,-1,0),(1,0,0))),T(0,0,zt)),'hot',[RZ(360*(k+.5)/J['n']+g.uniform(-.08,.08)) for k in range(J['n'])],job='stiffens the flange')
gb=[(rs+2,0,0),(J['r']-7,0,0)]; m.add('gusset-weld',move(bead([(rs+1,3,zt-1),(J['r']-8,3,zt-1)],2.2),np.eye(4)),'braze',[RZ(360*(k+.5)/J['n']) for k in range(J['n'])])
UP=12      # thickness of the manifold's own flange above the joint plane
pos=[polar(J['rb'],360*k/J['n'],zf-FT) for k in range(J['n'])]; dn=[at(p,(0,0,-1),(math.cos(math.radians(4*k)),math.sin(math.radians(4*k)),0)) for k,p in enumerate(pos)]
m.add('joint-washer',washer(J['db']),'bolt',dn+[at((p[0],p[1],Z_JOINT+UP)) for p in pos]); tw=J['db']*.14
bb=bolt(J['db'],FT+2+UP+tw*2+J['db'],'12',10)-move(cyl(.9,40,seg=6,z=-20),at((0,0,J['db']*.62),(1,0,0)))
m.add('joint-bolt',bb,'bolt',[M@T(0,0,tw)@RZ(g.uniform(0,60)) for M in dn],job='holds the extension on')
m.add('joint-nut',nut(J['db']),'bolt',[at((p[0],p[1],Z_JOINT+UP+tw))@RZ(g.uniform(0,60)) for p in pos])
a,b=[polar(J['rb']+s*J['db']*.70,q,zf-FT-tw-J['db']*.62) for s,q in((1,0),(-1,4))]; a=polar(J['rb']+7.9,.12,a[2]); b=polar(J['rb']-6,3.7,b[2])
m.add('joint-lockwire',lockwire(a,b,.5),'stainless',[RZ(8*k) for k in range(45)],job='ties bolt heads in pairs')
m.add('seal-strip',arcs(thick([(Si(Z_JOINT-30)-.4,Z_JOINT-30),(Si(Z_JOINT-9)-.4,Z_JOINT-9),(Si(Z_JOINT)-2.2,Z_JOINT-2.4),(Si(Z_JOINT)-.6,Z_JOINT-.9)],.9),.1,14.9),'stainless',[jit(15*k+7,.02,.05) for k in range(24)],job='closes the joint inside the bolts')
# ------------------------------------------------------------- small fittings on the skin
tubeat=lambda d,z: polar(S(z)+65.2,d,z)
fit=[]; bz=[(HOOP[i]+HOOP[i+1])/2 for i in range(4)]
for q,(d,zi) in enumerate([(-104,1),(-22,2),(31,0),(76,3),(128,1),(171,2),(214,0),(258,3)]):
    z=bz[zi]; rp=65.2
    for e,dz in((-.34,0),(.34,-46)):
        M=on(d+e*1.05,z+dz,0); fit.append(M); top=Z_JOINT-86; zz=[z+dz]+[h for h in HOOP if h>z+dz][::-1]+[top]
        P=[M[:3,3]+M[:3,2]*20]+[tubeat(d+e,x) for x in ([z+dz]+[h for h in HOOP if h>z+dz][::-1]+[top])]
        m.add('sense-tube',pipe(P,4.2,2.6,16,15),'stainless',job='small tube from a boss on the skin'); E=at(P[-1],P[-1]-P[-2]); m.group(bnut(4.2),E,'tube-'); m.add('tube-cap',extr(poly(6,6.6),12)+cyl(7.4,2,seg=16),'red',E@T(0,0,12.4))
    for h0 in [h for h in HOOP if h>z-10]+[Z_JOINT-120]:
        F=frame_t(d,h0,0); F[:3,3]=tubeat(d,h0); pitch=2*.34*math.radians(1)*S(h0); L=[x for x in comb([4.2,4.2],pitch,14,20,5) if x[0]!='block-nut']; m.group(L,F,'tube-')
        if h0==Z_JOINT-120: 
            M=on(d,h0,0); m.add('tube-stand',union(box(26,66,3,.6,True),box(3,60,51.5,.6,True),box(16,66,2.4,.6).translate((0,0,52))),'stainless',M@T(0,0,.8),job='carries the tube block'); m.add('stand-rivet',RIV,'bolt',[M@T(x,y,3.8) for x in(-9,9) for y in(-26,26)])
boss=rev([(0,-1),(25,-1),(25,3),(17,5),(16,14),(14.5,15.5),(0,15.5)],24)+extr(poly(6,12),7,z=15); m.add('sense-boss',boss,'machined',fit,job='measuring point'); m.add('boss-weld',bead(arc(25,0,345,1.2,24),2,True),'braze',fit)
m.group([(n,s,k) for n,s,k in bnut(4.2)],[M@T(0,0,29) for M in fit],'boss-')
# studs with round caps, for lagging
LG=[on(d+o,z,1.4) for z,o in((HOOP[1]+78,0),(ZR+92,-22)) for d in(-52,38,128,218)]; BZ={-104:1,-22:2,31:0,76:3,128:1,171:2,214:0,258:3}
by=lambda d,z: any(abs((d-a+180)%360-180)<1.35 and z>bz[q]-80 for a,q in BZ.items())
st=[]
for b in range(6):
    za,zb=edge[b],edge[b+1]
    for f in(.30,.70):
        z=za+(zb-za)*f-(18 if b==0 and f<.5 else 0); n=36
        for k in range(n):
            d=10*k+(5 if f>.5 else 0)+2.4+g.uniform(-.12,.12)
            if min((d-5)%30,30-(d-5)%30)<1.6 or min((d-20)%30,30-(d-20)%30)<1.4: d+=2.2
            M=on(d,z,.6)
            if clear(d,z) and not by(d,z) and all(np.linalg.norm(M[:3,3]-F[:3,3])>78 for F in LG): st.append(M)
m.add('lagging-stud',cyl(2.4,20,seg=8)+cyl(6,3.4,seg=12,z=-1.4),'bolt',st,job='held insulation'); m.add('stud-cap',rev([(2.5,0),(12.5,0),(12.5,.9),(9,1.5),(5,2.6),(2.5,2.6)],18),'stainless',[M@T(0,0,13+g.uniform(-1.5,1.5))@R('x',g.uniform(-3,3)) for M in st])
# repairs: riveted patches
for d,z,w,hh in((-38,bz[1]+20,250,120),(-71,bz[3]+4,190,140),(47,bz[2]-6,220,110),(152,bz[0],200,130)):
    ha=math.degrees(w/2/S(z)); zz=np.linspace(z+hh/2,z-hh/2,4); p=arcs([(S(x)+1.5,x) for x in zz]+[(S(x)+3.6,x) for x in zz[::-1]],-ha,ha,1.0)^move(extr(slab(hh,w,16),60,z=-30),on(0,z)); m.add('repair-patch',p,'shingle',RZ(d),job='riveted patch over the skin')
    P=[(x,s*(w/2-9)) for x in np.linspace(-hh/2+14,hh/2-14,6) for s in(-1,1)]+[(s*(hh/2-9),y) for y in np.linspace(-w/2+20,w/2-20,10) for s in(-1,1)]; A=[]
    for x,y in P: A.append(on(d+math.degrees(y/S(z)),z+x,3.4))
    m.add('patch-rivet',RIV,'bolt',A)
# handling lugs above the second hoop and on the skin over the rim
lug=extr([(0,-34),(0,34),(26,26),(44,14),(52,0),(44,-14),(26,-26)],13,holes=[(31,0,11)],z=-6.5); lug=move(lug,at((0,0,0),(1,0,0),(0,0,1))); foot=box(70,92,5,1.2,True)-union([cyl(5.4,20,seg=10,z=-5).translate((x,y,0)) for x in(-26,26) for y in(-36,36)]); web=union([move(extr([(0,6),(0,26),(26,6)],6,z=-3),at((0,y,4.5),(0,1,0),(0,0,1))) for y in(-15,15)]); web=web+web.mirror((1,0,0))
m.add('handling-lug',union(foot,lug.translate((0,0,4)),web),'steel',LG,job='lifting eye'); m.add('lug-bolt',bolt(10,8),'bolt',[M@T(x,y,6.4) for M in LG for x in(-26,26) for y in(-36,36)]); m.add('lug-washer',washer(10),'bolt',[M@T(x,y,5) for M in LG for x in(-26,26) for y in(-36,36)])
for d,z in((-31,bz[0]+24),(-19,bz[3]+30)): m.group(dataplate(84,46,seed=int(z)%9),on(d,z,3.0,-90+g.uniform(-2,2)))
# small ribs under the hoops # assumed
rib=extr([(0,0),(30,0),(30,-3),(3,-34),(0,-34)],4,z=-2); rb=[]
for i,(z,w,p,t) in enumerate(WH[:5]):
    zu=z-w/2-FOOT-.6
    for k in range(48):
        d=7.5*k+3.1
        if min(abs((d-8*i)%60),60-abs((d-8*i)%60))>2.8 and clear(d,zu-20) and all(abs((d-q+180)%360-180)>1.2 for q in(-104,-22,31,76,128,171,214,258)): s0=slope(zu); a=math.radians(d); M=on(d,zu-17,1.9); rb.append(M)
rib=extr([(17,0),(17,30),(13,30),(-17,4),(-17,0)],4,z=-2); rib=move(rib,at((0,0,0),(0,-1,0),(1,0,0)))+box(34,18,2,.4).translate((0,0,0)); m.add('hoop-rib',rib,'hot',rb,job='props the hoop off the skin'); m.add('rib-rivet',RIV,'bolt',[M@T(-9,y,1) for M in rb for y in(-5.4,5.4)])
# lettering, painted on the skin letter by letter
HL=.5+max((S(ZL+q)-S(ZL)-slope(ZL)*q)/math.hypot(1,slope(ZL)) for q in range(-52,53,4))+.35; print('lettering stands',round(HL,2),'mm off the skin line'); tx=text('MODEL F-1',100,.5); b0=tx.bounding_box(); wd=math.degrees((b0[3]-b0[0])/2/S(ZL)); print('lettering half width, degrees',round(wd,2))
for q in tx.decompose():
    c=q.bounding_box(); cx=(c[0]+c[3])/2; m.add('stencil-letter',q.translate((-cx,0,0)),'stencil',on(-43.5+math.degrees(cx/S(ZL)),ZL,HL,-90),job='name painted on the bell')
m.save()
