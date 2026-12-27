"""Turbine exhaust duct with the heat exchanger inside it. Both joints come from layout; between them the path follows photographs: a calm sheet cone, then a bare bellows 500 long with 17 folds; coil counts, bands, brackets, clamps and leads are # assumed."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from kit import _caps; from layout import *; m=Mod('hx',cut='y:0')
from scipy.interpolate import PchipInterpolator as PCH
import time; T0=time.time()
rad=np.radians; N_WAVES=17
# ------------------------------------------------ the shell surface: a = angle round the duct from +x, s = height of the section centre, off = distance outside the skin
_Q=np.array([HX[0],HX[1],(-430.,1293.,494.),(-620.,1336.,414.),(-792.,1381.5,338.),(-805.,1385.,335.),HX[5],HX[6]],float)[::-1]; Z0,Z1=Z_TURB_OUT,-1435.1; _x=PCH(_Q[:,0],_Q[:,1]); _r=PCH(_Q[:,0],_Q[:,2])
SB0,SB1=-805.0,-1300.0                              # bellows ends
_xb0,_xb1=float(_x(SB0)),float(_x(SB1)); TB=math.degrees(math.atan2(_xb1-_xb0,SB0-SB1))
_t=PCH([-1435,-1405,-1300,-805,-620,-430,-260,-68],[0,0,TB,TB,12,6,0,0]); RB=float(_r(SB0))
def cx(s): s=np.asarray(s,float); return np.where((s<=SB0)&(s>=SB1),_xb0+(_xb1-_xb0)*(s-SB0)/(SB1-SB0),_x(np.clip(s,-1435.1,-68.6)))
def rr(s): s=np.asarray(s,float); return np.where((s<=SB0)&(s>=SB1),RB+(float(_r(SB1))-RB)*(s-SB0)/(SB1-SB0),_r(np.clip(s,-1435.1,-68.6)))
CLR=24.
def S(a,s,off=0.,clamp=True):
    a,s,off=np.broadcast_arrays(np.asarray(a,float),np.asarray(s,float),np.asarray(off,float)); t=rad(_t(np.clip(s,-1435,-68))); c=(rr(s)+off)*np.cos(rad(a)); x=cx(s)+c*np.cos(t); z=s+c*np.sin(t); y=(rr(s)+off)*np.sin(rad(a))
    if clamp: L=outside(np.clip(z,-2200,900))+CLR-off; w=7.; u=np.clip((x-L)/w,-60,60); x=np.where((s<-380)&(s>-860),L+w*np.logaddexp(0,u)+np.maximum(0,(x-L)-60*w),x)      # relieved flat where the duct passes the chamber bands
    return np.stack([x,y,z],-1)
def F(a,s,off=0.,roll=0):
    """placement on the surface: +z outward, +x up the duct"""
    p=S(a,s,off); du=S(a,s+2,off)-S(a,s-2,off); da=S(a+.4,s,off)-S(a-.4,s,off); n=np.cross(da,du); n=n if n@(p-S(a,s,off-10))>0 else -n; return at(p,n,du,roll)
def ex(a,s): return (S(a,s,10,False)-S(a,s,0,False))/10       # radial direction inside the section plane
def axis(s): t=rad(float(_t(s))); return at((float(cx(s)),0,s),(-math.sin(t),0,math.cos(t)),(1,0,0))      # section frame: +z up the duct, +x outward at a=0
def rv(prof,a0=0,a1=360,step=5.,clamp=True):
    """solid swept round the duct: prof = closed outline of (s,off)"""
    P=np.array(prof,float); A=np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1]); P=P if A>0 else P[::-1]; full=abs(a1-a0-360)<1e-6; n=max(1,int(round(abs(a1-a0)/step))); ang=np.linspace(a0,a1,n+1); ang=ang[:-1] if full else ang; k=len(ang); q=len(P)
    W=S(ang[:,None],P[None,:,0],P[None,:,1],clamp).reshape(-1,3); i=np.arange(k if full else k-1)[:,None]*q; j=((np.arange(k if full else k-1)+1)%k)[:,None]*q; u=np.arange(q)[None]; v=(u+1)%q
    f=np.concatenate([np.stack([i+u,j+v,i+v],-1).reshape(-1,3),np.stack([i+u,j+u,j+v],-1).reshape(-1,3)])
    if not full: c=_caps(P); f=np.vstack([f,c,c[:,::-1]+(k-1)*q])
    o=solid(W,f); return o if o.volume()>0 else solid(W,f[:,::-1])
def tube(P,ro,ri,k=10):
    """hollow tube straight from a grid (no boolean)"""
    P,t_,X,Y=frames(P); n=len(P); q=2*PI*np.arange(k)/k; W=np.concatenate([(P[:,None]+r_*(np.cos(q)[None,:,None]*X[:,None]+np.sin(q)[None,:,None]*Y[:,None])).reshape(-1,3) for r_ in(ro,ri)]); N=n*k; i=np.arange(n-1)[:,None]*k; u=np.arange(k)[None]; v=(u+1)%k
    o=np.concatenate([np.stack([i+u,i+v,i+k+v],-1).reshape(-1,3),np.stack([i+u,i+k+v,i+k+u],-1).reshape(-1,3)]); u=np.arange(k); v=(u+1)%k; e=(n-1)*k
    cap=np.concatenate([np.stack([u,N+v,v],-1),np.stack([u,N+u,N+v],-1)]); c2=np.concatenate([np.stack([e+u,e+v,N+e+v],-1),np.stack([e+u,N+e+v,N+e+u],-1)]); return solid(W,np.vstack([o,o[:,::-1]+N,cap,c2]))
def lead(P,r):
    """thin braided lead: eight-sided rope with a slow twist, crimped collars at both ends"""
    L=length(P); n=int(L/5.5); s=np.linspace(0,L,n); c=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); Q=np.stack([np.interp(s,c,P[:,k]) for k in range(3)],1); col=ring(r*1.4,r*1.02,0,r*3,12)
    return [('lead-braid',sweep(Q,[(r*(1.04 if k%2 else .94)*math.cos(k*PI/4),r*(1.04 if k%2 else .94)*math.sin(k*PI/4)) for k in range(8)],twist=L/(r*9)*360),'braid')]+[('lead-collar',move(col,M),'stainless') for M in (at(Q[0],Q[1]-Q[0]),at(Q[-1],Q[-2]-Q[-1]))]
def sheet(s0,s1,o0,o1,ds=24): z=np.linspace(s0,s1,max(2,int(abs(s1-s0)/ds)+1)); return [(q,o0) for q in z]+[(q,o1) for q in z[::-1]]
def loc(a,s,off=0): return float(np.linalg.norm(S(a,s,off)-S(a,s,-200)))+1e-9
ADD=lambda L: Manifold.batch_boolean(L,_ADD) if len(L)>1 else L[0]
from kit import _ADD
WALL=3.2; job_s='carries the turbine exhaust'
# ------------------------------------------------ places
SH=dict(hin=-150.,hout=-431.,oin=-479.,oout=-748.); AH=dict(hin=-108.,hout=-84.,oin=96.,oout=-100.)
NOZ=[('helium-inlet','hin',-1,21,3),('helium-outlet','hout',1,21,3),('oxygen-inlet','oin',1,22,3),('oxygen-outlet','oout',1,22,3)]
COVER=(-38.,-335.,82.); BOSSES=[(-16,-160),(-62,-262),(70,-262),(-55,-480),(-28,-600),(48,-575),(140,-262),(-75,-1360),(35,-1355)]
# ------------------------------------------------ shell gores and welds
holes=[move(cyl(r+.3,120,z=-60,seg=32),at(S(AH[k],SH[k]),ex(AH[k],SH[k]))) for _,k,_,r,_ in NOZ]+[move(cyl(COVER[2]-14,120,z=-60,seg=40),F(COVER[0],COVER[1]))]+[move(cyl(7,60,z=-30,seg=12),F(a,s)) for a,s in BOSSES]; HL=ADD(holes)
COURSE=[(-92.,-300.,[-20,160]),(-300.,-799.4,[-20,160])]      # one vertical weld in front, one behind
for k,(s0,s1,A) in enumerate(COURSE):
    for i,a in enumerate(A):
        b=A[(i+1)%len(A)]+(360 if i==len(A)-1 else 0); m.add('shell-gore',rv(sheet(s0-.4,s1+.4,0,-WALL),a+.06,b-.06,4)-HL,'hot',job=job_s)
        s=np.linspace(s0-3,s1+3,int(abs(s1-s0)/16)); m.add('longitudinal-weld',bead(S(a,s,.6),4.2,pitch=8),'braze')
aa=np.arange(0,360,4.)
for s in (-300.,): m.add('round-weld',bead(S(aa,s,.6),4.6,True,pitch=12),'braze'); m.add('weld-root',rv([(s-3,-WALL-.1),(s+3,-WALL-.1),(s+1.5,-WALL-1.8),(s-1.5,-WALL-1.8)],step=6),'braze')
m.add('lower-neck-shell',rv(sheet(-1305.,-1417.,0,-WALL),step=4)-HL,'hot',job=job_s)
for s in (-1307.,-1416.): m.add('round-weld',bead(S(aa,s,.6),4.2,True,pitch=9),'braze')
m.add('longitudinal-weld',bead(S(-150,np.linspace(-1322,-1412,8),.6),4,pitch=8),'braze')
# ------------------------------------------------ upper flange, turbine side: ours to the plane, and the whole bolt row
J=JOINTS['turbine-hx']; X0=axis(Z0); r0=float(_r(Z0)); tf=22.
f=rev([(r0-WALL,-tf-14),(r0,-tf-14),(r0+1.5,-tf-9),(r0+9,-tf-2),(r0+13,-tf),(J['r']-2,-tf),(J['r'],-tf+2),(J['r'],-4.6),(J['r']-2,-2.6),(r0+16,-2.6),(r0+16,-6.2),(r0+7,-6.2),(r0+7,-2.6),(r0-WALL+1,-2.6),(r0-WALL,-3.6)],108)
f=f-ADD([move(cyl(7,60,seg=12,z=-40),M) for M in around(36,J['rb'],0)]); m.add('upper-flange',f,'machined',at=T(PX,0,Z0),job='joins the turbine casing')
m.add('round-weld',bead(S(aa,-93.,.8),4.6,True,pitch=12),'braze')
m.add('metal-seal-ring',rev([(r0+7.4+3+3*math.cos(q),-3.1+3*math.sin(q)) for q in np.arange(10)*PI/5],96),'stainless',at=T(PX,0,Z0)); m.add('flange-gasket',ring(J['r']-6,r0+17,-2.4,-.1,96)-ADD([move(cyl(7.5,20,seg=10,z=-10),M) for M in around(36,J['rb'],0)]),'copper',at=T(PX,0,Z0))
TT=22.  # thickness of the turbine casing's flange above the joint
up=around(36,J['rb'],Z0+TT,centre=(PX,0)); dn=[M@R('x',180) for M in around(36,J['rb'],Z0-tf,centre=(PX,0))]
hb=bolt(13,tf+TT+14)-cyl(1.1,40,seg=6,z=-20).transform(at((0,0,6),(1,0,0))[:3]); m.add('joint-bolt',hb,'bolt',at=[M@T(0,0,2) for M in up]); m.add('joint-washer',washer(13),'bolt',at=up+[M@T(0,0,0) for M in dn]); m.add('joint-nut',nut(13),'bolt',at=[M@T(0,0,2) for M in dn])
P0,P1=[polar(J['rb'],q,0)+V(PX,0,Z0+TT+7) for q in (0,10)]; u=(P1-P0)/np.linalg.norm(P1-P0); m.add('joint-lockwire',lockwire(P0+u*12.5,P1-u*12.5,.8),'stainless',at=[T(PX,0,0)@R('z',10*k)@T(-PX,0,0) for k in range(0,36,2)])
# ------------------------------------------------ lower flange, manifold side: the exhaust builder owns those bolts
J2=JOINTS['hx-manifold']; r1=float(_r(-1435)); t2=18.
f=rev([(r1-WALL-1,0),(J2['r']-1.5,0),(J2['r'],1.5),(J2['r'],t2-2),(J2['r']-2,t2),(r1+3.5,t2),(r1+.5,t2+5),(r1,t2+3),(r1-WALL-1,t2+3)],96)-ADD([move(cyl(6,60,seg=12,z=-30),M) for M in around(J2['n'],J2['rb'],0)]); m.add('lower-flange',f,'machined',at=T(1524,0,Z1),job='joins the exhaust manifold')
gs=extr([(0,0),(21,0),(21,4),(3,34),(0,34)],3.4,z=-1.7).transform(R('x',90)[:3]); m.add('flange-gusset',gs-rev([(0,-9),(r1+.3,-9),(r1+.3,60),(0,60)],96).translate((-r1-1,0,0)),'hot',at=[T(1524,0,Z1+t2)@R('z',(k+.5)*360/J2['n'])@T(r1+1,0,0) for k in range(0,J2['n'],2)],job='props the lower flange')
m.add('stiffener-band',rv([(q-(-838.)-1352,o_) for q,o_ in [(-861,.3),(-861,2.6),(-851,2.6),(-846.5,14),(-829.5,14),(-825,2.6),(-815,2.6),(-815,.3),(-826.8,.3),(-831,12),(-845,12),(-849.2,.3)]],0,360,5),'hot',job='keeps the neck round')
# ------------------------------------------------ stiffener bands: hat section in halves, bolted lugs, rows of rivets
hat=lambda s:[(s-23,.3),(s-23,2.6),(s-13,2.6),(s-8.5,14),(s+8.5,14),(s+13,2.6),(s+23,2.6),(s+23,.3),(s+11.2,.3),(s+7,12),(s-7,12),(s-11.2,.3)]
BANDS_=[(-215.,[(50,230),(230,410)]),(-510.,[(108,270),(270,444)])]
lug=(box(34,5,30,1).translate((0,0,17))+box(40,16,3,.6).translate((0,-5,1.6))-cyl(3.4,30,seg=10,z=-15).transform(at((8,0,24),(0,1,0))[:3])-cyl(3.4,30,seg=10,z=-15).transform(at((-8,0,24),(0,1,0))[:3]))
gus=extr([(0,0),(14,0),(0,20)],2.6); riv=ball(2.6,10).scale((1,1,.55)).trim_by_plane((0,0,1),0); LUG=[];LB=[];LN=[];LW=[];GU=[];RV=[];EP=[];EB=[]
for s,hh in BANDS_:
    for a0,a1 in hh:
        R0=float(rr(s)); g=rad(1)*R0; e=5/g; m.add('stiffener-band',rv(hat(s),a0+e,a1-e,5),'hot',job='keeps the sheet round')
        for off in (-18.5,18.5): n=int((a1-a0-6)*g/52); RV+=[F(q,s+off,2.5) for q in np.linspace(a0+3,a1-3,n)]
    ends=[q for h in hh for q in h]
    for a in sorted({round((q+180)%360-180) for q in ends}):
        both=sum(round((q+180)%360-180)==a for q in ends)==2; g=rad(1)*float(rr(s))
        if both:
            L=[F(a-4.2/g,s,14)@T(0,0,-13.6)@R('z',0),F(a+4.2/g,s,14)@T(0,0,-13.6)@R('z',180)]; LUG+=L; M=F(a,s,.4)
            LB+=[M@at((x,-6.8,24),(0,-1,0)) for x in(-8,8)]; LN+=[M@at((x,6.8,24),(0,1,0)) for x in(-8,8)]; LW+=[M@at((x,y,24),(0,q,0)) for x in(-8,8) for y,q in((-6.8,-1),(6.8,1))]
        else: d=1 if any(abs(((h[0]-a+180)%360)-180)<1 for h in hh) else -1; EP.append(F(a+d*20/g,s,14.1)); EB+=[F(a+d*20/g,s,16.6)@T(x,y,0) for x in(-8,8) for y in(-7,7)]
m.add('band-lug',lug,'hot',at=LUG); m.add('band-lug-bolt',bolt(6,16),'bolt',at=[M@T(0,0,.9) for M in LB]); m.add('band-lug-nut',nut(6),'bolt',at=[M@T(0,0,.9) for M in LN]); m.add('band-lug-washer',washer(6),'bolt',at=LW); m.add('band-rivet',riv,'hot',at=RV)
m.add('band-end-plate',box(30,34,2.5,.8,True),'hot',at=EP); m.add('band-end-screw',bolt(5,14,'pan',10),'bolt',at=EB)
print('shell',round(time.time()-T0,1),flush=True)
# ------------------------------------------------ coils. each bank: nested helices off one radial header, rails, U-straps, spacers, a spider above and below
def bank(tag,kin,kout,offs,r,ri,s0,pitch,N,hr,rhub,mat,rot):
    a0,a1=AH[kin],AH[kout]; turns=N+(a1-a0)/360*rot; turns=turns if turns>N-.5 else turns+1; s1=s0-pitch*turns; sa=lambda a: s0-pitch*((rot*(a-a0))%360/360)
    for off in offs:
        g=rad(1)*(float(rr(s0))+off); d0=52/g; d1=52/(rad(1)*(float(rr(s1))+off)); th=np.linspace(d0,turns*360-d1,int((turns*360-d0-d1)/7)); H=S(a0+rot*th,s0-pitch*th/360,off)
        A=bend([S(a0,SH[kin],off),S(a0,s0-pitch*d0*.4/360,off),H[0]],24,15); B=bend([H[-1],S(a0+rot*turns*360,s1+pitch*d1*.4/360,off),S(a0+rot*turns*360,SH[kout],off)],24,15); P=np.vstack([A[:-1],H,B[1:]])
        m.add(tag+'-coil',tube(P,r,ri,10),mat,job='heats what flows inside')
        m.add('coil-socket-weld',torus(r,2.6,14,6),'braze',at=[at(S(a0,SH[kin]-hr-.5,off),S(a0,SH[kin],off)-S(a0,SH[kin]-20,off)),at(S(a1,SH[kout]+hr+.5,off),S(a1,SH[kout]+20,off)-S(a1,SH[kout],off))])
    for k in (kin,kout):       # headers
        e=ex(a0 if k==kin else a1,SH[k]); a=AH[k]; p0=S(a,SH[k],2); p1=S(a,SH[k],offs[-1])-e*(r+16); L=np.linalg.norm(p1-p0); M=at(p0,-e); m.add(tag+'-header',ring(hr,hr-3,0,L,22),mat,at=M,job='feeds the coils'); m.add('header-cap',rev([(0,L-6),(hr-3.1,L-6),(hr-3.1,L),(hr,L),(hr*.8,L+8),(hr*.4,L+12),(0,L+13)],22),mat,at=M)
    AN=[22.5+45*k for k in range(8)]; US=[];NU=[];WA=[];SP=[];SC=[];Ru=r+2.7; st,sb=s0+32,s1-32
    for off in offs:
        for a in AN:
            g=rad(1)*(float(rr(s0))+off); w=13/g; m.add('support-comb',rv(sheet(st,sb,off+r+.4,off+r+5.4,40),a-w,a+w,w),'stainless',job='holds every turn of the coil')
            for s in np.arange(sa(a),s1+4,-pitch):
                if s>s0-2 and abs(((a-a0+180)%360)-180)<14: continue
                M=F(a,s,off); US.append(M); NU+=[M@T(x,0,r+6.4) for x in(-Ru,Ru)]; WA+=[M@T(x,0,r+5.5) for x in(-Ru,Ru)]
            b=a+22.5
            for s in np.arange(sa(b),s1+pitch+4,-pitch):
                if abs(((b-a0+180)%360)-180)<16 and s>s0-pitch: continue
                M=F(b,s-pitch/2,off); SP.append(M); SC.append(M)
    q=np.linspace(0,PI,9); U=np.vstack([[(Ru,0,r+14)],[(Ru*math.cos(x),0,-Ru*math.sin(x)) for x in q],[(-Ru,0,r+14)]]); m.add('coil-u-strap',sweep(U,[(1.9*math.cos(i*PI/3),1.9*math.sin(i*PI/3)) for i in range(6)],up=(0,1,0)),'stainless',at=US)
    m.add('u-strap-nut',extr(poly(6,4.3),4)+cyl(2,5.6,seg=8),'bolt',at=NU); m.add('u-strap-washer',ring(4.6,2.1,0,.9,12),'bolt',at=WA)
    k=box(pitch-2*r+9,12,15,1); c=cyl(r+.1,40,seg=20,z=-20).transform(R('x',90)[:3]); m.add('spacer-clip',k-c.translate((pitch/2,0,0))-c.translate((-pitch/2,0,0)),'stainless',at=SP); m.add('spacer-clip-screw',bolt(3.5,12,'pan',8),'bolt',at=[M@T(0,0,7.5) for M in SC])
    # spiders: eight arms from brackets on the shell to a hub ring, comb rails bolted to their sides
    HB=[]
    for lv,s in ((1,st-6),(-1,sb+6)):
        X=axis(s); R0=float(rr(s)); HB.append(X); m.add('spider-hub',ring(rhub,rhub-6,-19,19,48)-ADD([move(cyl(8,40,z=-20,seg=12),M) for M in around(16,rhub,0,start=0,radial=True)]),'stainless',at=X); HC=[];HV=[];AB=[];CL=[];CB=[];CN=[];BR=[];PB=[];PO=[];PW=[]
        for a in AN:
            e=ex(a,s); p=S(a,s,-WALL); c=np.array([float(cx(s)),0,s]); tg=np.cross(X[:3,2],e); L=(p-c)@e-rhub; M=at(p+tg*17,-e,X[:3,2]); xs=[L*(i+.5)/int(L/52) for i in range(int(L/52))]     # arm frame: +z inward, +x up
            HC.append(M@T(0,2.5,L)); HV+=[M@T(x,5.6,L-9)@R('x',-90) for x in(-10,10)]+[M@T(x,12.5,L-3.2)@R('x',180) for x in(-10,10)]
            pl=extr([(-17,6),(17,6),(17,L+1),(-17,L+1)],5,[(0,x,9) for x in xs[1:-1]]).transform(np.array([[1,0,0,0],[0,0,1,-2.5],[0,1,0,0]],float)); m.add('spider-arm',pl,'stainless',at=M,job='carries the coils off the shell')
            B=at(p,-e,X[:3,2]); m.add('shell-bracket',(box(52,52,5,1.2,True)+box(40,5,34,1).translate((0,11.2,19)))-rv(sheet(s-60,s+60,80,-WALL-.05,60),a-9,a+9,3).transform(np.linalg.inv(B)[:3]),'stainless',at=B)
            AB+=[B@at((x,8.6,26),(0,-1,0)) for x in(-10,10)]; CN+=[M@at((x,2.6,26),(0,1,0)) for x in(-10,10)]
            for x in(-18,18):
                for y in(-18,18): PO.append(B@T(x,y,5.1)); PB.append(F(a+math.degrees(-y/R0),s+x*.98,5.2))
            for off in offs:
                rm=S(a,s,off+r+2.9); z=(p-rm)@e
                if z>12: CL.append(M@T(0,-2.6,z)); CB+=[M@T(x,-2.6,z)@at((0,-3.2,-13.4),(0,-1,0)) for x in(-9,9)]; CB+=[M@T(x,-2.6,z)@at((0,-13,-5.6),(0,0,-1)) for x in(-9,9)]
        m.add('bracket-stud',cyl(3.5,15,seg=10,z=-5.1),'bolt',at=PO); m.add('bracket-nut',nut(7),'bolt',at=PO); m.add('arm-bolt',bolt(7,16),'bolt',at=AB); m.add('arm-nut',nut(7),'bolt',at=CN)
        m.add('hub-angle-clip',box(30,3,20,.6).translate((0,1.6,-10))+box(30,20,3,.6).translate((0,10,-1.6)),'stainless',at=HC); m.add('hub-clip-bolt',bolt(5,9,seg=8),'bolt',at=HV)
        m.add('comb-angle-clip',(box(32,3,22,.6).translate((0,-1.6,-13.4))+box(32,22,3,.6).translate((0,-11,-4.2))),'stainless',at=CL); m.add('comb-clip-bolt',bolt(5,9,seg=8),'bolt',at=CB)
    dn_=[HB[0]@T((rhub-16)*math.cos(q),(rhub-16)*math.sin(q),0) for q in rad(np.arange(8)*45.)]; A_=[M[:3,3] for M in dn_]; B_=[(HB[1]@V((rhub-16)*math.cos(q),(rhub-16)*math.sin(q),0,1))[:3] for q in rad(np.arange(8)*45.)]
    for p,q in zip(A_,B_): L=np.linalg.norm(q-p); M=at(p,q-p); m.add('hub-tie-rod',cyl(5,L+36,seg=10,z=-18),'stainless',at=M,job='ties the upper hub to the lower'); m.add('hub-tie-lug',box(20,24,6,1),'stainless',at=[at(p,q-p,p-HB[0][:3,3]),at(q,q-p,q-HB[1][:3,3])]); m.add('hub-tie-nut',nut(10),'bolt',at=[M@T(0,0,3.2),M@T(0,0,-3.2)@R('x',180),M@T(0,0,L+3.2),M@T(0,0,L-3.2)@R('x',180)])
    rd=rhub-6.2; hh=min(rd*.42,40); ds=np.linspace(0,1,14); D=rev([(rd*x,20+hh*(1-x*x)) for x in ds]+[(rd,16)]+[(rd-3,16)]+[(max(0,rd*x-2.4*x),17.4+hh*(1-x*x)) for x in ds[::-1]],56); D=D-ADD([cyl(7,200,seg=10,z=-20).translate((x*rd*math.cos(q),x*rd*math.sin(q),0)) for x,n in((.22,6),(.42,12),(.62,18),(.82,24)) for q in 2*PI*(np.arange(n)+.5)/n]); m.add('core-dome',D,'stainless',at=HB[0],job='pushes the stream outward to the coils')      # assumed
bank('helium','hin','hout',[-62,-118,-174,-230,-286],12,9.8,-193.,39.,5,19,174,'stainless',1)
bank('oxygen','oin','oout',[-70,-130,-190],14,11.6,-519.,43.,4,20,95,'stainless',1)
print('coils',round(time.time()-T0,1),flush=True)
# ------------------------------------------------ nozzles through the shell, elbow, flange pair, stub
IDB={}
for nm,k,up_,r,w in NOZ:
    a,s=AH[k],SH[k]; e=ex(a,s); g=rad(1)*float(rr(s)); p=S(a,s,-3.); q=S(a,s,54.); far=S(a,s+up_*285,54.); C_=np.cross(e,(far-q)); P=bend([p,q,far],42,9); L=length(P); s_=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))])
    rp=43 if k=='oout' else 56; pad=(move(cyl(rp,80,z=-40,seg=40),at(S(a,s),e))^rv(sheet(s-70,s+70,.2,6.5,20),a-75/g,a+75/g,2.5))-move(cyl(r+.2,120,z=-60,seg=28),at(p,e)); m.add('nozzle-pad',pad,'hot',job='spreads the pipe load into the sheet')
    pp=np.array([S(a+rp/g*math.cos(t),s+rp*math.sin(t),1.5) for t in np.arange(40)*PI/20]); m.add('pad-weld',bead(pp,3.6,True,pitch=7),'braze'); m.add('nozzle-weld',torus(r+1,4,28,8),'braze',at=at(S(a,s,7.5),e))
    IDB[k]=[along(P,L-30)[0],along(P,205)[0]]; fz=165.; i=np.searchsorted(s_,fz); M=along(P,fz)[0]; cp=M[:3,3]; A=np.vstack([P[:i],cp[None]-M[:3,2]*11]); B=np.vstack([cp[None]+M[:3,2]*11,P[i:]])
    for nn,Q in ((nm+'-elbow',A),(nm+'-stub',B)):
        b0,b1=Q[0]-Q[1],Q[-1]-Q[-2]; QQ=np.vstack([Q[:1]+b0/np.linalg.norm(b0),Q,Q[-1:]+b1/np.linalg.norm(b1)]); m.add(nn,tube(Q,r,r-w,20),'stainless',job='line connection')
    fl=flange(39,r-w,11,8,31,8.4)+ring(r+4,r-w,10,17,28); m.add(nm+'-flange',fl,'machined',at=[M@T(0,0,1),M@R('x',180)@T(0,0,1)]); m.add('nozzle-gasket',ring(26,r-w+.5,-.9,.9,28),'copper',at=M)
    Q=[M@R('z',45*j+22.5)@T(31,0,12) for j in range(8)]; m.add('nozzle-bolt',bolt(7.5,29,'12'),'bolt',at=[x@T(0,0,1.1) for x in Q]); D=[M@R('x',180)@R('z',45*j+22.5)@T(31,0,12) for j in range(8)]; m.add('nozzle-washer',washer(7.5),'bolt',at=Q+D); m.add('nozzle-nut',nut(7.5),'bolt',at=[x@T(0,0,1.1) for x in D])
    p0,p1=[polar(31,45*j+22.5,17)[:3] for j in(0,1)]; u=(p1-p0)/np.linalg.norm(p1-p0); m.add('nozzle-lockwire',lockwire(p0+u*6.2,p1-u*6.2,.55),'stainless',at=[M@R('z',90*j) for j in range(4)])
    m.add('stub-ferrule',ring(r+4.5,r+.1,-13,0,28)+ring(r+7,r+.1,-9,-4,28),'machined',at=along(P,L-1)); m.add('stub-cap',rev([(0,0),(r+7,0),(r+7,9),(r+5,12),(r-3,12),(r-5,10),(0,10)],28)+extr(poly(6,11),7,z=9.5),'aluminium',at=along(P,L-.9))
    sc={'hin':-372,'hout':-262,'oin':-262,'oout':-556}[k]; ff=np.linspace(0,1,400); ln=q+(far-q)*ff[:,None]; sz=S(a,sc,54); c=ln[np.argmin(np.linalg.norm(ln-sz,axis=1))]; tt=(far-q)/np.linalg.norm(far-q); fr_=F(a,sc,0); n=fr_[:3,2]; n=n-tt*(n@tt); n/=np.linalg.norm(n); B=np.eye(4); B[:3,2]=tt; B[:3,0]=n; B[:3,1]=np.cross(tt,n); B[:3,3]=c; hgt=(c-fr_[:3,3])@fr_[:3,2]
    post=(ring(r+9,r+.1,-9,9,32)+box(20,58,18,2).translate((-r-2,0,0)))-cyl(r+.1,60,seg=32,z=-30); lo_=post.trim_by_plane((-1,0,0),.3); hi_=(ring(r+8,r+.1,-9,9,32)+box(8,66,18,2).translate((4.4,0,0))-cyl(r+.1,60,seg=32,z=-30)).trim_by_plane((1,0,0),.3); web=box(8,66,18,2).translate((-4.4,0,0))-cyl(r+.1,60,seg=32,z=-30)
    m.add('stub-saddle',lo_+web,'steel',at=B,job='holds the pipe off the sheet'); m.add('stub-saddle-cap',hi_,'steel',at=B); m.add('saddle-bolt',bolt(5,22),'bolt',at=[B@T(9.4,y,0)@R('y',90) for y in(-28.5,28.5)]); m.add('saddle-nut',nut(5),'bolt',at=[B@T(-9,y,0)@R('y',-90) for y in(-28.5,28.5)])
    ft=(box(44,60,5,1,True)+box(16,44,max(8,hgt-r-10),1.5,True)).trim_by_plane((0,0,1),.8); m.add('saddle-foot',ft,'steel',at=fr_); m.add('saddle-foot-screw',bolt(5,8,'pan',8),'bolt',at=[fr_@T(x,y,5) for x in(-15,15) for y in(-24,24)])
# ------------------------------------------------ bellows with collars, tie rods, hinge lugs and pins, inner sleeve
X=axis(SB0); LB_=(SB0-SB1)/math.cos(rad(TB)); DN=X@R('x',180); pit=(LB_-40)/N_WAVES; rb0,rb1=RB,float(rr(SB1))
bel=bellows(RB-1.5,25,pit,N_WAVES,1.6); k=(rb1-RB)/(LB_); bel=bel.warp(lambda v:(v[0]*(1+k*v[2]/RB),v[1]*(1+k*v[2]/RB),v[2])); m.add('bellows',bel,'hot',at=DN@T(0,0,20),job='lets the hot duct grow and tilt')
col=lambda R_: rev([(R_-WALL,-7),(R_+1,-7),(R_+3,-4),(R_+6.5,-3),(R_+8,-1.5),(R_+8,12.5),(R_+6.5,14),(R_+4,14.5),(R_+3,20.5),(R_-WALL,20.5)],96)
m.add('bellows-collar',col(RB),'machined',at=DN,job='end ring of the bellows'); m.add('bellows-collar',col(rb1),'machined',at=DN@T(0,0,LB_)@R('x',180),job='end ring of the bellows')
m.add('round-weld',bead(arc(RB+1.2,0,356,z=-7.5,n=90),4.2,True,pitch=9),'braze',at=DN); m.add('bellows-weld',torus(RB+3.2,2.6,96,6),'braze',at=[DN@T(0,0,21)]); m.add('bellows-weld',torus(rb1+3.2,2.6,96,6),'braze',at=[DN@T(0,0,LB_-21)])
q_=lambda z: RB-13-2*z/LB_+4.5*sum(math.exp(-((z-c_)/7)**2) for c_ in (LB_*.2,LB_*.4,LB_*.6,LB_*.8)); zs=np.linspace(4,LB_+16,58); sl=rev([(RB-WALL-.1,-26),(RB-WALL-.1,-8),(RB-13,2)]+[(q_(z),z) for z in zs]+[(q_(z)-2,z) for z in zs[::-1]]+[(RB-15,0),(RB-WALL-2.6,-12),(RB-WALL-2.6,-26)],96)
sl=sl-ADD([move(extr(slab(9,26,4.4,4),50,z=-25),M@R('z',90)) for i_,z in enumerate((LB_*.1,LB_*.3,LB_*.5,LB_*.7,LB_*.9)) for M in around(30,RB-14,z,start=6*(i_%2),radial=True)])
m.add('flow-liner',sl,'hot',at=DN,job='keeps the stream off the convolutions')
m.add('liner-spot-weld',ball(2.4,8).scale((1,1,.5)),'braze',at=[DN@M@T(0,0,-0.2)@R('y',180) for M in around(48,RB-WALL-2.6,-19,radial=True)]); m.add('liner-button',cyl(5,8.4,4,10),'hot',at=[DN@M for M in around(16,RB-14.8,LB_+4,start=11,radial=True)])
print('bellows',round(time.time()-T0,1),flush=True)
# ------------------------------------------------ turning vanes in the lower neck, straightener below the turbine
s=-1372.; X=axis(s); R0=float(rr(s))-WALL-.4
for y in (-210,-126,-42,42,126,210):
    b=y/300*.55; h=math.sqrt(max(0,R0**2-abs(y)**2)); z=np.linspace(-44,44,9); yy=y+np.sign(y)*30*(((44-z)/88)**2); o=[(q,w+1.8) for q,w in zip(yy,z)]; v=[(q+3.6,w) for q,w in zip(yy,z)]+[(q,w) for q,w in zip(yy,z)][::-1]
    sh=extr(v,2*h).transform(np.array([[0,0,1,-h],[1,0,0,0],[0,1,0,0]],float))^cyl(R0,200,seg=64,z=-100); m.add('turning-vane',sh,'hot',at=X,job='splits the stream to both arms of the manifold'); m.add('vane-foot-weld',bead([(math.sqrt(R0**2-q*q)-2.5,q+1.8,w) for q,w in zip(yy,z)],3),'braze',at=[X,X@R('z',180) if y==0 else X])
m.add('vane-tie-bar',cyl(6,2*math.sqrt(R0**2-116**2)-1,seg=12,z=-math.sqrt(R0**2-116**2)+.5),'stainless',at=[X@at((x,0,10),(0,1,0)) for x in(-110,110)])
m.add('straightener-vane',box(4,60,40,1).translate((0,0,0))^box(4.2,70,34,1.5),'hot',at=[T(PX,0,-118)@M@T(r0+8-WALL-31,0,0)@R('z',90) for M in around(16,0,0,start=11.25)])
# ------------------------------------------------ pressed ribs fanning at the foot of the cone
def rib(a,s0,s1,w0,w1,h=9):
    g=rad(1)*float(rr((s0+s1)/2)); sec=[]
    for f in np.linspace(0,1,9): s=s0+(s1-s0)*f; w=(w0+(w1-w0)*f)/g; q=h*math.sin(PI*min(1,max(.06,f*.94+.03)))**.6; sec.append(S(a+w*np.array([-1,-.75,-.4,0,.4,.75,1,.6,0,-.6]),s,np.array([.2,q*.6,q*.93,q,q*.93,q*.6,.2,-.8,-.8,-.8])))
    return loft(sec)
for a in np.arange(0,360,15.):
    if abs(((a-AH['oout']+180)%360)-180)>17: m.add('pressed-rib',rib(a+2,-640,-790,5,14,10),'hot',job='stiffens the foot of the cone')
# ------------------------------------------------ access cover
a,s,rc=COVER; M=F(a,s); nk=(ring(rc+12,rc-14,-20,12,64)-rv(sheet(s-110,s+110,.3,-60,30),a-14,a+14,2).transform(np.linalg.inv(M)[:3])); m.add('cover-frame',nk,'machined',at=M); m.add('cover-gasket',ring(rc+9,rc-12,12,14,48),'copper',at=M)
cv=rev([(0,18),(30,18),(rc-26,16.5),(rc-15,14),(rc+10.5,14),(rc+12,15.5),(rc+12,20.5),(rc+10.5,22),(rc-14,22),(rc-24,24.5),(30,26),(0,26)],64)-ADD([cyl(4.2,30,seg=10,z=5).transform(q[:3]) for q in around(18,rc,0)]); m.add('access-cover',cv,'hot',at=M,job='opens for a look at the coils')
q=[M@x for x in around(18,rc,22)]; m.add('cover-washer',washer(8),'bolt',at=q); m.add('cover-bolt',bolt(8,18),'bolt',at=[x@T(0,0,1.1) for x in q]); p0,p1=[polar(rc,20*j,27) for j in(0,1)]; u=(p1-p0)/np.linalg.norm(p1-p0); m.add('cover-lockwire',lockwire(p0+u*7,p1-u*7,.6),'stainless',at=[M@R('z',40*j) for j in range(9)])
m.add('cover-handle',pipe([(-38,0,24),(-38,0,48),(38,0,48),(38,0,24)],4.5,0,12)+cyl(9,4,seg=16,z=23).translate((-38,0,0))+cyl(9,4,seg=16,z=23).translate((38,0,0)),'stainless',at=M); cb=np.array([S(a+(rc+12)/(rad(1)*float(rr(s)))*math.cos(t),s+(rc+12)*math.sin(t),1.5) for t in np.arange(60)*PI/30]); m.add('cover-weld',bead(cb,3.8,True,pitch=8),'braze')
# ------------------------------------------------ thermocouples: boss, gland, head, braided lead, clamps down to a terminal box
TB_=(-68.,-165.); Mb=F(*TB_,0.); bx=box(64,92,26,3,True).translate((0,0,9)); 
m.add('terminal-box',bx,'aluminium',at=Mb); m.add('terminal-box-lid',box(58,86,3,1,True).translate((0,0,35.1)),'aluminium',at=Mb); m.add('terminal-box-foot',box(14,20,9.4,1,True),'aluminium',at=[Mb@T(x,y,-.2) for x in(-22,22) for y in(-32,32)]); m.add('terminal-box-screw',bolt(4,10,'pan',8),'bolt',at=[Mb@T(x,y,38.2) for x in(-24,24) for y in(-38,38)])
bs=rev([(4.2,-4),(6.9,-4),(6.9,.1),(17,.1),(16,5),(11.5,9),(11.5,15),(4.2,15)],20); hd=rev([(0,0),(8,0),(8,14),(6.8,16),(6.8,26),(5,29),(0,29)],16); hx_=extr(poly(6,10.5),7); CLP=[];STO=[]
for i,(a,s) in enumerate(BOSSES):
    M=F(a,s); m.add('sensor-boss',bs,'machined',at=M); m.add('sensor-boss-weld',torus(17,2.4,20,6),'braze',at=M@T(0,0,1)); m.add('thermocouple-gland',hx_,'stainless',at=M@T(0,0,15.1)); m.add('thermocouple-probe',cyl(3.4,62,seg=8,z=-46)+cyl(4,22,seg=8,z=0),'stainless',at=M); m.add('thermocouple-head',hd,'connector',at=M@T(0,0,22.2))
    if s<-1310 or a==140: m.add('boss-lead-cap',cyl(5.2,8,3.6,12),'rubber',at=M@T(0,0,51.3)); continue
    a1=TB_[0]+(5 if a>TB_[0] else -5); row=-128-i*4.5; r_=3.4; way=[M[:3,3]+M[:3,2]*51,M[:3,3]+M[:3,2]*66]
    n=lambda x0,x1,st: max(2,int(abs(x1-x0)/st)+1); ch=a+(3.5 if a>-38 else -3.5)
    ln=[S(ch,x,12) for x in np.linspace(s+22,max(s+30,row-20 if s<row-60 else s+30),n(s,row,45))]+[S(x,row,12) for x in np.linspace(ch+(2 if a1>ch else -2),a1,n(ch,a1,7))]+[S(a1,row-6,22)]
    P=bend(way+[S(ch,s+14,46)]+ln,16,14); m.group(lead(P,r_),job='braided sensor lead')
    L=length(P); L0=length(np.array(way+[S(ch,s+14,46)]))+60
    for M2 in along(P,L0,L-60,max(1,int((L-L0)/110))):
        t=M2[:3,2]; p=M2[:3,3]; nrm=p-S(0,p[2],-1e-3)*0-np.array([float(cx(p[2])),0,p[2]]); nrm=nrm-t*(nrm@t); nrm/=np.linalg.norm(nrm); N_=np.eye(4); N_[:3,2]=t; N_[:3,1]=nrm; N_[:3,0]=np.cross(nrm,t); N_[:3,3]=p; CLP.append(N_)
g_=pclamp(3.6,8,13,4); m.group(g_,at=CLP,prefix='lead-'); m.add('lead-clamp-standoff',cyl(5,10,seg=12,z=-11.4-.4),'stainless',at=[N_@T(3.6*1.14+1.6+13*.55,-0.2,0)@at((0,0,0),(0,1,0)) for N_ in CLP])
m.group(plug(11,34),at=Mb@T(0,0,38.3)@T(0,0,0)); m.group([('main-lead',hose([(0,0,71),(0,0,79),(0,-70,76),(0,-150,48)],5,14)[0][1],'braid')],at=Mb)
# ------------------------------------------------ three pressure lines side by side down the outer face, one tap each  # assumed
RT=4.8; TAP=[(-4.6,-565.),(-2.3,-700.),(0.,-432.)]; SL=[]; Mt=F(-2.3,-126.); m.add('line-manifold-block',box(30,88,34,2.5,True),'aluminium',at=Mt); m.add('line-block-screw',bolt(6,10,'cap'),'bolt',at=[Mt@T(0,y,34) for y in(-34,34)]+[Mt@T(8,y,34) for y in(-10,10)])
for a,s in TAP:
    m.add('tap-boss',bs,'machined',at=F(a,s)); m.add('tap-boss-weld',torus(17,2.4,20,6),'braze',at=F(a,s,1)); M=F(a,s); z=np.arange(s+38,-150,40.); k_=(a+2.3)*9
    P=bend([(M@V(0,0,14,1))[:3],(M@V(0,0,30,1))[:3]]+[p for p in S(a,z,28.)]+[S(a,-141,28.)],12,20)
    m.add('pressure-line',tube(P,RT,3.4,10),'stainless',job='carries a pressure reading up to the block'); m.group(bnut(RT),at=[at(P[0]+(P[1]-P[0])*.1,P[0]-P[1])@T(0,0,-RT*2.9),at(P[-1],P[-1]-P[-2])@T(0,0,-RT*2.6)],prefix='line-')
for s,n in ((-172,3),(-265,3),(-365,3),(-462,2),(-610,1)):
    ac={3:-2.3,2:-3.45,1:-2.3}[n]; M=F(ac,s,28.); tn=S(ac,s+3,28)-S(ac,s-3,28); tn/=np.linalg.norm(tn); B=np.eye(4); B[:3,2]=tn; B[:3,1]=M[:3,2]; B[:3,0]=np.cross(M[:3,2],tn); B[:3,3]=M[:3,3]; g=rad(1)*(float(rr(s))+28); m.group(comb([RT]*n,2.3*g,14,18,5),at=B,prefix='line-'); W=(n-1)*2.3*g+2*RT+28; m.add('line-block-foot',box(20,W+6,3,.8,True)+box(12,W-22 if n>1 else 12,18.6,1,True),'stainless',at=F(ac,s,.4)); m.add('line-foot-screw',bolt(5,8,'pan',8),'bolt',at=[F(ac,s,3.4)@T(0,y,0) for y in(-W/2+3,W/2-3)])
# coloured bands and labels on the pipe stubs
for (nm,k,up_,r,w),c1 in zip(NOZ,('red','cable_tan','red','cable_tan')): m.add('line-colour-band',ring(r+.5,r+.02,-7,7,28),c1,at=IDB[k][0]); m.add('line-label',ring(r+.45,r+.02,-15,15,28),'teflon',at=IDB[k][1])
# ------------------------------------------------ struts to the chamber side: shell lug, clevis, turnbuckle, clevis, chamber lug
def strut(pa,na,pb,nb,rs,tag):
    """pa on the shell, pb on the chamber band; lugs stand along na and nb"""
    pa,na,pb,nb=[np.array(q,float) for q in (pa,na,pb,nb)]; na/=np.linalg.norm(na); nb/=np.linalg.norm(nb); A=pa+na*26; B=pb+nb*24; d=B-A; L=np.linalg.norm(d); d/=L
    lg=lambda h: extr([(-22,0),(22,0),(11,h-3),(7,h+6),(0,h+10),(-7,h+6),(-11,h-3)],8,[(0,h,6.2)],z=-4).transform(np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0]],float))
    for p,n,h,Q in ((pa,na,26,B),(pb,nb,24,A)):
        ax=np.cross(n,(Q-p)/np.linalg.norm(Q-p)); ax/=np.linalg.norm(ax); M=np.eye(4); M[:3,2]=n; M[:3,1]=ax; M[:3,0]=np.cross(ax,n); M[:3,3]=p; m.add(tag+'-lug',lg(h),'steel',at=M@T(0,0,1)); m.add(tag+'-foot',box(54,40,6,1.5).translate((0,0,3)),'steel',at=M); m.add(tag+'-foot-bolt',bolt(7,9),'bolt',at=[M@T(x,y,6.2) for x in(-20,20) for y in(-13,13)])
        c=p+n*(h+1); C=np.eye(4); u=(Q-c)/np.linalg.norm(Q-c); C[:3,2]=u; C[:3,1]=ax; C[:3,0]=np.cross(ax,u); C[:3,3]=c
        ck=(extr([(-11,-10),(11,-10),(12,6),(12,24),(9,36),(-9,36),(-12,24),(-12,6)],26,[(0,0,6.2)],z=-13).transform(np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0]],float))-box(60,8.8,46).translate((0,0,1)))+cyl(8.5,16,seg=16,z=34); m.add(tag+'-clevis',ck,'steel',at=C); m.add(tag+'-pin',cyl(6,36,seg=16,z=-18)+cyl(9.5,3.5,seg=16,z=13.3),'ground',at=C@R('x',-90)); m.add(tag+'-pin-washer',ring(9.6,6.1,0,1.4,16),'steel',at=C@at((0,-13.1,0),(0,-1,0))); m.add(tag+'-cotter',cyl(1.1,20,seg=6,z=-10),'stainless',at=C@at((0,-16.2,0),(1,0,0))); m.add(tag+'-jam-nut',nut(12).scale((1,1,.7)),'bolt',at=C@T(0,0,50)); m.add(tag+'-rod-end',cyl(6,L/2-46,seg=12,z=46),'bolt',at=C)
    M=at((A+B)/2,d); h=L-150; m.add(tag+'-body',(rev([(0,-h/2),(9,-h/2),(rs,-h/2+16),(rs,h/2-16),(9,h/2),(0,h/2)],16)),'steel',at=M,job='steadies the duct from the chamber'); m.add(tag+'-body-hex',extr(poly(6,rs*1.35),16,z=-8),'steel',at=M)
def cham(q,z): r_=float(tubes_out(z))+34; p=polar(r_,q,z); return p,(math.cos(rad(q)),math.sin(rad(q)),0)
for s_ in(-1,1):
    p,n=cham(s_*33,-541.4); G=F(s_*129.5,-585,.5); strut(G[:3,3],G[:3,2],p,n,12,'upper-strut')
    p,n=cham(s_*22,-803); G=F(s_*129.5 if s_>0 else -125.5,-752,.5); strut(G[:3,3],G[:3,2],p,n,11,'lower-strut')
for s_ in(-1,1):
    G=F(s_*128,-1352,14.2); p0=G[:3,3]; q_,n_=cham(s_*22,-1313); d_=q_-p0; e_=np.array(n_)*0+np.cross(d_,(0,0,1)); 
    pts=[p0+G[:3,2]*2,p0+G[:3,2]*10+d_*.06,q_-d_*.10+V(*n_)*14,q_+V(*n_)*2.0]
    m.add('tie-strap',sweep(bend(pts,30,15),slab(28,4,1.2,3),up=(0,0,1)),'steel',at=None,job='flat strap from the neck to the chamber')
    Mq=at(q_+V(*n_)*4.1,n_,(0,0,1)); Mp=G@T(0,0,4.1); m.add('tie-strap-pad',box(42,42,5,1).translate((0,0,-1.8)),'steel',at=[Mq@T(0,0,-2.9),Mp@T(0,0,-2.0)]); m.add('tie-strap-bolt',bolt(8,8),'bolt',at=[Mq@T(0,0,1.2),Mp@T(0,0,1.2)]); m.add('tie-strap-washer',washer(8),'bolt',at=[Mq,Mp])
# ------------------------------------------------ drain fitting, data plate, lagging pins
M=F(-120,-1392); m.add('drain-boss',bs,'machined',at=M); m.add('drain-boss-weld',torus(17,2.4,20,6),'braze',at=M@T(0,0,1)); m.group(bnut(6),at=M@T(0,0,24),prefix='drain-'); P=[M[:3,3]+M[:3,2]*h for h in(13,58)]+[M[:3,3]+M[:3,2]*58+V(0,-4,110)]; m.add('drain-tube',pipe(P,6,4.6,18),'stainless')
m.group(dataplate(96,54,1.4,4),at=F(-42,-566,.2)@R('z',-90)); m.group(dataplate(60,25,1.2,7),at=[F(a_,s_,.2)@R('z',-90+k_) for a_,s_,k_ in((-52,-400,1.5),(-13,-262,-2),(24,-400,0),(122,-268,1),(-30,-1395,-1.5),(70,-1395,2),(-128,-268,0))])
m.save(); print('done',round(time.time()-T0,1))
