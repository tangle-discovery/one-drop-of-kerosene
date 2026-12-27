"""Exhaust manifold: the big doughnut round the bell, inlet neck, 15 expansion joints, hangers, slot ring, small hardware.
Sizes of the main envelope come from layout.man() and JOINTS. Everything hung on it (vanes, struts, studs, patches, taps, hangers) is assumed, drawn to fill the look."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('exhaust',cut='y:0')
from kit import _caps
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
SH=5.0                                                              # sheet thickness as drawn (assumed: thick enough to read in a cut)
Z_FLOOR=-2296.0; SLOT_I,SLOT_O=1480.0,1500.0                          # floor of the shell above the joint; gas slot between these radii
JT=[24+k*312/14 for k in range(15)]; JT=[q if q<=180.01 else q-360 for q in JT if 40<q<320]    # ring joints outside the two arms, signed degrees; three more on each arm
# ---------------------------------------------------------------- the D section as a table: distance from the section centre by (angle round the engine, angle round the section)
_kd=np.array(sorted(MAN)+[360-q for q in sorted(MAN)[-2::-1]],float); _sp=[CubicSpline(_kd,[MAN[int(min(q,360-q))][j] for q in _kd],bc_type='periodic') for j in range(3)]
def MA(v,j): return _sp[j](np.abs((np.asarray(v,float)+180)%360-180))
def Lw(z): return np.maximum(tubes_out(np.maximum(z,-2286))+15,np.interp(z,[-2300,-2275,-2240],[1474,1468,1300]))      # flat side, clear of the tubes and of the ring at their ends
def _table():
    ph=np.radians(np.arange(361.)); c,s=np.cos(ph),np.sin(ph); D=[]
    for v in range(181):
        a,zc,rc=[float(MA(v,j)) for j in range(3)]; g=np.linspace(0,a*1.6,500)[:,None]; r=rc+g*c; z=zc+g*s; f=r-Lw(z); k=np.argmax(f<0,axis=0); hit=(f<0).any(0); k=np.maximum(k,1); i=np.arange(361); f0,f1=f[k-1,i],f[k,i]
        d1=np.where(hit,g[k-1,0]+(g[1,0])*f0/np.where(hit,f0-f1,1),1e6); d2=np.where(s<-.05,(zc-Z_FLOOR)/np.maximum(-s,1e-6),1e6); p=26.; D.append((a**-p+d1**-p+d2**-p)**(-1/p))
    return np.array(D)
_TB=_table()
def dist(v,u): v=np.abs((np.asarray(v,float)+180)%360-180); u=np.asarray(u,float)%360; v,u=np.broadcast_arrays(v,u); return map_coordinates(_TB,[v.ravel(),u.ravel()],order=1).reshape(v.shape)
class Surf:
    def __init__(s,f,ev,eu,mm): s.f=f; s.ev=ev; s.eu=eu; s.mm=mm
    def __call__(s,v,u,n=0.0):
        """points at offset n outside the surface, and the outward normals"""
        v,u=np.broadcast_arrays(np.asarray(v,float),np.asarray(u,float)); P=s.f(v,u); a=s.f(v+s.ev,u)-s.f(v-s.ev,u); b=s.f(v,u+s.eu)-s.f(v,u-s.eu); N=np.cross(a,b); N/=np.maximum(np.linalg.norm(N,axis=-1),1e-9)[...,None]; return P+np.asarray(n,float)[...,None]*N,N
    def fr(s,v,u,n=0,roll=0): v,u=float(v),float(u); P,N=s(v,u,n); t=s.f(np.float64(v+s.ev),np.float64(u))-s.f(np.float64(v-s.ev),np.float64(u)); return at(P,N,t,roll)
def _man(v,u):
    d=dist(v,u); a=np.radians(v); p=np.radians(u); r=MA(v,2)+d*np.cos(p); return np.stack([r*np.cos(a),r*np.sin(a),MA(v,1)+d*np.sin(p)],-1)
G=Surf(_man,.15,1.6,1/27.7)       # v = degrees round the engine, u = degrees round the section (0 outward, 90 up)
if (G(0.,0.)[1])[0]<0: G.ev*=-1
def _mk(W,F): F=np.asarray(F); s=solid(W,F); return s if s.volume()>0 else solid(W,F[:,::-1])
def quad(A,B_,C,D): return np.concatenate([np.stack(np.broadcast_arrays(A,B_,C),-1).reshape(-1,3),np.stack(np.broadcast_arrays(A,C,D),-1).reshape(-1,3)])
def sheet(O,C):
    """solid between two grids of points (a,b,3)"""
    a,b=O.shape[:2]; W=np.concatenate([O.reshape(-1,3),C.reshape(-1,3)]); o=a*b; i=np.arange(a-1)[:,None]*b; j=np.arange(b-1)[None]; k=j+1; e=(a-1)*b; F=[quad(i+j,i+k,i+b+k,i+b+j),quad(o+i+j,o+i+b+j,o+i+b+k,o+i+k)]; j,k=j[0],k[0]; i=i[:,0]
    return _mk(W,np.concatenate(F+[quad(j,o+j,o+k,k),quad(e+j,e+k,o+e+k,o+e+j),quad(i,i+b,o+i+b,o+i),quad(i+b-1,o+i+b-1,o+i+2*b-1,i+2*b-1)]))
def skin(S,vs,us,n0,n1,closed=False):
    """solid sheet on surface S between offsets n0 and n1"""
    vs=np.asarray(vs,float); us=np.asarray(us,float); P,N=S(vs[:,None],us[None,:]); a,b=len(vs),len(us); n0=np.broadcast_to(np.asarray(n0,float),(a,b)); n1=np.broadcast_to(np.asarray(n1,float),(a,b)); O,C=P+n1[...,None]*N,P+n0[...,None]*N
    if not closed: return sheet(O,C)
    W=np.concatenate([O.reshape(-1,3),C.reshape(-1,3)]); o=a*b; i=np.arange(a-1)[:,None]*b; j=np.arange(b)[None]; k=(j+1)%b; F=[quad(i+j,i+k,i+b+k,i+b+j),quad(o+i+j,o+i+b+j,o+i+b+k,o+i+k)]; j,k=j[0],k[0]; e=(a-1)*b
    return _mk(W,np.concatenate(F+[quad(j,o+j,o+k,k),quad(e+j,e+k,o+e+k,o+e+j)]))
def squash(P,N,nmax):
    r=np.hypot(P[...,0],P[...,1]); z=P[...,2]; av=r-np.where(z>-2280,tubes_out(np.maximum(z,-2286))+8.5,1468.5); nr=-(N[...,0]*P[...,0]+N[...,1]*P[...,1])/r; return np.clip(av/(nmax*np.maximum(nr,1e-3)),.06,1)
def hoop(S,v,prof,us,closed=False,nmax=0):
    """profile (s along v in mm, n outward) carried round the section at v. nmax: flatten it where the tubes are close"""
    pr=np.array(prof,float); a=np.sum(pr[:,0]*np.roll(pr[:,1],-1)-np.roll(pr[:,0],-1)*pr[:,1]); pr=pr if a>0 else pr[::-1]; us=np.asarray(us,float); sv=S.mm if S is not G else 180/PI/float(MA(v,2)); h,l=len(pr),len(us); P,N=S(v+pr[:,0][:,None]*sv,us[None,:]); n=np.broadcast_to(pr[:,1][:,None],(h,l)); n=n*(squash(P,N,nmax) if nmax else 1)
    W=(P+n[...,None]*N).transpose(1,0,2).reshape(-1,3); L=l if closed else l-1; i=np.arange(L)[:,None]*h; j=((np.arange(L)+1)%l)[:,None]*h; k=np.arange(h)[None]; q=(k+1)%h; F=[quad(i+k,i+q,j+q,j+k)]
    if not closed:
        c=_caps(pr); F+=[c[:,::-1],c+(l-1)*h]
    return _mk(W,np.concatenate(F))
def near(v): return min(abs((v-q+180)%360-180) for q in JT)
sgn=lambda v: v if v<=180 else v-360
def u_at(v,r,inner=False):
    """section angle where the bottom of the shell passes radius r"""
    a=math.degrees(math.atan2(Z_FLOOR-float(MA(v,1)),r-float(MA(v,2)))); return a+360 if inner else a
def u_open(v,n=84): return np.linspace(u_at(v,1557),u_at(v,1481,True),n)
def u_top(v):     # upper inner corner of the D
    u=np.arange(80,175.); P,N=G(v,u); r=np.hypot(P[:,0],P[:,1]); k=np.argmax(-(N[:,0]*P[:,0]+N[:,1]*P[:,1])/r>.72); return float(u[k])
UA=np.linspace(0,360,97)[:-1]; big=lambda s: max(s.decompose(),key=lambda q:q.volume())
Js=sorted(q%360 for q in JT); GOR=[(a+b)/2 for a,b in zip(Js[:-1],Js[1:])]      # joints and gore centres, 24..336
# ---------------------------------------------------------------- inlet: two swept arms, like trousers, from the round neck down into the ring at about 42 degrees
gp=8*180/PI/1580; AE=JT[0]-gp; _e=polar(float(MA(42,2)),42,float(MA(42,1))); _c=np.array([[1524,130,-1435.1],[1526,154,-1565],[1572,322,-1765],polar(1592,26,-1968),_e]); _t=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(_c,axis=0),axis=1))])
_q=CubicSpline(_t,_c,bc_type=((1,V(0,0,-1.)),(1,V(-math.sin(math.radians(42)),math.cos(math.radians(42)),0))))(np.linspace(0,_t[-1],160)); _r=np.array([polar(float(MA(a,2)),a,float(MA(a,1))) for a in np.arange(42.4,48.1,.4)]); _q=np.vstack([_q,_r]); _s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(_q,axis=0),axis=1))]); AC=CubicSpline(_s,_q); AT=AC.derivative()
L42=float(_s[159]); AL=float(np.interp(AE,np.degrees(np.arctan2(_q[100:,1],_q[100:,0])),_s[100:])); RA=255.; sst=lambda x,a,b: (lambda t: t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1))
def _arm(v,u,dd=0.):
    v,u=np.broadcast_arrays(np.asarray(v,float),np.asarray(u,float)); c=AC(v); t=AT(v); t=t/np.linalg.norm(t,axis=-1)[...,None]; dg=np.degrees(np.arctan2(c[...,1],c[...,0])); k=sst(v,0,500)[...,None]; rad=np.stack([c[...,0],c[...,1],0*v],-1); rad/=np.linalg.norm(rad,axis=-1)[...,None]
    e=(1-k)*V(1,0,0)+k*rad; e=e-t*(e*t).sum(-1)[...,None]; e/=np.linalg.norm(e,axis=-1)[...,None]; f=np.cross(e,t); a=np.radians(u); cs,sn=np.cos(a),np.sin(a); cy=130.
    dh=-cy*sn+np.sqrt(313.**2-(cy*cs)**2); dh=np.minimum(dh,np.where(sn<-.05,(cy+45)/np.maximum(-sn,.05),1e6)); w1=sst(v,15,190); w2=sst(v,560,L42); d=(1-w1)*dh+w1*RA; d=(1-w2)*d+w2*dist(np.maximum(dg,40.),u)-dd; return c+(d*cs)[...,None]*e+(d*sn)[...,None]*f
MY=V(1,-1,1); AS=[Surf(_arm,2.,1.5,1.),Surf(lambda v,u:_arm(v,u)*MY,2.,1.5,1.)]
for S in AS:
    if S(700.,0.)[1][0]<0: S.ev*=-1
av=np.concatenate([np.linspace(0,AL,52)]); ku=np.linspace(0,360,81)[:-1]; so=_arm(av[:,None],ku[None,:]); av2=av.copy(); av2[-1]=AL+3; si=_arm(av2[:,None],ku[None,:],SH); so[0,:,2]=-1435.1; si[0,:,2]=-1433
A_out,A_in=loft(so),loft(si); B_out,B_in=A_out.mirror((0,1,0)),A_in.mirror((0,1,0)); slotcut=ring(SLOT_O,SLOT_I,-2345,-2284,180); both=(A_out+B_out)-(A_in+B_in)-slotcut
m.add('inlet-arm',big(both.trim_by_plane((0,1,0),-1.5)),'hot',job='swept branch from the neck into the ring'); m.add('inlet-arm',big(both.trim_by_plane((0,-1,0),1.5)),'hot',job='swept branch from the neck into the ring')
def gore(a,b): return skin(G,np.linspace(a,b,max(6,int(abs(b-a)/2)+1)),UA,-SH,0,True)-slotcut
for a,b in zip(Js[:-1],Js[1:]): m.add('manifold-gore',gore(a+gp,b-gp),'hot',job='one sausage of the doughnut')
# raised weld down the centre crease, front, crotch and back
cv=np.arange(26,700,6.); cu=np.linspace(-180,0,181); Y=_arm(cv[:,None],cu[None,:])[...,1]; CF,CB=[],[]
for v,y in zip(cv,Y):
    if y[90]>=0: continue
    i=90+int(np.argmax(y[90:]>0)); j=int(np.argmax(y[90::-1]>0)); uf=cu[i-1]+(cu[i]-cu[i-1])*(-y[i-1])/(y[i]-y[i-1]); j=90-j; ub=cu[j+1]+(cu[j]-cu[j+1])*(-y[j+1])/(y[j]-y[j+1]); CF.append(_arm(v,uf)); CB.append(_arm(v,ub))
CF,CB=np.array(CF)*V(1,0,1),np.array(CB)*V(1,0,1); XS=(CF[-1]+CB[-1])/2; print('crotch at',XS.round(),'length of arm',round(AL)); m.add('crease-weld',bead(np.vstack([CF,CB[::-1]]),8,pitch=15),'braze',job='joins the two arms')
# ---------------------------------------------------------------- upper flange on the neck, bolts (ours), ribs
J=JOINTS['hx-manifold']; cx,cz,nb=J['p'][0],J['p'][2],J['n']; HXT=18; dg=360/nb
m.add('inlet-flange',flange(J['r'],309.9,18,nb,J['rb'],J['db']+1.2,2),'machined',T(cx,0,cz-19),job='bolts to the heat exchanger'); m.add('inlet-gasket',gasket(317,309.9,1.0),'copper',T(cx,0,cz-1.0))
Hb=around(nb,J['rb'],cz+HXT,centre=(cx,0)); m.add('inlet-flange-bolt',bolt(J['db'],HXT+36),'bolt',[A@T(0,0,1.6) for A in Hb]); m.add('inlet-flange-washer',washer(J['db'],1.6),'bolt',Hb)
Hn=[at((cx+J['rb']*math.cos(t),J['rb']*math.sin(t),cz-19),(0,0,-1)) for t in np.arange(nb)*2*PI/nb]; m.add('inlet-flange-washer',washer(J['db'],1.6),'bolt',Hn); m.add('inlet-flange-nut',nut(J['db']),'bolt',[A@T(0,0,1.6) for A in Hn])
pt=lambda k: np.array((cx+(J['rb']+9.6)*math.cos(2*PI*k/nb),(J['rb']+9.6)*math.sin(2*PI*k/nb),cz+HXT+6))
lw=lockwire(pt(.14),pt(.86),.8); m.add('flange-lockwire',lw,'stainless',[T(cx,0,0)@R('z',k*dg)@T(-cx,0,0) for k in range(0,nb,2)])
m.add('flange-neck-weld',bead([(cx+315*math.cos(t),315*math.sin(t),cz-21) for t in np.linspace(0,2*PI,160,endpoint=False)],3.6,True,12),'braze')
Mxz=np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1.]]); Myz=np.array([[0,0,1,0],[1,0,0,0],[0,1,0,0],[0,0,0,1.]])
m.add('flange-gusset',move(extr([(308,-19),(336,-19),(336,-25),(314,-62),(308,-62)],4,z=-2),Mxz),'hot',[T(cx,0,cz)@R('z',(k+.5)*dg) for k in range(0,nb,2) if abs(math.cos(math.radians((k+.5)*dg)))<.97],job='stiffens the neck under its flange')
# ---------------------------------------------------------------- arms: guide plates, frames, beads, welds, web, cable
def add_in(name,g,box_,mat='hot',job=''):
    g=g^box_
    if not g.is_empty(): m.add(name,big(g),mat,job=job)
OMc=[(31,0),(31,2.6)]+[(16*math.cos(t),9.3+16*math.sin(t)) for t in np.linspace(-.43,PI+.43,12)]+[(-31,2.6),(-31,0),(-11,0)]+[(13.2*math.cos(t),9.3+13.2*math.sin(t)) for t in np.linspace(PI+.58,-.58,9)]+[(11,0)]
def frame_at(v):
    c=AC(v); t=AT(v); t=t/np.linalg.norm(t); p,q=_arm(v,0.),_arm(v,90.); e=(p-c)/np.linalg.norm(p-c); return c,t,e,np.cross(e,t)
for S,sy,vin in((AS[0],1,A_in),(AS[1],-1,B_in)):
    F=V(1,sy,1)
    for h in(-95,0,95):      # long guide plates that follow the bend
        rows=[]
        for v in np.linspace(120,760,24): c,t,e,f=frame_at(v); q=np.linspace(-300,300,9)[:,None]; rows.append((c+f*h+e*q)*F)
        rows=np.array(rows); c,t,e,f=frame_at(400.); nrm=np.array([frame_at(v)[3]*F for v in np.linspace(120,760,24)])[:,None]; add_in('arm-guide-plate',sheet(rows+nrm*2.4,rows-nrm*2.4),vin,job='keeps the stream even round the bend')
    for v in(210,430,650):
        c,t,e,f=frame_at(float(v))
        for q in(-120,120): add_in('guide-plate-rod',cyl(8,560,z=-280,seg=12).transform(at((c+e*q)*F,f*F)[:3]),vin,job='spaces the guide plates')
    for v in(330.,600.,880.): m.add('internal-frame',hoop(S,v,[(-2,-SH),(2,-SH),(2,-SH-16),(10,-SH-16),(10,-SH-19),(-10,-SH-19),(-10,-SH-16),(-2,-SH-16)],np.linspace(0,360,57)[:-1],True) if v>450 else hoop(S,v,[(-2,-SH),(2,-SH),(2,-SH-16),(10,-SH-16),(10,-SH-19),(-10,-SH-19),(-10,-SH-16),(-2,-SH-16)],np.linspace(-40,220,50)),'hot',job='ring frame that keeps the sheet from fluttering')
    for v in(470.,745.,1020.):
        m.add('arm-omega-bead',hoop(S,v,OMc,np.linspace(0,360,73)[:-1],True,nmax=28),'hot',job='lets the arm grow when it is hot')
        for sg in(1,-1): P,N=S(v+sg*32.5,np.linspace(0,360,91)[:-1]); m.add('omega-weld',bead(P+N*squash(P,N,6)[:,None],4.2,True,24),'braze')
        st=[(-7,25.4),(7,25.4),(7,27.8),(-7,27.8)]; m.add('joint-cover-strap',hoop(S,v,st,np.linspace(-78,12,24)),'stainless',job='holds the joint round'); m.add('joint-cover-strap',hoop(S,v,st,np.linspace(16,118,26)),'stainless',job='holds the joint round'); F0=S.fr(v,14,26.5)
        for sg in(1,-1): m.add('strap-lug',box(18,7,27,1.5,base=True).translate((0,sg*9,0))+box(16,18,4.5,1,base=True).translate((0,sg*15,0)),'stainless',F0)
        A=F0@T(0,0,16); m.add('strap-bolt',bolt(8,32),'bolt',A@at((0,12.6,0),(0,1,0))); m.add('strap-nut',nut(8),'bolt',A@at((0,-12.6,0),(0,-1,0)))
        for u in(-78,118): m.add('strap-anchor',box(24,20,5,1.2,base=True),'stainless',S.fr(v,u,25.6)); m.add('strap-anchor-screw',bolt(5,4,'pan'),'bolt',S.fr(v,u,30.6))
    for a,b in((40,434),(506,709),(781,984),(1056,AL-30)):
        for u in(-28.,78.): e=np.linspace(a,b,int((b-a)/9)); m.add('arm-seam-weld',bead(S(e,np.full(len(e),u),np.full(len(e),.8))[0],4.4,pitch=15),'braze',job='lengthwise weld')
    for v,u in((255,28),(255,60)): A=S.fr(v,u); m.add('probe-boss',ring(15,4,-1,16,16),'machined',A,job='temperature probe'); m.add('probe-body',extr(poly(6,12),9)+cyl(8,24,seg=16)-cyl(4,60,seg=10,z=9),'stainless',A@T(0,0,16)); m.group(plug(9,30),A@T(0,0,40.1)); m.add('probe-lead',cyl(4,28,seg=10),'cable',A@T(0,0,70))
# web across the crotch, cable down the crease
zc_=float(XS[2])
for x in(XS[0]-70,XS[0]+70): g=box(8,520,230).translate((x,0,zc_-85))-move(cyl(170,40,z=-20,seg=48),at((x,0,zc_-270),(1,0,0)))-A_out-B_out; m.add('crotch-web',big(g),'hot',job='stiffens the fork')
XF=lambda z: float(np.interp(-z,-CF[:,2],CF[:,0])); z1=-1500.; cp=[(cx+352,0,cz-24),(XF(z1)+24,0,z1),(XF(z1-60)+24,0,z1-60),(XF(z1-60)+16,4,z1-190),(1640,14,-1900),(1566,0,-2120),(1557,0,-2296)]; m.group(loom(cp,4,5.2,60,90,seed=5),prefix='crease-')
m.add('crease-cable-bracket',box(26,44,5,1).translate((cx+346,0,cz-32))+box(5,44,30,1).translate((cx+342,0,cz-20)),'aluminium',job='carries the cable off the flange'); m.add('crease-cable-foot',box(6,46,34,1).translate((1548.2,0,-2314))+box(24,30,5,1).translate((1557,0,-2299)),'aluminium',job='end of the cable'); m.group(plug(13,44),at((1557,0,-2296.4)))
for z in(z1-8,z1-52): m.group(pclamp(13,12,16,5),T(XF(z)+24,0,z)@R('z',90)); m.add('crease-cable-pad',box(24,30,16,1).translate((XF(z)-2,0,z)),'hot')
# the bottom flange runs on across the gap: covers over the slot, bolted down
CV=[(1474.5,Z_FLOOR),(1474.5,-2245),(1509,-2245),(1509,Z_FLOOR+4),(1534,Z_FLOOR+4),(1534,Z_FLOOR),(1505.1,Z_FLOOR),(1505.1,-2249),(1478.5,-2249),(1478.5,Z_FLOOR)]
for k in range(4): a0=-38.5+19.25*k; m.add('slot-closing-plate',big(rev(CV,360,19.0).rotate((0,0,a0+.12))-A_out-B_out),'hot',job='closes the slot where no gas arrives'); m.add('closing-plate-weld',bead([(1512*math.cos(q),1512*math.sin(q),Z_FLOOR+4.6) for q in np.radians(np.linspace(a0+1,a0+18,40))],2.6,pitch=9),'braze')
for a0 in(-19.25,0,19.25): m.add('closing-plate-strap',rev([(1509.1,-2290),(1511.5,-2290),(1511.5,-2242.5),(1474.6,-2242.5),(1474.6,-2244.9),(1509.1,-2244.9)],360,1.4).rotate((0,0,a0-.7)),'stainless')
Q=[polar(1524,a,Z_FLOOR+4) for a in np.arange(-33.75,34,2.5)]; m.add('closing-plate-washer',washer(6.5,1),'bolt',[T(*p) for p in Q]); m.add('closing-plate-bolt',bolt(6.5,3,seg=8),'bolt',[T(p[0],p[1],p[2]+1) for p in Q])
m.add('closing-plate-rib',extr([(1511.6,Z_FLOOR+4.1),(1530,Z_FLOOR+4.1),(1511.6,-2256)],3.4,z=-1.7),'hot',[R('z',a)@Mxz for a in np.arange(-32.5,33,5)],job='props the cover')
# ---------------------------------------------------------------- expansion joints: rolled bead 32 thick, 25 proud
w=.43; out=[(16*math.cos(t),9.3+16*math.sin(t)) for t in np.linspace(-w,PI+w,12)]; inn=[(13.2*math.cos(t),9.3+13.2*math.sin(t)) for t in np.linspace(PI+.58,-.58,9)]; OM=[(31,0),(31,2.6)]+out+[(-31,2.6),(-31,0),(-11,0)]+inn+[(11,0)]
for v in JT:
    us=u_open(v,60); m.add('omega-joint',hoop(G,v,OM,us,nmax=28),'hot',job='lets the doughnut grow when it is hot')
    for sg in(1,-1): P,N=G(v+sg*32.5*180/PI/float(MA(v,2)),us); m.add('omega-weld',bead(P+N*1.0*squash(P,N,6)[:,None],4.2,pitch=24),'braze')
    ut=u_top(v); du=lambda mm_: math.degrees(mm_/float(MA(v,0)+27)); st=[(-7,25.4),(7,25.4),(7,27.8),(-7,27.8)]; ends=(us[0]+du(16),ut-du(26))
    for a,b in((ends[0],14-du(9)),(14+du(9),ends[1])): m.add('joint-cover-strap',hoop(G,v,st,np.linspace(a,b,26)),'stainless',job='holds the joint round')
    F0=G.fr(v,14,26.5)
    for sg in(1,-1): m.add('strap-lug',box(18,7,27,1.5,base=True).translate((0,sg*9,0))+box(16,18,4.5,1,base=True).translate((0,sg*15,0)),'stainless',F0)
    A=F0@T(0,0,16); m.add('strap-bolt',bolt(8,32),'bolt',A@at((0,12.6,0),(0,1,0))); m.add('strap-nut',nut(8),'bolt',A@at((0,-12.6,0),(0,-1,0)))
    for u in ends: m.add('strap-anchor',box(24,20,5,1.2,base=True),'stainless',G.fr(v,u,25.6)); m.add('strap-anchor-screw',bolt(5,4,'pan'),'bolt',G.fr(v,u,30.6))
# ---------------------------------------------------------------- slot ring, blades, adapter flange
JN=JOINTS['manifold-nozzle']; zf=-2324.8; nn=JN['n']
m.add('slot-inner-lip',rev([(1474.5,Z_FLOOR-3),(1474.5,-2334),(1478,-2334),(1478,Z_FLOOR-3)],180)+ring(SLOT_I,1474.5,Z_FLOOR-3,Z_FLOOR,180),'hot',job='inner edge of the gas slot')
m.add('slot-outer-wall',ring(1505,SLOT_O,zf,-2252,180)+ring(1540,1504,Z_FLOOR-3,Z_FLOOR,180),'hot',job='outer edge of the gas slot, carries the adapter flange')
m.add('adapter-flange',flange(JN['r'],SLOT_O,12,nn,JN['rb'],JN['db']+1.4,1.6),'machined',T(0,0,JN['p'][2]),job='bolts to the nozzle extension')
Pl=[(1505,-2253),(1505,-2246),(1508,-2232),(1515,-2220),(1525,-2212),(1525,-2208),(1512,-2216),(1504,-2229),(1500,-2246),(1500,-2253)]
m.add('slot-bell-lip',rev(Pl,360,22.6),'hot',[R('z',42+23*k+.2) for k in range(12)],job='leads the gas into the slot')
a=np.radians(np.linspace(0,62,8)); C=np.array([(70*(1-math.cos(q)),70*math.sin(q)) for q in a]); d=np.gradient(C,axis=0); d/=np.linalg.norm(d,axis=1)[:,None]; n=np.stack([-d[:,1],d[:,0]],1)*1.6; Bp=np.vstack([C+n,(C-n)[::-1]])
for s in(1,-1):      # blade: outline in (tangent, up), thickness radial
    b=extr([(x*-s,y) for x,y in Bp],18.6); m.add('slot-turning-blade',b,'hot',[R('z',s*v)@np.array([[0,0,1,SLOT_I+.6],[1,0,0,0],[0,1,0,Z_FLOOR-20],[0,0,0,1.]]) for v in np.arange(43.5,179,3)],job='turns the gas down into the slot')
gst=180/nn; m.add('flange-stiffener',extr([(1505.2,zf),(1541,zf),(1541,zf+4),(1532,Z_FLOOR-3.2),(1505.2,Z_FLOOR-3.2)],4,z=-2),'hot',[R('z',gst*(1+2*k))@Mxz for k in range(nn)],job='gusset between adapter flange and shell')
fins=set()
for v in JT:
    for sg in(1,-1):
        k=round(((v+sg*2.4)/gst-1)/2); q=gst*(1+2*k)
        while near(q)<1.35: k+=sg; q=gst*(1+2*k)
        u0=u_at(q,1543); us=np.linspace(u0,u0+math.degrees(150/float(MA(q,0))),14); P=G(q,us)[0]; r=np.hypot(P[:,0],P[:,1]); pts=[(1530,zf),(1544,zf)]+[(r[-1]+3,P[-1,2]-3)]+[(x-.5,z_+.5) for x,z_ in zip(r[::-1],P[::-1,2])]+[(1530,Z_FLOOR-3.2)]; m.add('joint-fin',extr(pts,4.5,z=-2.25),'hot',R('z',q)@Mxz,job='slim fin from the flange to the shell beside each joint')
# ---------------------------------------------------------------- inside: frames and struts
TF=[(-2,-SH),(2,-SH),(2,-SH-16),(10,-SH-16),(10,-SH-19),(-10,-SH-19),(-10,-SH-16),(-2,-SH-16)]
for v in map(sgn,GOR): m.add('internal-frame',hoop(G,v,TF,np.linspace(u_at(v,1545),u_at(v,1481,True)-6,56)),'hot',job='ring frame that keeps the sheet from fluttering')
LN_=[(-30,-SH),(-14,-SH),(-10,-SH-4),(27,-SH-4),(27,-SH-6),(-11,-SH-6),(-15,-SH-2),(-30,-SH-2)]
for v in JT: m.add('joint-flow-sleeve',hoop(G,v,LN_,np.linspace(u_at(v,1545),u_at(v,1481,True)-6,56)),'hot',job='bridges the gap inside the joint, fixed on one side')
def strut(v,ua,ub,rr):
    A,B=G(v,ua,-SH-4.)[0],G(v,ub,-SH-4.)[0]; m.add('internal-strut',sweep([A,B],rr)-sweep([A+(A-B)*.01,B+(B-A)*.01],rr*.72),'hot',job='ties the outer wall to the flat side'); dd=rr*2.0
    for u in(ua,ub): f=math.degrees(dd/float(dist(v,u))); g=dd*180/PI/float(MA(v,2)); m.add('strut-pad',skin(G,np.linspace(v-g,v+g,4),np.linspace(u-f,u+f,6),-SH-4.2,-SH),'hot'); d=(B-A) if u==ua else (A-B); d=d/np.linalg.norm(d); m.add('strut-collar',ring(rr*1.42,rr,0,rr*.9,14),'braze',at(G(v,u,-SH-4.)[0]+d*rr*.35,d))
for v in map(sgn,GOR):
    k=float(MA(v,0))/273
    for q in(-5.6,5.6): strut(v+q,8,176,15*k+3); strut(v+q*.9,62,-34,11*k+2)
# ---------------------------------------------------------------- outside sheet work
for v in map(sgn,GOR): e=np.linspace(v-9.2,v+9.2,46); m.add('gore-seam-weld',bead(G(e,np.full(46,-24.),np.full(46,.8))[0],4,pitch=17),'braze')
def rpatch(v,u,w,h,rnd=.28,k=9):
    """grid for a patch with round corners, w along the doughnut, h round the section (mm)"""
    dv=57.3/(float(MA(v,2))+float(dist(v,u))*math.cos(math.radians(u))); du=57.3/float(dist(v,u)); t=np.linspace(-1,1,k); rw=min(w,h)*rnd; g=np.linspace(-w/2,w/2,k+4); hh=np.where(np.abs(g)>w/2-rw,h/2-rw+np.sqrt(np.maximum(rw**2-(np.abs(g)-w/2+rw)**2,rw**2*.04)),h/2); return (v+g*dv)[:,None],u+t[None,:]*hh[:,None]*du
PATCH=((-80,-40,120,90),(-84,46,150,80),(100,20,130,80),(-125,5,110,80),(150,30,90,60),(62,-46,140,90)); TXT=(('NO STEP',-57.4,48,42),('NO STEP',62,48,42),('NO STEP',-106.6,22,38),('F-1 EXH',-83,20,30)); PLT=((-103,-22),(-51.6,20),(108.4,5))
for v,u,w,h in PATCH:
    vs,us=rpatch(v,u,w,h); A,N=G(vs,us); a,b=A.shape[:2]; m.add('repair-patch',sheet(A+N*2.4,A),'hot',job='welded over an old dent'); E=[(i,0) for i in range(a)]+[(a-1,j) for j in range(1,b)]+[(i,b-1) for i in range(a-2,-1,-1)]+[(0,j) for j in range(b-2,0,-1)]; m.add('patch-weld',bead(np.array([(A+N)[i,j] for i,j in E]),3.2,True,12),'braze')
TV=(52.4,74.6,97,119.2)                                         # pressure tappings
PORT=((-62,-12),(85,-12),(-150.5,4)); LIFT=((51,60),(-51,60),(164,52),(-164,52))
keep=[(a,b,3.6,24) for a,b in PORT+LIFT]+[(a,b,w/60+1,h/8+7) for a,b,w,h in PATCH]+[(a,b,4.6,13) for _,a,b,_ in TXT]+[(a,b,2.4,10) for a,b in PLT]+[(s*a,46,1,14) for a in TV for s in(1,-1)]
stud1=cyl(2.6,20,seg=8)+cyl(5,2.2,3.2,8); clip=ring(9,2.6,0,1.2,10); S1=[]
for v in map(sgn,GOR):
    for u in(-46,-8,30,54):
        for q in ((7.6,3.8,0,-3.8,-7.6) if abs(v)>14 else (6,2,-2,-6)):
            if (abs(v)<14 and u>20) or any(abs((v+q-a+180)%360-180)<w and abs(u-b)<h for a,b,w,h in keep): continue
            S1.append(G.fr(v+q,u))
m.add('lagging-stud',stud1,'stainless',S1,job='held the insulation blanket'); m.add('lagging-clip',clip,'stainless',[A@T(0,0,13) for A in S1])
# drain bosses with caps on wires
boss=rev([(0,-1),(21,-1),(21,4),(16,9),(16,24),(14.5,25.5),(0,25.5)],20); cap=(extr(poly(6,13.5),12)^cyl(13.5,12,11.5,20))+ring(15,8,0,2,20); A=[G.fr(v,-57) for v in(-49.8,-73,-107,-129,49.8,73,107,129,152)]
m.add('drain-boss',boss,'machined',A,job='lets water out of the low point'); m.add('drain-washer',washer(16,1.6),'copper',[a@T(0,0,25.5) for a in A]); m.add('drain-cap',cap,'stainless',[a@T(0,0,27.1) for a in A]); m.add('drain-cap-lug',box(16,14,3,.8,base=True)+cyl(3,9,seg=8),'stainless',[a@T(44,0,0) for a in A]); m.add('drain-cap-wire',lockwire((44,0,8.),(13,0,32.),1.0),'stainless',A)
# pressure taps: boss, fitting, thin tube along the crown, blocks on posts
tb=rev([(0,-1),(15,-1),(15,3),(11,7),(11,16),(0,16)],16); rt=4.8; nt=46; u_run=lambda v,k: float(np.interp(v,[90,130],[66,44]))+math.degrees(k*17/float(dist(v,66)+nt)); fit_=bnut(rt)
for s in(1,-1):
    for k,v0 in enumerate(TV):
        A=G.fr(s*v0,40); m.add('pressure-tap-boss',tb,'machined',A,job='pressure tapping'); m.add('tap-fitting-union',extr(poly(6,8.4),5),'aluminium',A@T(0,0,16)); m.add('tap-fitting-nut',fit_[1][1],'stainless',A@T(0,0,21))
        vs=np.arange(v0+2.2,150.1,1.6); P=[G.fr(s*v0,40,21.2)[:3,3],G.fr(s*v0,40,nt)[:3,3]]+[G(s*q,u_run(q,k),nt)[0] for q in vs]; m.add('tap-tube',sweep(bend(P,16,18),rt),'stainless',job='runs to the instrument plate')
    for v0 in [q for q in np.arange(24+11.14-4.5,147,22.2857/2) if near(q)>2.4]+[146.5]:
        n_=sum(1 for q in TV if q+2.6<v0)
        if not n_: continue
        P=[G(s*v0,u_run(v0,k),nt)[0] for k in range(n_)]; c=np.mean(P,0); B0,N=G(s*v0,u_run(v0,(n_-1)/2)); t=V(-math.sin(math.radians(s*v0)),math.cos(math.radians(s*v0)),0); N=N-t*(N@t); N/=np.linalg.norm(N); A=np.eye(4); A[:3,0]=np.cross(N,t); A[:3,1]=N; A[:3,2]=t; A[:3,3]=c
        for q,sh,mt in comb([rt]*n_,17,14,20,5): m.add('tap-'+q,sh,mt,A)
        B=A@at((0,-10.1,0),(0,-1,0),(0,0,1)); L=float((c-B0)@N)-10.1; W=n_*17+22; m.add('tap-post',(box(3,W*.8,L-2.5,.5,base=True)-move(cyl(7,40,seg=14,z=-20),at((0,0,L*.5),(1,0,0))))+box(16,W*.8,3,.6,base=True).translate((6,0,0))+box(24,W*.8,3,.6,base=True).translate((6,0,L-3.2)),'aluminium',B)
    A=G.fr(s*151,u_run(151,1.5)); m.add('instrument-plate',box(5,110,66,2,base=True)+box(26,96,4,1,base=True).translate((s*10,0,0)),'painted_blue',A); m.add('instrument-nut',nut(9),'stainless',[A@at((s*2.6,y,nt),(s,0,0)) for y in np.linspace(-34,34,5)])
# hangers from the chamber bands
HV=[sgn(v+q) for v in GOR for q in(-5.2,5.2)]; OB={}      # what already sits on the chamber bands, so that our brackets stand between it
try:
    for n_,v_,f_,mt_,M_ in load('chamber')[0]:
        if not any(q in n_ for q in('box-clip','stud','turnbuckle','lug','straddle')) or 'bolt' in n_ or 'washer' in n_: continue
        for A in M_:
            p=A[:3,:3]@((v_.min(0)+v_.max(0))/2)+A[:3,3]
            for z,h in BANDS:
                if abs(p[2]-z)<45 and math.hypot(p[0],p[1])>tubes_out(z)-5: OB.setdefault(z,[]).append(math.degrees(math.atan2(p[1],p[0])))
except Exception as e: print('no chamber yet',e)
def clear(v,z): return min([abs((v-q+180)%360-180) for q in OB.get(z,[])]+[4.])
E1=(move(cyl(11,11,z=-5.5,seg=18),at((0,0,0),(0,1,0)))+cyl(5.5,42,seg=12))-move(cyl(5.1,30,z=-15,seg=12),at((0,0,0),(0,1,0)))
def ears(h,b): e=extr([(-b,0),(b,0),(b*.62,h+4),(b*.3,h+9),(-b*.3,h+9),(-b*.62,h+4)],5,z=-2.5)-cyl(5.1,20,z=-10,seg=12).translate((0,h,0)); return union([move(e,np.array([[1,0,0,0],[0,0,-1,y],[0,1,0,0],[0,0,0,1.]])) for y in(-9,9)])
pin=cyl(5,34,seg=12,z=-17)+cyl(8,4,seg=16,z=13); cot=cyl(1.4,16,z=-8,seg=6); br=box(30,74,5,1,base=True)-cyl(4.3,30,z=-9,seg=10).translate((0,28,0))-cyl(4.3,30,z=-9,seg=10).translate((0,-28,0))+ears(30,13); cl=ears(30,14)
def link(pa,pb,tn):
    d=pb-pa; L=np.linalg.norm(d); d/=L; Up=np.cross(tn,d); A=at(pa,d,Up); Bk=at(pb,-d,Up); m.add('hanger-eye',E1,'steel',[A,Bk]); m.add('hanger-barrel',extr(poly(6,10.5),max(L-60,8)),'steel',A@T(0,0,30),job='turnbuckle'); m.add('hanger-locknut',nut(9),'bolt',[A@T(0,0,30)@R('x',180),Bk@T(0,0,30)@R('x',180)])
    m.add('hanger-pin',pin,'ground',[at(p_,tn) for p_ in(pa,pb)]); m.add('hanger-cotter',cot,'stainless',[at(p_-tn*14.6,Up) for p_ in(pa,pb)])
for v0 in HV:
    zt0=G.fr(v0,float(np.interp(abs(v0),[24,90,180],[104,97,84])))[2,3]; bz0=min(z for z,h in BANDS if z>zt0+48); v=max([v0+q for q in np.arange(-2.8,2.81,.4) if near(v0+q)>3.2],key=lambda q: clear(q,bz0)-.05*abs(q-v0))
    u=float(np.interp(abs(v),[24,90,180],[104,97,84])); C=G.fr(v,u); ztop=C[2,3]; bz=min([(z,h) for z,h in BANDS if z>ztop+48],key=lambda q:q[0]); rb=float(tubes_out(bz[0]))+(31.5 if bz[1] else 5.5); Rv=R('z',v); tn=Rv[:3,1]; B=Rv@T(rb,0,bz[0])@at((0,0,0),(1,0,0),(0,0,1))
    m.add('hanger-bracket',br,'steel',B,job='bolted to a chamber band'); m.add('hanger-bracket-bolt',bolt(8,4.8),'bolt',[B@T(0,y,6.2) for y in(-28,28)]); m.add('hanger-bracket-washer',washer(8,1.2),'bolt',[B@T(0,y,5) for y in(-28,28)])
    Csh=at(C[:3,3],C[:3,2],np.cross(tn,C[:3,2])); f=math.degrees(30/float(dist(v,u))); g=34*57.3/float(MA(v,2)); m.add('hanger-saddle',skin(G,np.linspace(v-g,v+g,5),np.linspace(u-f,u+f,7),0,4),'hot',job='spreads the load into the sheet'); m.add('saddle-rivet',bolt(6,3.5,'pan',8),'bolt',[G.fr(v+x*g*.78,u+y*f*.74,4) for x in(-1,1) for y in(-1,1)])
    m.add('saddle-clevis',cl,'steel',Csh@T(0,0,3)); link((B@V(0,0,30,1))[:3],(Csh@V(0,0,33,1))[:3],tn)
# seal strips where the doughnut meets the tubes
for v in map(sgn,GOR):
    for q in(-4.8,4.8):
        e=np.linspace(v+q-4.6,v+q+4.6,9); U=np.array([u_top(x) for x in e]); us=np.stack([U-7,U-3,U+2.],1); P,N=G(e[:,None],us); er=np.stack([np.cos(np.radians(e)),np.sin(np.radians(e)),0*e],1); rr=np.array([float(tubes_out(p[2]+26))+6.5 for p in P[:,2]]); up=V(0,0,1)
        C=np.stack([P[:,0]+N[:,0]*.3,P[:,1]+N[:,1]*.8,P[:,2]+up*3,er*rr[:,None]+up*(P[:,2,2]+26)[:,None]],1); O=C+np.stack([N[:,0],N[:,1],N[:,1]*.7+up*.7,er*.8+up*.6],1)*1.8; m.add('seal-strip',sheet(O,C),'shingle',job='closes the gap to the tubes'); m.add('seal-strip-screw',bolt(5,2,'pan',8),'bolt',[G.fr(x,u_top(x)-5,2.4) for x in np.linspace(v+q-4,v+q+4,4)])
# stencil and plates
for tx,v,u,h in TXT:
    for i,c in enumerate(tx):
        if c!=' ': m.add('stencil-letter',text(c,h,1.6),'stencil',G.fr(v+(i-(len(tx)-1)/2)*h*.84*57.3/1790,u,-.5))
for v,u in PLT: m.group(dataplate(90,52,1.6,int(abs(v))),G.fr(v,u,.6))
# tie links from the neck to a chamber band
br2=box(70,30,5,1,base=True)-cyl(4.3,30,z=-9,seg=10).translate((26,0,0))-cyl(4.3,30,z=-9,seg=10).translate((-26,0,0))+ears(30,13); up=V(0,0,1)
for s in(1,-1):
    for zq in(-1531.6,-1633.2):
        S=AS[0 if s>0 else 1]; C=S.fr(-zq-1436,s*127. if s>0 else 127.); C=at(C[:3,3],C[:3,2],np.cross(up,C[:3,2])); an=math.degrees(math.atan2(C[1,3],C[0,3]))+s*3.2; an=max(an+np.arange(-3,3.1,.5),key=lambda q: clear(q,min((z for z,h in BANDS),key=lambda z:abs(z-zq)))-.05*abs(q-an)); Rv=R('z',an); B=Rv@T(float(tubes_out(zq))+31.5,0,zq)@at((0,0,0),(1,0,0),(0,1,0)); m.add('neck-tie-bracket',br2,'steel',B,job='bolted to a chamber band'); m.add('hanger-bracket-bolt',bolt(8,4.8),'bolt',[B@T(x,0,6.2) for x in(-26,26)]); m.add('hanger-bracket-washer',washer(8,1.2),'bolt',[B@T(x,0,5) for x in(-26,26)])
        m.add('neck-tie-pad',skin(S,np.linspace(-zq-1436-26,-zq-1436+26,3),np.linspace(119,135,7),0,4),'hot'); m.add('saddle-clevis',cl,'steel',C@T(0,0,3)); link((B@V(0,0,30,1))[:3],(C@V(0,0,33,1))[:3],up)
# bonding straps over the joints
for v in JT:
    for u in(-33,34):
        sv=57.3/float(MA(v,2)+dist(v,u)*math.cos(math.radians(u))); x=np.array([-66,-56,-44,-32,-20,-7,7,20,32,44,56,66]); n=np.array([10,10,12,22,32,36,36,32,22,12,10,10.]); P=G(v+x*sv,np.full(12,float(u)),n)[0]; m.add('bonding-strap',sweep(P,[(-1.4,-8),(1.4,-8),(1.4,8),(-1.4,8)] if False else [(-8,-1.4),(8,-1.4),(8,1.4),(-8,1.4)],up=np.cross(P[1]-P[0],G(v,u)[1])),'braid',job='carries earth current over the joint')
        for q in(-61,61): A=G.fr(v+q*sv,u); m.add('bond-boss',cyl(9,9,8,14,z=-.6),'machined',A); m.add('bond-screw',bolt(6,6,seg=8),'bolt',A@T(0,0,12.6)); m.add('bond-washer',washer(6,1.2),'bolt',A@T(0,0,11.4))
# inspection ports, lifting lugs, probes on the neck
hd=pipe([(-24,0,0),(-24,0,26),(24,0,26),(24,0,0)],3.4,r=8)
for v,u in PORT:
    A=G.fr(v,u); m.add('port-boss',rev([(46,-13),(62,-13),(70,-6),(70,0),(64,5),(64,14),(46,14)],48),'machined',A,job='opening to look inside'); m.add('port-gasket',ring(63,46,14,15.5,48),'copper',A); m.add('port-cover',flange(64,8,8,12,56,7.2,1.2)+rev([(0,0),(9,0),(44,2),(44,11),(38,13),(0,13)],40),'machined',A@T(0,0,15.5)); Q=[A@M for M in around(12,56,23.5)]; m.add('port-washer',washer(6.5,1),'bolt',Q); m.add('port-bolt',bolt(6.5,20,seg=8),'bolt',[q@T(0,0,1) for q in Q]); m.add('port-handle',hd,'stainless',A@T(0,0,28.4)); m.add('port-weld',bead([(71*math.cos(t),71*math.sin(t),-3.4*abs(math.sin(t))**2*2) for t in np.linspace(0,2*PI,44,endpoint=False)],3.4,True,10),'braze',A)
lg=move(extr([(-34,-4),(34,-4),(34,6),(16,40),(8,48),(-8,48),(-16,40),(-34,6)],12,holes=[(0,30,10)],z=-6),Mxz); 
for v,u in LIFT: A=G.fr(v,u); m.add('lifting-lug',lg,'steel',A,job='for the hoist'); m.add('lifting-lug-pad',box(96,44,6,1.5).translate((0,0,1.5))-box(68.4,12.4,20),'hot',A)
for i,c in enumerate('NO STEP'):
    if c!=' ': m.add('stencil-letter',text(c,34,1.6),"stencil",AS[0].fr(882+(i-3)*29,48.,-.5))
m.save()
