"""Inside surfaces along the path of one drop of kerosene, and the path itself.
  python cad/ride.py          -> cad/out/ride_web.glb  (nodes "<part id>-in") and path "drop" in cad/out/paths.json
Same dimensions as f1.py (class P). Every surface is a parametric grid whose normals face the liquid; openings are cut by clip().
Reconstruction for teaching: blade shapes, valve insides, slot and doublet angles are assumed; see NOTE and the out/ride.json file."""
import os,sys,json,math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import f1
from f1 import I,PI
p=f1.P(); X=p.tp_x; ZF=p.z_fuel_out; DEG=PI/180; PIT=2*PI/p.n_tubes
K_DOWN,K_UP=-16,-17             # tube numbers used by the drop: even = down, odd = up; the up tube opens beside the feed passage at -33.75 deg
J_DOWN,J_UP=-16.25,-17.25       # which half of each bifurcated pair
A_FEED=-33.75*DEG; Q_RING=14.45    # radial feed passage and the fuel ring the drop leaves by
CANT=20*DEG                     # assumed half angle of the doublet
OUT={}
def unit(a): return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-12)
def A(*x): return np.array(x,float)
def pol(r,th,z,x0=0): r,th,z=np.broadcast_arrays(np.asarray(r,float),th,z); return np.stack([x0+r*np.cos(th),r*np.sin(th),z],-1)
def add(name,*ms): OUT.setdefault(name,[]).extend(ms)
def grid(P,liq=None,wrap=False,flip=False):
    """P (n,m,3). liq: points in the liquid, broadcastable to P, decides which way normals face"""
    n,m=P.shape[:2]; du=np.gradient(P,axis=0); dv=(np.roll(P,-1,1)-np.roll(P,1,1))/2 if wrap else np.gradient(P,axis=1); N=unit(np.cross(du,dv))
    i,j=np.meshgrid(np.arange(n-1),np.arange(m if wrap else m-1),indexing='ij'); a=i*m+j; b=(i+1)*m+j; c=(i+1)*m+(j+1)%m; d=i*m+(j+1)%m
    T=np.concatenate([np.stack([a,b,c],-1).reshape(-1,3),np.stack([a,c,d],-1).reshape(-1,3)])
    s=np.sign(((np.broadcast_to(liq,P.shape)-P)*N).sum()) if liq is not None else (-1 if flip else 1)
    if s<0: N=-N; T=T[:,::-1]
    return P.reshape(-1,3),N.reshape(-1,3),T
def clip(M,f,keep=1):
    """keep the part of a mesh where keep*f(points)>0, cut exactly along f=0"""
    V,N,T=M; g=lambda q:keep*f(q); s=g(V)>0; k=s[T].sum(1); C=T[(k>0)&(k<3)]
    if len(C):
        for _ in range(2):                                  # rotate each cut triangle so that its first corner is inside and its last outside
            m=~(s[C[:,0]]&~s[C[:,2]]); C[m]=np.roll(C[m],-1,1)
        two=s[C[:,1]]; a,b,c=C.T; E=np.concatenate([np.stack([np.where(two,b,a),np.where(two,c,b)],1),np.stack([a,c],1)]); U,inv=np.unique(E,axis=0,return_inverse=True); inv=inv.ravel()
        lo=np.zeros(len(U));hi=np.ones(len(U)); A_,B_=V[U[:,0]],V[U[:,1]]
        for _ in range(18): m=(lo+hi)/2; o=g(A_+(B_-A_)*m[:,None])>0; lo=np.where(o,m,lo);hi=np.where(o,hi,m)
        n0=len(V); x,y=n0+inv[:len(C)],n0+inv[len(C):]; new=np.concatenate([np.stack([a,b,x],1)[two],np.stack([a,x,y],1)]); V=np.concatenate([V,A_+(B_-A_)*lo[:,None]]); N=np.concatenate([N,unit(N[U[:,0]]*(1-lo[:,None])+N[U[:,1]]*lo[:,None])]); T=np.concatenate([T[k==3],new])
    else: T=T[k==3]
    u,inv=np.unique(T,return_inverse=True); return V[u],N[u],inv.reshape(-1,3)
def lathe(prof,o,ax,m=64,a0=0,a1=2*PI,xd=None):
    """profile [(radius, distance along axis)] with the liquid on its LEFT; sharp corners stay sharp"""
    o=A(*o); ax=unit(A(*ax)); xd=unit(np.cross(ax,A(1,0,0) if abs(ax[0])<.9 else A(0,1,0))) if xd is None else A(*xd); yd=np.cross(ax,xd); pr=np.array(prof,float); th=np.linspace(a0,a1,m+1); C=np.cos(th)[:,None]*xd+np.sin(th)[:,None]*yd
    d=unit(np.diff(pr,axis=0)); runs=[]; st=0
    for i in range(1,len(d)):
        if d[i]@d[i-1]<.86: runs.append((st,i)); st=i
    runs.append((st,len(d))); O=[]
    for a,b in runs:
        q=pr[a:b+1]; dd=d[a:b]; t=unit(np.concatenate([dd[:1],dd[:-1]+dd[1:],dd[-1:]])); nl=np.stack([-t[:,1],t[:,0]],-1)
        P=o+q[:,0,None,None]*C+q[:,1,None,None]*ax; N=nl[:,0,None,None]*C+nl[:,1,None,None]*ax; V,_,T=grid(P); f=np.cross(V[T[:,1]]-V[T[:,0]],V[T[:,2]]-V[T[:,0]]); N=N.reshape(-1,3)
        if (f*N[T[:,0]]).sum()<0: T=T[:,::-1]
        O.append((V,N,T))
    return join(O)
def fine(prof,step):
    """split long profile lines: clip() only sees corners"""
    o=[prof[0]]
    for a,b in zip(prof[:-1],prof[1:]): n=max(1,int(math.hypot(b[0]-a[0],b[1]-a[1])/step)); o+=[(a[0]+(b[0]-a[0])*k/n,a[1]+(b[1]-a[1])*k/n) for k in range(1,n+1)]
    return o
def join(L):
    n=0;V,N,T=[],[],[]
    for v,k,t in L: V.append(v);N.append(k);T.append(t+n); n+=len(v)
    return np.concatenate(V),np.concatenate(N),np.concatenate(T)
def frames(C):
    t=unit(np.gradient(C,axis=0)); u=np.zeros_like(t); q=np.cross(t[0],A(.3,.2,.93)); u[0]=unit(q)
    for i in range(1,len(C)): u[i]=unit(u[i-1]-t[i]*(u[i-1]@t[i]))
    return t,u,np.cross(t,u)
def sweep(C,r,m=36):
    C=np.asarray(C,float); t,u,v=frames(C); r=np.broadcast_to(r,len(C)); a=np.linspace(0,2*PI,m,endpoint=False)
    return grid(C[:,None]+r[:,None,None]*(np.cos(a)[None,:,None]*u[:,None]+np.sin(a)[None,:,None]*v[:,None]),C[:,None],True)
def flipn(M): return M[0],-M[1],M[2][:,::-1]
def toward(M,c):   # make every normal face the axis line / point set given by function c(points)
    V,N,T=M; s=np.sign(((c(V)-V)*N).sum()); return M if s>0 else flipn(M)
def cyl(o,ax):      # signed distance to a cylinder's axis, as a function
    o,ax=A(*o),unit(A(*ax)); return lambda q:np.linalg.norm(np.cross(q-o,ax),axis=-1)
def along(pts,rad,step): w=f1.path(pts,rad); n=max(2,int(w.length/step)); return np.array([tuple(w@(i/n)) for i in range(n+1)])
def dens(P,step):
    P=np.asarray(P,float); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; g=np.linspace(0,L[-1],max(2,int(L[-1]/step)+1)); return np.stack([np.interp(g,L,P[:,i]) for i in range(3)],-1)
# =============================================================== 1. inlet elbow, plenum, pump
yi,zi=p.fi(); cF,sF=f1._fi_dir(); rI=p.d_fuel_in/2; zb=19.0*I
IN_AX=A(0,-cF,-sF); IN_O=A(X,-yi,zi); ELB=[(X,-p.y_fuel_in,p.z_fuel_face),(X,-(yi+12.2*I*cF),zi+12.2*I*sF*-1 if False else zi+12.2*I*sF),(X,-yi,zi)]
IN_O=A(X,-yi,zi); INd=unit(A(0,cF,-sF))        # flow direction into the pump
Ce=along(ELB,9.5*I,22); Ce=np.concatenate([[Ce[0]+A(0,0,5*I)],Ce]) if False else Ce
def joint(C,r,at,w=2.2,d=2.0):          # shallow groove where two flanges meet
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))]; L_=L[-1]; s=np.unique(np.r_[L,*[[a-w,a-w+.3,a+w-.3,a+w] for a in at]]); s=s[(s>=0)&(s<=L_)]
    q=np.stack([np.interp(s,L,C[:,i]) for i in range(3)],-1); return q,r+d*np.array([any(abs(x-a)<w-.2 for a in at) for x in s])
add('fuel-inlet-elbow-1',sweep(Ce[::2],rI,36)); add('fuel-inlet-elbow-2',sweep(Ce[::3]*A(1,-1,1),rI,20))
ZP=lambda *q:[(r*I,(ZF+z*I if z<=0 or True else z)) for r,z in q]
z0=(18.6*I-ZF)/I                      # plenum floor, inches from the outlet plane
# casing, upward: liquid lies on the left when going up the outer wall
cas=ZP((4.6,z0-.2),(10.6,z0-.2),(11.0,z0+.1),(11.2,z0+.6),(11.2,-10.6),(11.0,-10.1),(10.4,-9.85),(8.9,-9.7),(8.2,-9.45),(7.86,-9.0),(7.8,-8.6),(7.8,-5.75),(7.9,-5.45),(7.8,-5.25),(7.35,-5.15))
def inl(y): return f1.inlet_sec(p,y)     # centre height, half width, half height of the inlet branch: round at the flange, a wide oval at the plenum
def inlet(s):
    def f(q): zc,a,b=inl(np.abs(q[...,1])); return np.where((q[...,1]*s>0)&(q[...,2]>18.62*I),(np.sqrt(((q[...,0]-X)/a)**2+((q[...,2]-zc)/b)**2)-1)*50,99.)
    return f
W=lathe(fine(cas,1.6*I),(X,0,0),(0,0,1),84)
for s in (-1,1): W=clip(W,inlet(s))
add('fuel-volute',W,lathe(ZP((2.72,-9.68),(2.95,-9.72),(3.5,-9.95),(4.1,-10.4),(4.45,-11.0),(4.6,-11.8),(4.6,z0-.2)),(X,0,0),(0,0,1),72))
rPl=lambda q:np.hypot(q[:,0]-X,q[:,1])-np.interp(q[:,2],[c[1] for c in cas[3:]],[c[0] for c in cas[3:]])
for s in (-1,1):                        # the two inlet branches up to the plenum wall
    yy=np.linspace(yi,8.2*I,14)[:,None]; zc,a,b=inl(yy); ph=np.linspace(0,2*PI,40,endpoint=False)[None]; w=np.clip((yy-10.8*I)/(yi-10.8*I),0,1)**2; P=np.stack(np.broadcast_arrays(X+a*np.cos(ph),s*(yy-w*sF*b*np.sin(ph)),zc+b*np.sin(ph)*(1-w*(1-cF))),-1); add('fuel-volute',clip(grid(P,np.stack(np.broadcast_arrays(X+0*ph,s*yy,zc),-1),True),rPl))
def loop(f0,f1_,th,n=20,nose=.55,tail=.35):
    """closed outline of a blade in (station, half thickness): rounded nose and tail"""
    f=np.concatenate([f0+(f1_-f0)*(1-np.cos(np.linspace(0,PI/2,5)))*nose/10,np.linspace(f0+(f1_-f0)*nose/10,f1_-(f1_-f0)*tail/10,n)[1:-1],f1_-(f1_-f0)*tail/10*(1-np.sin(np.linspace(0,PI/2,4)))])
    x=np.clip((f-f0)/(f1_-f0)*10/nose,0,1); y=np.clip((f1_-f)/(f1_-f0)*10/tail,0,1); h=th/2*np.sqrt(np.maximum(1-(1-x)**2,0))*np.sqrt(np.maximum(1-(1-y)**2,0))
    return np.concatenate([f,f[::-1][1:-1]]),np.concatenate([h,-h[::-1][1:-1]])
def outward(P): return grid(P,2*P-P.mean(1,keepdims=True),True)
R_IH=(p.d_shaft/2+.26*I)+.75*I; R_IT=p.d_ind_fuel/2; ZI0=ZF-9.35*I+.3*I; ZI1=ZF-5.55*I-.3*I; T_IND=200*DEG
ind_th=lambda z:T_IND*(z-ZI0)/(ZI1-ZI0)
def inducer():
    o=[lathe([(R_IH,ZI1+.37*I),(R_IH,ZI0-.1*I),(R_IH-.12*I,ZI0-.25*I),(R_IH-.4*I,ZI0-.3*I),(R_IH-.42*I,ZI0-.75*I)][::-1],(X,0,0),(0,0,1),60)]
    ax_=lambda V:np.stack([0*V[:,0]+X,0*V[:,1],V[:,2]+.3*I],-1); V,N,T=o[0]; o[0]=o[0] if ((V-ax_(V))*N).sum()>0 else (V,-N,T[:,::-1])
    v=np.linspace(0,1,5)[:,None]
    for k in range(3):
        f,h=loop(0,1,.24*I,30); r=R_IH-.05*I+(R_IT-.01*I-R_IH+.05*I)*v; z=ZI0+(ZI1-ZI0)*f; f_=f+.06*v**2*(1-f)           # leading edge swept back a little toward the tip
        o.append(outward(pol(r,T_IND*f_+k*2*PI/3+PI/3,ZI0+(ZI1-ZI0)*f_+h*(1.15-.35*v),X)))
        ft=f+.06*(1-f); tip=pol(R_IT-.01*I,(T_IND*ft+k*2*PI/3+PI/3)[None],(ZI0+(ZI1-ZI0)*ft)[None]+h*.8*np.array([[1],[0]]),X); V,N,T=grid(tip); N=unit((V-A(X,0,0))*A(1,1,0)); c=np.cross(V[T[:,1]]-V[T[:,0]],V[T[:,2]]-V[T[:,0]]); b=(c*N[T[:,0]]).sum(1)<0; T=np.where(b[:,None],T[:,::-1],T); o.append((V,N,T))
    return o
add('fuel-inducer',*inducer())
# impeller, eye down; z_local = ZF - z
R2=p.d_imp_fuel/2-1; RH0=p.d_shaft/2+.26*I; REY=7.3*I; WI=1.6*I; HI=5.5*I; TV=105*DEG; RV0=RH0+.3*I
HB,SB=[np.array(q) for q in f1.imp_curves(R2,RH0,REY,WI,HI,25)]
hub_z=lambda r:np.interp(r,HB[:,0],HB[:,1]); shr_z=lambda r:np.where(r<REY,HI-.1*I,np.interp(r,SB[:,0],SB[:,1]))
vth=lambda r:TV*(np.maximum(r-RV0,0)/(R2-RV0))**.85
def impeller():
    o=[lathe([(r,-z) for r,z in HB],(X,0,ZF),(0,0,1),96),lathe([(r,-z) for r,z in SB[::-1]],(X,0,ZF),(0,0,1),24)]
    o[0]=lathe([(r,-z) for r,z in HB[::-1]],(X,0,ZF),(0,0,1),84); o[1]=lathe([(r,-z) for r,z in SB],(X,0,ZF),(0,0,1),84)
    t=.3*I; L=lathe([(REY+t,-HI),(REY+t*.5,-HI-t*.45),(REY,-HI)],(X,0,ZF),(0,0,1),60); o.append(L if L[1][:,2].sum()<0 else (L[0],-L[1],L[2][:,::-1]))
    v=np.r_[np.linspace(0,1,5),1][:,None]; shut=np.r_[np.ones(5),0][:,None]      # last row closes the edge at the eye
    for k in range(12):
        sp=k%2; r0=R2*.68 if sp else HB[1,0]; f,h=loop(r0,R2-.5,.26*I if sp else .3*I,16,.35,.2); a=np.minimum(hub_z(f)-.3,shr_z(f)); b=shr_z(f)
        zl=a+(b-a)*v; h2=h*np.where(f<REY,np.sqrt(np.clip(1-np.clip((zl-(HI-.35*I))/(.25*I),0,1)**2,0.02,1)),1)*shut; o.append(outward(pol(f[None],vth(f)[None]+k*PI/6+h2/f,ZF-zl,X)))
    return o
add('fuel-impeller',*impeller())
# volute: two scrolls and outlets (No. 1 drawn right through, No. 2 as far as the drop can see)
AM=2.45*I; R0=p.d_imp_fuel/2+.6*I; OFF=p.off_fuel; RD=p.r_fuel_duct; TH1=186*DEG
def scr(th): f=np.clip(1-th/TH1,0,1); a=AM*np.sqrt(.06+.94*f); return a,R0+a*.8+(OFF-R0-AM*.8)*f
def in_scroll(q):
    """distance outside the nearer scroll (negative inside)"""
    r=np.hypot(q[:,0]-X,q[:,1]); t=np.arctan2(q[:,1],q[:,0]-X); d=99.*np.ones(len(q))
    for sh in (0,PI):
        u=np.mod(t-sh+.02,2*PI)-.02; a,rc=scr(u); d=np.where(u<=TH1,np.minimum(d,np.hypot(r-rc,q[:,2]-ZF)-a),d)
        c,s=math.cos(-sh),math.sin(-sh); x=(q[:,0]-X)*c-q[:,1]*s; y=(q[:,0]-X)*s+q[:,1]*c; e=np.hypot(x-OFF,q[:,2]-ZF)-(AM+(RD-AM)*np.clip(-y/p.y_outlet,0,1)); d=np.where((y<=0)&(x>0),np.minimum(d,e),d)
    return d
slot=lambda q:np.where(np.hypot(q[:,0]-X,q[:,1])<R0+1.6*I,np.abs(q[:,2]-ZF)-.87*I,9.)
for s in (0,1):
    th=np.linspace(TH1,0,48)[:,None]; ph=np.linspace(0,2*PI,36,endpoint=False)[None]; a,rc=scr(th); P=pol(rc+a*np.cos(ph),th+PI*s,ZF+a*np.sin(ph),X); add('fuel-volute',clip(grid(P,pol(rc,th+PI*s,ZF,X),True),slot))
    yy=np.linspace(0,p.y_outlet if s==0 else p.y_outlet*.98,14); C=np.stack([np.full(14,OFF),-yy,np.zeros(14)],-1)*A(1-2*s,1-2*s,1)+A(X,0,ZF); rr=AM+(RD-AM)*yy/p.y_outlet
    add('fuel-volute',clip(sweep(C,rr,36),lambda q:np.where(np.abs(q[:,2]-ZF)<.87*I,np.hypot(q[:,0]-X,q[:,1])-R0-.9*I,9.)))
for s in (1,-1):
    M=lathe([(x,ZF+s*.87*I) for x in (R2-.02*I,R0+1.0*I,R0+2.2*I)],(X,0,0),(0,0,1),110); M=M if (M[1][:,2]*-s).sum()>0 else (M[0],-M[1],M[2][:,::-1]); add('fuel-volute',clip(M,in_scroll))
for s in (1,-1): add('fuel-volute',toward(lathe([(R2-.02*I,ZF+s*WI/2*.98),(R2-.02*I,ZF+s*.90*I)],(X,0,0),(0,0,1),120),lambda V:(V-A(X,0,0))*A(2,2,1)+A(X,0,0)))      # rims of the wheel
# =============================================================== 2. duct, valve, manifold
Cd=along(f1._fuel_pts(p,-1),5.6*I,32); Lc=np.linalg.norm(np.diff(Cd,axis=0),axis=1).sum(); q,r=joint(Cd,RD,[3.0,Lc-3.0]); add('fuel-duct-1',sweep(q,r,40))
YV=p.y_valve-2.2*I; VO=(0,0,ZF); VA=(0,-1,0)         # valve bodies: distance along -y
RB=3.0*I; RCH=4.0*I; ys=34.6*I
bore=lathe(fine([(RCH*.96,YV+3.6*I),(RCH,YV+3.3*I),(RCH,ys+.9*I),(RCH-.15*I,ys+.45*I),(RCH-.5*I,ys+.12*I),(RB+.22*I,ys),(RB,ys-.25*I),(RB,31.05*I),(RB*.97,30.2*I),(2.57*I,27.6*I+0),(2.55*I,24.6*I)],1.0*I),VO,VA,56)
back=lathe([(1.38*I,YV+3.6*I),(RCH*.96,YV+3.6*I)],VO,VA,60)
leg=dens([(0,-YV,ZF-6.45*I),(0,-YV,ZF-6.0*I),(0,-YV,ZF)],8); rl=np.interp(leg[:,2],[ZF-6.45*I,ZF-5.6*I,ZF],[RD,RB,RB]); up_=cyl((0,-YV,0),(0,0,1)); ch=cyl((0,0,ZF),(0,1,0))
RT,AT=p.r_fman,p.a_fman-.38*I; tor=lambda q:np.hypot(np.hypot(q[:,0],q[:,1])-RT,q[:,2]-ZF)-AT
axV=lambda V:np.stack([0*V[:,0],V[:,1],0*V[:,0]+ZF],-1)
bore=toward(bore,axV); add('fuel-valve-1',clip(clip(bore,lambda q:np.where(q[:,2]<ZF,up_(q)-RB,99.)),tor),toward(back,lambda V:V+A(0,20,0)),clip(sweep(leg[::2],rl[::2],40),lambda q:np.where(q[:,2]>ZF-4.6*I,ch(q)-RCH,9.)))
PH=3.15*I; pop=[(1.4*I,YV+3.6*I),(1.4*I,YV-.6*I),(1.55*I,YV-1.2*I),(2.1*I,YV-1.7*I),(3.0*I,YV-1.95*I),(PH,YV-2.05*I),(PH,YV-2.3*I)]+[(PH*math.cos(a)*(1-.0*a),YV-2.3*I-1.0*I*math.sin(a)) for a in np.linspace(.15,PI/2-.001,9)]
POP=lathe(pop,VO,VA,48); POP=POP if ((POP[0]-axV(POP[0]))*POP[1]).sum()>0 else flipn(POP); add('fuel-valve-1',POP)
# manifold torus over the half on the drop's side, its slot, and the outside of the tubes seen through it
th=np.linspace(-90-50,-90+90,72)[:,None]*DEG; ph=np.linspace(0,2*PI,32,endpoint=False)[None]
SH=.6*I; M=grid(pol(RT+AT*np.cos(ph),th,ZF+AT*np.sin(ph)),pol(RT,th,ZF),True)
M=clip(M,lambda q:np.where(np.hypot(q[:,0],q[:,1])<RT,np.abs(q[:,2]-ZF)-SH,99.)); M=clip(M,lambda q:np.where(q[:,1]<-RT,ch(q)-2.56*I,99.)); add('fuel-manifold',M)
M=grid(pol(RT+AT*np.cos(ph[:,::2]),np.linspace(0,220,50)[:,None]*DEG,ZF+AT*np.sin(ph[:,::2])),pol(RT,np.linspace(0,220,50)[:,None]*DEG,ZF),True); add('fuel-manifold',clip(M,lambda q:np.where(np.hypot(q[:,0],q[:,1])<RT,np.abs(q[:,2]-ZF)-SH,99.)))
RO=p.r_out(ZF); aS=A(-90-50,-90+90)*DEG
for s in (1,-1):
    M=lathe([(RO-.35*I,ZF+s*SH),(RT-AT+.5*I,ZF+s*SH)],(0,0,0),(0,0,1),120,xd=(1,0,0)); add('fuel-manifold',clip(toward(M,lambda V:V*A(1,1,0)+A(0,0,ZF)),tor))
# =============================================================== 3. tubes
def sec(z,j,n,shrink,m=20):
    """closed section of tube j of n: (m,3) points and its centre"""
    pl,b,h=f1._tube_secs(p,[z],n,j*PIT,shrink)[0]; e=2/2.6 if h>b*1.06 else 1.; a=2*PI*np.arange(m)/m; F=lambda u:np.sign(u)*np.abs(u)**e; o=A(*tuple(pl.origin));x=A(*tuple(pl.x_dir));y=A(*tuple(pl.y_dir))
    return o+(b/2*F(np.cos(a)))[:,None]*x+(h/2*F(np.sin(a)))[:,None]*y,o,x,y,b,h
def tube(zs,j,n,sh=p.t_tube,m=20,flip=False):
    S=[sec(z,j,n,sh,m) for z in zs]; P=np.array([s[0] for s in S]); C=np.array([s[1] for s in S])[:,None]; return grid(P,2*P-C if flip else C,True)
Zp=np.unique(np.r_[np.linspace(p.z_flange-.9*I,30*I,12),np.linspace(30*I,16*I,10),np.linspace(16*I,-8*I,26),np.linspace(-8*I,p.z_bif+.01,12)])[::-1]
ZT=.9*I                                  # length over which the round end parts into two
Zs=np.unique(np.r_[np.linspace(p.z_bif-ZT,-60*I,16),np.linspace(-60*I,p.z_tubes_end,10)])[::-1]
def fork(j,m=20):
    """the round tube parts into two: D-shaped halves that turn into the oval secondaries"""
    o=[]
    for s in (-1,1):
        P=[];C=[]
        for z in np.linspace(p.z_bif,p.z_bif-ZT,9):
            u=(p.z_bif-z)/ZT; w=u*u*(3-2*u); S1=sec(z,j,p.n_tubes,p.t_tube,m); S2=sec(z,j+s*.25,2*p.n_tubes,p.t_tube,m); _,c,x,y,b,h=S1; a=2*PI*np.arange(m)/m
            R=b/2; g=p.t_tube*.9; F=lambda q,e:np.sign(q)*np.abs(q)**e; v=h/2*F(np.sin(a),.8)*.985; half=np.sqrt(np.maximum(1-(v/(h/2))**2,0))*R; uu=np.where(np.cos(a)*s>0,s*half,s*np.minimum(g,half)); D=c+uu[:,None]*x+v[:,None]*y
            P.append(D*(1-w)+S2[0]*w); C.append((c+s*R*.45*x)*(1-w)+S2[1]*w)
        o.append(grid(np.array(P),np.array(C)[:,None],True))
    return o
r_ax=lambda q,j:np.arctan2(q[:,1],q[:,0])/PIT-j
Z_PLUG=ZF+1.15*I; SW=.30              # orificed plug above the slot; slot half width in tube pitches
def slotf(j,hh=SH*.95):                # rounded window on the outboard side
    return lambda q:np.where(np.hypot(q[:,0],q[:,1])>p.r_out(ZF)-.62*(p.r_out(ZF)-float(p.wall()(ZF))),(np.abs(r_ax(q,j)/SW)**6+np.abs((q[:,2]-ZF)/hh)**6)**(1/6)-1,9.)
Zd=np.unique(np.r_[Zp,np.linspace(ZF-1.2*I,ZF+1.2*I,14)])[::-1]
down=clip(tube(Zd,K_DOWN,p.n_tubes,m=28),slotf(K_DOWN))
Z_FD=p.z_inj+f1.Z_FEED; Z_IN=Z_FD-.34*I; HW=.40*I       # window of the up tubes into the injector rim (assumed)
winf=lambda j:(lambda q:np.where(np.hypot(q[:,0],q[:,1])<float(p.wall()(ZF))+.45*(p.r_out(ZF)-float(p.wall()(ZF))),(np.abs(r_ax(q,j)/.36)**6+np.abs((q[:,2]-Z_IN)/HW)**6)**(1/6)-1,9.))
Zu=np.unique(np.r_[Zp,np.linspace(Z_IN-.6*I,p.z_flange-.9*I,10)])[::-1]
upt=clip(tube(Zu,K_UP,p.n_tubes,m=28),winf(K_UP))
def cap(z,j,hole=0):                  # plug or end cap across a tube
    P,c,x,y,b,h=sec(z,j,p.n_tubes,p.t_tube,28); Q=np.stack([c+(P-c)*k for k in np.linspace(1,max(hole/(b/2),.001),4)]); 
    if hole: a=2*PI*np.arange(28)/28; Q[-1]=c+hole*(np.cos(a)[:,None]*x+np.sin(a)[:,None]*y)
    return grid(Q,c+A(0,0,-30),True)
add('primary-tubes',down,upt,cap(Z_PLUG,K_DOWN,.19*I),cap(Zu[0]-.1,K_UP))
for j in (K_DOWN,K_UP): add('secondary-tubes',*fork(j))
for j in (K_DOWN-.25,K_DOWN+.25,K_UP-.25,K_UP+.25): add('secondary-tubes',tube(Zs,j,2*p.n_tubes))
INST=[K_UP-1,K_UP-2,K_DOWN+1,K_DOWN+2] # neighbours, drawn as copies
NB_P=tube(Zp[::1],0,p.n_tubes,m=12); NB_S=join(fork(0,12)+[tube(Zs[::2] if len(Zs)%2 else np.r_[Zs[::2],Zs[-1]],s*.25,2*p.n_tubes,m=12) for s in (-1,1)])
for j in range(K_UP-9,K_DOWN+13):     # outsides of the tubes behind the manifold slot; the down tubes are slotted
    M=tube(np.linspace(ZF+.75*I,ZF-.75*I,6),j,p.n_tubes,0,18,True); M=clip(M,lambda q:np.hypot(q[:,0],q[:,1])-(RO-.36*I)); add('fuel-manifold',clip(M,slotf(j)) if j%2==0 else M)
LO,HI=(K_UP-9.5)*PIT,(K_DOWN+12.5)*PIT; add('fuel-manifold',toward(lathe([(RO-.05*I,ZF-SH),(RO-.05*I,ZF+SH)],(0,0,0),(0,0,1),120,HI,LO+2*PI,xd=(1,0,0)),lambda V:V*A(2,2,1)))      # rest of the tube bank as a plain wall
for j in range(K_UP-9,K_DOWN+13):      # short bores behind the slots of the other down tubes
    if j%2==0 and j!=K_DOWN: add('fuel-manifold',clip(tube(np.linspace(Z_PLUG,ZF-2.2*I,6),j,p.n_tubes,m=12),slotf(j)),cap(Z_PLUG,j,.19*I))
def lip(j,hh=SH*.95):                   # the cut edge of the tube wall round a slot
    a=np.linspace(0,2*PI,33); F=lambda c:np.sign(c)*np.abs(c)**(1/3); u=SW*PIT*F(np.cos(a)); z=ZF+hh*F(np.sin(a)); _,c,_,_,b,h=sec(ZF,j,p.n_tubes,0); rc=math.hypot(c[0],c[1]); P=[]
    for q in (0,p.t_tube): y=rc*u; P.append(pol(rc+np.sqrt((b/2-q)**2-y*y),j*PIT+u,z))
    P=np.array(P); add('fuel-manifold',grid(P,P.mean((0,1))))
for j in range(K_UP-9,K_DOWN+13):
    if j%2==0: lip(j)
# =============================================================== 4. return manifold
zE=p.z_tubes_end; zj=p.z_joint+.03*I; ri=float(p.wall()(zE)); ro=p.r_out(zE)+.5*I; t=.28*I; Ra,Rb=ri+t,ro-.6*I; zf=zj+t; aR=A(K_UP-9,K_DOWN+9)*PIT; ff=.35*I
prof=[(Ra,zE)]+[(Ra+ff*(1-math.cos(a)),zf+ff*(1-math.sin(a))) for a in np.linspace(0,PI/2,6)]+[(Rb-ff*(1-math.sin(a)),zf+ff*(1-math.cos(a))) for a in np.linspace(0,PI/2,6)]+[(Rb,zE)]
rm=(Ra+Rb)/2; ringc=lambda V:pol(rm,np.arctan2(V[:,1],V[:,0]),(zE+zf)/2); add('return-manifold',toward(lathe(prof,(0,0,0),(0,0,1),60,aR[0],aR[1],(1,0,0)),ringc))
_,c0,x0,y0,bE,hE=sec(zE,0,2*p.n_tubes,p.t_tube); rc_=math.hypot(c0[0],c0[1])
def open_(q):
    r=np.hypot(q[:,0],q[:,1]); u=np.arctan2(q[:,1],q[:,0])/PIT; u=(u-.25)/.5; u=(u-np.round(u))*.5*PIT*r; e=2.6 if hE>bE*1.06 else 2.; return (np.abs(u/(bE/2))**e+np.abs((r-rc_)/(hE/2))**e)**(1/e)-1
top=grid(pol(np.linspace(Ra,Rb,9)[:,None],np.linspace(aR[0],aR[1],18*8+1)[None],zE),A(0,0,0)+pol(rm,sum(aR)/2,zE-20)); add('return-manifold',clip(top,open_))
# =============================================================== 5. injector: rim groove, feed passage, ring grooves, doublets
Ri=p.r_inj-1; zi_=p.z_inj; ZC=zi_+f1.T_RING; ZG=zi_+f1.Z_GRV; aI=A(A_FEED/DEG-14,A_FEED/DEG+16)*DEG; Rg=Ri-.42*I; hg=.76*I; RF=.73*I
ca,sa=math.cos(A_FEED),math.sin(A_FEED); FO=A(0,0,Z_FD); FD=A(ca,sa,0); fcyl=cyl(FO,FD); rW=float(p.wall()(Z_IN))+.02*I
g=toward(lathe([(rW,Z_FD-hg),(Rg,Z_FD-hg),(Rg,Z_FD+hg),(rW,Z_FD+hg)],(0,0,0),(0,0,1),40,*aI,xd=(1,0,0)),lambda V:pol(Ri+9,np.arctan2(V[:,1],V[:,0]),Z_FD))
for k in (-1,0,1):
    e=A(math.cos(A_FEED+k*PI/16),math.sin(A_FEED+k*PI/16),0); g=clip(g,lambda q,e=e:np.where(q@e>0,cyl(FO,e)(q)-RF,9.))
    if k: add('injector',clip(toward(lathe([(RF,x*I) for x in np.linspace(14.4,19.0,8)],FO,e,28),lambda V,e=e:FO+np.outer(V@e,e)),lambda q:Rg-np.hypot(q[:,0],q[:,1])))
add('injector',g)
fuel=[r for r,k,_,_ in f1.RINGS if k=='f']; cf=.22*f1.RD; SL=.62*I; SWD=.12*I      # slots that join passage and groove: width from the drawing, length assumed from the flow area
tang=A(-sa,ca,0); inside_feed=lambda q:fcyl(q)-np.array([f1.feed_r(x) for x in q@FD])
def ingroove(q):
    x=q@FD; y=q@tang; L=np.where(x>14.3*I,SL,np.where(x>7.5*I,.42*I,.3*I)); d=np.min([np.abs(np.hypot(x,y)-r*I) for r in fuel],0)
    return np.where(q[:,2]<Z_FD,np.maximum(d-SWD,np.abs(y)-L),9.)
FP=join([lathe([(b*I,x*I) for x in xs],FO,FD,36) for b,xs in ((.73,np.r_[np.linspace(Rg/I+.03,14.3,26)]),(.50,np.linspace(14.3,7.5,26)),(.37,np.linspace(7.5,.9,14)))]+[lathe([(a*I,x*I),(b*I,x*I)],FO,FD,36) for a,b,x in ((.73,.50,14.3),(.50,.37,7.5),(.37,.01,.9))])
c_=FO+np.outer(FP[0]@FD,FD); w_=np.abs(FP[1]@FD)<.5; sg=np.where(w_,np.sign(((c_-FP[0])*FP[1]).sum(1)),np.sign(FP[1]@FD)); sg[sg==0]=1; FP=(FP[0],FP[1]*sg[:,None],FP[2]); add('injector',clip(clip(FP,ingroove),lambda q:Rg-np.hypot(q[:,0],q[:,1])))
for r in fuel:                         # walls of those slots
    q=r*I; L=SL if r>14.3 else .42*I if r>7.5 else .3*I; b=f1.feed_r(q); u=np.r_[np.linspace(-1,1,10),np.linspace(1,-1,10)]; w=np.r_[np.full(10,1.),np.full(10,-1.)]; P=[]
    for f in (0,1): y=u*L; z=(ZG-.05)*(1-f)+(Z_FD-np.sqrt(np.maximum(b*b-y*y,0))+.06)*f; P.append(FD*np.sqrt(np.maximum((q+w*SWD)**2-y*y,0))[:,None]+np.outer(y,tang)+np.outer(z,A(0,0,1)))
    P=np.array(P); add('injector',grid(P,P.mean(1,keepdims=True),True))
def pairs(r,n,near=None):
    """angles of the pair centres: published counts share out evenly over the 8 outer and 4 inner compartments"""
    N=n//2
    if r<3.24: return 2*PI*(np.arange(N)+.5)/N
    k,off,bw=(8,22.5,.6) if r>10.6 else (4,45.,.6); m=N//k; mar=(bw/2+.12)/r; w=2*PI/k-2*mar; return np.concatenate([off*DEG+2*PI*i/k+mar+w*(np.arange(m)+.5)/m for i in range(k)])
def spac(d,r,n): return min(1.0*d*1.0+.02,.42*2*PI*r/(n/2))        # half distance between the two holes of a pair, in
PA=np.mod(pairs(Q_RING,144)+PI,2*PI)-PI; PA=np.sort(PA); D_O=.281; HS=spac(D_O,Q_RING,144)*I
cand=PA[(PA<A_FEED-2.6*DEG)]; A_PAIR=cand[-1]; A_H=A_PAIR+HS/(Q_RING*I)            # the drop takes the near hole of the next pair
def hole(a,sg,q=Q_RING):          # axis of one hole: point on the face, direction of flow
    c=pol(q*I,a+sg*HS/(q*I),zi_); tg=A(-math.sin(a),math.cos(a),0); return c,unit(A(0,0,-1)*math.cos(CANT)-sg*tg*math.sin(CANT))
near=[a for a in PA if abs(a-A_FEED)<13*DEG]
H=[hole(a,s) for a in near for s in (1,-1)]
allh=lambda q:np.min([cyl(*h)(q) for h in H],0)-D_O/2*I
for r in fuel:
    main=r==Q_RING; w=20*DEG if main else min(5*DEG*14/r,24*DEG); q=r*I; n=80 if main else 8
    G=[lathe(P,(0,0,0),(0,0,1),(150 if i==3 else 44) if main else n,A_FEED-w,A_FEED+w,xd=(1,0,0)) for i,P in enumerate(([(q-cf,z) for z in (ZC,ZG)],[(q+cf,z) for z in (ZC,ZG)],[(x,ZG) for x in np.linspace(q-cf,q+cf,3)],[(x,ZC) for x in np.linspace(q-cf,q+cf,7 if main else 2)]))]; G=[toward(g,lambda V:pol(q,np.arctan2(V[:,1],V[:,0]),(ZC+ZG)/2)) for g in G]
    L=SL if r>14.3 else .42*I if r>7.5 else .3*I; G[2]=clip(G[2],lambda V:np.maximum(np.abs(np.hypot(V[:,0],V[:,1])-q)-SWD,np.abs(V@tang)-L))
    if main: G[3]=clip(G[3],allh)
    add('injector',*G)
    for e in (-1,1): c=pol(q,A_FEED+e*w*.97,(ZC+ZG)/2); add('injector',grid(np.array([[pol(x,A_FEED+e*w,z) for x in (q-cf,q+cf)] for z in (ZC,ZG)]),c))
holes=[]
for c,d in H:
    C=np.stack([c-d*s for s in np.linspace(-.14*I,.52*I,10)]); M=sweep(C,D_O/2*I,28); holes.append(clip(clip(M,lambda q:q[:,2]-zi_),lambda q:ZC-q[:,2]))
add('injector-rings-fuel',*holes)
# the rim seen from inside: chamber faces of the tubes, the windows of the up tubes, a wall above the tube ends (all assumed)
ztop=p.z_flange-.9*I; zlo=Z_FD-hg-.05*I; rcU=math.hypot(*sec(Z_IN,K_UP,p.n_tubes,0)[1][:2])
for j in range(K_UP-7,K_DOWN+8):
    M=clip(tube(np.linspace(ztop,zlo,7),j,p.n_tubes,0,20,True),lambda q:rcU-np.hypot(q[:,0],q[:,1]))
    if j%2:
        M=clip(M,winf(j)); a=np.linspace(0,2*PI,33); F=lambda c:np.sign(c)*np.abs(c)**(1/3); u=.36*PIT*F(np.cos(a)); z=Z_IN+HW*F(np.sin(a)); b=sec(Z_IN,j,p.n_tubes,0)[4]
        P=np.array([pol(rcU-np.sqrt(np.maximum((b/2-q)**2-(rcU*u)**2,0)),j*PIT+u,z) for q in (0,p.t_tube)]); add('injector',grid(P,P.mean((0,1))))
        if j!=K_UP: add('injector',clip(tube(np.linspace(ztop,zlo-1.2*I,6),j,p.n_tubes,m=12),winf(j)),cap(ztop-.1,j))
    add('injector',M)
add('injector',toward(lathe([(rcU,ztop-.02*I),(rcU,Z_FD+hg)],(0,0,0),(0,0,1),40,*aI,xd=(1,0,0)),lambda V:V*A(.9,.9,1)),toward(lathe([(rcU,Z_FD+hg),(rW,Z_FD+hg)],(0,0,0),(0,0,1),40,*aI,xd=(1,0,0)),lambda V:V-A(0,0,20)))
# =============================================================== 6. injector face from the chamber
B1,B2=f1.BAF; cr={'f':[],'o':[]}; pits=[]; LAND=.455*f1.RD
for r,k,n,d in f1.RINGS:
    q=r*I; m=90 if r>10 else 60 if r>5 else 40; main=r==Q_RING
    M=grid(pol(np.linspace(q-LAND,q+LAND,2)[:,None],np.linspace(0,2*PI,m+1)[None],zi_),A(0,0,-900.))
    if main:
        lo,hi=A_FEED-13.5*DEG,A_FEED+13.5*DEG; M=grid(pol(np.linspace(q-LAND,q+LAND,2)[:,None],np.linspace(hi,lo+2*PI,m)[None],zi_),A(0,0,-900.)); cr['f'].append(clip(grid(pol(np.linspace(q-LAND,q+LAND,10)[:,None],np.linspace(lo,hi,140)[None],zi_),A(0,0,-900.)),allh))
    cr[k].append(M)
    hs=spac(d,r,n)*I
    for a in pairs(r,n):
        a=(a+PI)%(2*PI)-PI
        for s in (1,-1):
            if main and abs(a-A_FEED)<13*DEG: continue
            b=a+s*hs/q; u=2*PI*np.arange(5)/5+.3; e1=A(math.cos(b),math.sin(b),0); e2=A(-e1[1],e1[0],0); g=np.cos(u)[:,None]*e1+np.sin(u)[:,None]*e2; V=pol(q,b,zi_-.15)+d/2*I*g; pits.append((V,unit(-g*.8+A(0,0,-.5)),np.array([(0,i+1,i) for i in range(1,4)])))
add('injector-rings-fuel',*cr['f']); add('injector-rings-lox',*cr['o']); add('injector-holes',*pits)
for u,w in ((.3*I,Q_RING*I-LAND),(Q_RING*I+LAND,p.r_inj)): add('injector',grid(pol(A(u,w)[:,None],np.linspace(0,2*PI,97)[None],zi_+.10*I),A(0,0,-900.)))
def blade(a,ra,rb,w=.6*I,h=3.7*I):
    e=A(math.cos(a),math.sin(a),0); n=A(-e[1],e[0],0); u=np.linspace(0,PI,9); pr=[(w/2,.05*I)]+[(w/2*math.cos(x),-h+w/2-w/2*math.sin(x)) for x in u]+[(-w/2,.05*I)]; P=np.array([[e*r+n*x+A(0,0,zi_+z) for x,z in pr] for r in np.linspace(ra,rb,2)]); C=np.array([[e*r+A(0,0,zi_-1.5*I)] for r in (ra,rb)]); return grid(P,2*P-C)
def bring(r,w,h=3.7*I):
    pr=[(r+w/2,.05*I)]+[(r+w/2*math.cos(x),-h+w/2-w/2*math.sin(x)) for x in np.linspace(0,PI,9)]+[(r-w/2,.05*I)]; M=lathe(pr,(0,0,zi_),(0,0,1),68); V=M[0]; c=pol(r,np.arctan2(V[:,1],V[:,0]),zi_-1.5*I); return M if ((V-c)*M[1]).sum()>0 else flipn(M)
add('baffles',bring(B1,.64*I),bring(B2,1.1*I),*[blade((45+90*k)*DEG,B1,B2) for k in range(4)],*[blade((22.5+45*k)*DEG,B2,p.r_inj-.3*I) for k in range(8)])
# =============================================================== the drop
def drop():
    """centre line in flow order: position, stage, open radius and area, computed full-power speed"""
    st=json.load(open(HERE+'/../analysis/balance/start.json')); C={k:i for i,k in enumerate(st['cols'])}; row=min(st['rows'],key=lambda r:abs(r[C['t']]-8.8)) if 't' in C else st['rows'][-1]
    mt=row[C['fuel_kg_s']]+row[C['gg_fuel']]; om=row[C['rpm']]*PI/30; Qv=mt/808.; Qe=row[C['fuel_kg_s']]/808.; S=[]
    def put(P,r,a,v,s):
        P=np.asarray(P,float); n=len(P); S.append((P,np.broadcast_to(r,n).astype(float),np.broadcast_to(a,n).astype(float),np.broadcast_to(v,n).astype(float),[s]*n))
    m2=1e-6; ci=lambda r:PI*r*r
    a=ci(rI)*m2; put(Ce,rI,a,Qv/2/a,'inlet')
    # pump: rotating frame first. stream line halfway between hub and tip, halfway between two blades
    z=np.linspace(ZI0-.3*I,ZI1+.1*I,46); rh,rt=R_IH,R_IT; rmn=np.full(len(z),math.sqrt((rh*rh+rt*rt)/2)); Am=PI*(rt*rt-rh*rh)*.9*m2*np.ones(len(z)); trel=np.where(z<ZI0,0,ind_th(np.minimum(z,ZI1)))+PI/3+PI/3
    x=np.linspace(0,1,70); q=PI/2*x; hb=np.stack([np.interp(x,np.linspace(0,1,25),HB[:,i]) for i in (0,1)],-1); sb=np.stack([np.interp(x,np.linspace(0,1,25),SB[:,i]) for i in (0,1)],-1); mid=.5*(hb+sb); rm_=mid[:,0]; zm_=ZF-mid[:,1]; w=np.linalg.norm(sb-hb,axis=1); Am2=2*PI*rm_*w*.88*m2; k0=trel[-1]
    tr2=vth(rm_)-vth(rm_[0]); 
    # line up with the impeller's own passage: vanes at k*60 deg, splitters between; run in the quarter-pitch channel
    want=vth(rm_[0])+PI/12; n_=np.round((k0-want)/(PI/3)); tw=want+n_*PI/3; blend=np.clip(x/.25,0,1); tr2=k0+(tw-k0)*blend**2*(3-2*blend)+tr2 if False else tw+tr2
    trel=trel+(tw-k0)*0; r_=np.r_[rmn,rm_]; z_=np.r_[z,zm_]; T_=np.r_[trel,tr2]; Am_=np.r_[Am,Am2]; stg=['inducer']*len(z)+['impeller']*len(x); half=np.r_[np.full(len(z),min((rt-rh)/2,(ZI1-ZI0)*2*PI/3/T_IND/2-.12*I)),np.minimum(w/2,2*PI*rm_/6*np.where(rm_>R2*.68,.5,1)/2*.42)]
    # smooth the join between the two wheels (gap of 0.2 in)
    sm=lambda y,n:np.convolve(np.pad(y,n,'edge'),np.ones(2*n+1)/(2*n+1),'valid'); r_=sm(r_,2); z_=sm(z_,2); T0=T_.copy(); i0=len(z); g=np.arange(len(T_)); band=(g>i0-9)&(g<i0+10); T_[band]=np.interp(g[band],[i0-9,i0+10],[T0[i0-9],T0[i0+10]]); T_=sm(T_,3)
    Cm=Qv/Am_; dm=np.hypot(np.gradient(r_),np.gradient(z_))/1000; dt=dm/Cm; t=np.r_[0,np.cumsum((dt[1:]+dt[:-1])/2)]; Wu=r_/1000*np.gradient(T_)/dt; Wrel=np.hypot(Cm,Wu); Cu=r_/1000*om-Wu; lab=T_-om*t; beta=np.degrees(np.arctan2(Cm,np.abs(Wu)))
    TH_E=128*DEG; lab0=lab-lab[-1]+TH_E; rot0=T_[-1]-0; shift=lab0[0]      # shaft angle is free: chosen so the drop leaves the wheel where the scroll is already open
    want0=-90*DEG; k=round((want0-lab0[0])/(2*PI)); lab0=lab0+2*PI*k; inn=pol(r_,lab0,z_,X)
    d0=lab0[0]-want0
    # plenum: from the inlet mouth, round the hub in the direction of the wheel, up into the inducer
    P0=Ce[-1]; zin=z_[0]; f=np.linspace(0,1,40)[1:-1]; b=f*f*(3-2*f); rP=yi*(1-f)+r_[0]*f; rP=np.where(f<.35,yi+(8.6*I-yi)*np.sin(f/.35*PI/2),8.6*I+(r_[0]-8.6*I)*(np.maximum(f-.35,0)/.65)**1.6); zl=zi-3.6*I*np.sin(np.minimum(f/.45,1)*PI/2); zP=np.where(f<.45,zl,zi-3.6*I+(zin-zi+3.6*I)*((f-.45)/.55)**2)
    aP=want0+d0*np.clip((f-.12)/.88,0,1)**1.5; apl=2*PI*8*I*4*I*m2; put(pol(rP,aP,zP,X),np.linspace(rI,2.0*I,len(f)),apl,Qv/apl,'inlet')
    C_=np.hypot(Cu,Cm)
    for s in ('inducer','impeller'):
        i=[j for j,q in enumerate(stg) if q==s]; put(inn[i],half[i],Am_[i],C_[i],s)
    rot=dict(axis_xy=[X/1000,0],sense='clockwise seen from +z (angle falls with time)',rpm=round(row[C['rpm']],1),stage=stg,r=(r_/1000).round(5).tolist(),z=(z_/1000).round(5).tolist(),theta_rel=T_.round(4).tolist(),beta_deg=beta.round(2).tolist(),w_rel_m_s=Wrel.round(2).tolist(),u_wheel_m_s=(r_/1000*om).round(2).tolist(),t_s=t.round(6).tolist(),shaft_angle_at_t0=round(float(lab0[0]-T_[0]),5),
      note='rotating frame: lab angle = theta_rel + shaft_angle_at_t0 - omega*t at full speed. Turn the wheel meshes about z through axis_xy by shaft_angle_at_t0 - omega*t to keep the drop between its blades. beta from tangential.')
    U2=R2/1000*om; rot['check']=dict(euler_head_J_kg=round(float(U2*Cu[-1])),cu2_m_s=round(float(Cu[-1]),1),u2_m_s=round(float(U2),1),beta2_deg=round(float(beta[-1]),1))
    # scroll
    th=np.linspace(TH_E,0,60)[1:]; a,rc=scr(th); f=np.linspace(0,1,59); f=np.clip(f/.35,0,1); f=f*f*(3-2*f); rs=R2+.3*I+(rc-R2-.3*I)*f; fl=np.clip(1-th/TH1,0.03,1); ar=ci(a)*m2; put(pol(rs,th,ZF,X),np.minimum(a,.87*I+(a-.87*I)*f),ar,Cu[-1]*(1-f)+Qv/2*fl/ar*f,'volute')
    yy=np.linspace(0,p.y_outlet,14)[1:]; rr=AM+(RD-AM)*yy/p.y_outlet; put(np.stack([np.full(13,X+OFF),-yy,np.full(13,ZF)],-1),rr,ci(rr)*m2,Qv/2/(ci(rr)*m2),'volute')
    a=ci(RD)*m2; put(Cd,RD,a,Qe/2/a,'duct')
    # valve: up the leg, round the edge of the poppet on the side away from the leg's centre, through the seat
    ex=2.55*I; V=[(0,-YV,ZF-6.2*I),(0,-YV,ZF-4.6*I),(1.4*I,-YV+.2*I,ZF-3.3*I),(3.0*I,-YV+.9*I,ZF-2.0*I),(3.5*I,-YV+2.1*I,ZF-.75*I),(3.05*I,-YV+3.6*I,ZF-.2*I),(1.8*I,-YV+5.2*I,ZF),(.7*I,-31.5*I,ZF),(.3*I,-28.6*I,ZF)]
    av=PI*(RCH**2-PH**2)*m2; put(spl(V,8),np.r_[1],1,1,'valve'); n=len(S[-1][0]); y=-S[-1][0][:,1]; zz=S[-1][0][:,2]; ed=np.exp(-((y-(YV-2.2*I))/(1.2*I))**2)*(zz>ZF-3.5*I); S[-1]=(S[-1][0],RB+(.42*I-RB)*ed,ci(RB)*m2+(av-ci(RB)*m2)*ed,Qe/2/(ci(RB)*m2+(av-ci(RB)*m2)*ed),['valve']*n)
    # manifold, slot, tube
    aD=K_DOWN*PIT; a=np.linspace(-90*DEG,aD,30); rE=float(sec(ZF,K_DOWN,p.n_tubes,p.t_tube)[1]@A(math.cos(aD),math.sin(aD),0)); cw=ci(AT)*m2
    a_=-90*DEG+(aD+90*DEG)*np.linspace(.06,.90,24); put(pol(RT+0*a_,a_,ZF),AT,cw,Qe/4/cw,'manifold')
    bD=sec(ZF,K_DOWN,p.n_tubes,p.t_tube)[4]; asl=2*SW*PIT*RO*2*SH*.95*m2; q1=.7*Qe/89; tm=[(RT-.6*I,aD-.55*PIT,ZF),(RO+.7*I,aD-.1*PIT,ZF-.02*I),(RO+.1*I,aD,ZF-.1*I),(rE+.06*I,aD,ZF-.75*I)]
    put(spl([pol(*u) for u in tm],5),np.r_[.3*I],asl,q1/asl,'slot')
    def run(zs,j,n,q,s):
        for z in zs: 
            P,c,x_,y_,b,h=sec(z,j,n,p.t_tube,48); dA=.5*np.linalg.norm(np.cross(P-c,np.roll(P,-1,0)-c),axis=1).sum()*m2; put([c],b/2,dA,q/dA,s)
    def split(j,js,q,s,rev=False):
        L=[]
        for z in np.linspace(p.z_bif,p.z_bif-ZT*1.0,8)[1:-1]:
            u=(p.z_bif-z)/ZT; w=u*u*(3-2*u); c1,c2=sec(z,j,p.n_tubes,p.t_tube),sec(z,js,2*p.n_tubes,p.t_tube); sg=np.sign(js-j); c=(c1[1]+sg*c1[4]/2*.45*c1[2])*(1-w)+c2[1]*w; L.append((c,c2[4]/2,c2[4]*c2[5]*.85*m2))
        for c,b,a in (L[::-1] if rev else L): put([c],b,a,q/a,s)
    zd=np.r_[np.linspace(ZF-1.25*I,16*I,34),np.linspace(16*I,-8*I,46)[1:],np.linspace(-8*I,p.z_bif+.7*I,28)[1:]]; zs=np.linspace(p.z_bif-ZT,zE+.3*I,90)
    run(zd,K_DOWN,p.n_tubes,q1,'tube down'); split(K_DOWN,J_DOWN,q1/2,'tube down'); run(zs,J_DOWN,2*p.n_tubes,q1/2,'tube down')
    cD=sec(zE,J_DOWN,2*p.n_tubes,p.t_tube)[1]; rc1=math.hypot(cD[0],cD[1]); aa=(Rb-Ra)*(zE-zf)*m2; zt_=(zE+zf)/2-.05*I
    put(spl([pol(rc1,J_DOWN*PIT,zE-.1*I),pol(rm,(J_DOWN-.12)*PIT,zE-.7*I),pol(rm,(J_DOWN+J_UP)/2*PIT,zt_-.12*I),pol(rm,(J_UP+.12)*PIT,zE-.7*I),pol(rc1,J_UP*PIT,zE-.1*I)],4),.45*I,aa,q1/2/(hE*bE*.85*m2)*.6,'turn')
    zu=np.r_[np.linspace(p.z_bif+.7*I,-8*I,28),np.linspace(-8*I,16*I,46)[1:],np.linspace(16*I,Z_IN-.8*I,38)[1:]]
    run(zs[::-1],J_UP,2*p.n_tubes,q1/2,'tube up'); split(K_UP,J_UP,q1/2,'tube up',True); run(zu,K_UP,p.n_tubes,q1,'tube up')
    # injector
    aU=K_UP*PIT; rU=math.hypot(*sec(Z_IN,K_UP,p.n_tubes,p.t_tube)[1][:2]); af=ci(RF)*m2; rO=Q_RING*I; fi_=lambda x:np.clip((x/I)**2/19.4**2,.02,1)      # flow left in the passage: shared by area of face
    put(spl([pol(rU,aU,Z_IN-.55*I),pol(rU-.16*I,aU,Z_IN-.12*I),pol(Ri-.02*I,aU*.8+A_FEED*.2,Z_IN+.02*I),pol(Rg-.4*I,aU*.15+A_FEED*.85,Z_FD-.12*I),pol(Rg-1.3*I,A_FEED,Z_FD-.05*I)],3),.36*I,af,Qe/32/af,'injector')
    x_=np.linspace(Rg-1.6*I,rO+.9*I,14); put(pol(x_,A_FEED,Z_FD-.05*I),.7*I,af,Qe/32*fi_(x_)/af,'injector')
    zg=(ZC+ZG)/2; c,d=hole(A_PAIR,1); ent=c-d*(zg-zi_)/math.cos(CANT); aent=math.atan2(ent[1],ent[0]); ah=ci(D_O/2*I)*m2; vh=Qe/sum(n*ci(x/2*I)*m2 for _,k,n,x in f1.RINGS if k=='f'); asl_=4*SL*SWD*m2; vs=vh*ah*144/32/asl_
    put(spl([pol(rO+.42*I,A_FEED-.05*DEG,Z_FD-.14*I),pol(rO+.02*I,A_FEED-.5*DEG,Z_FD-.62*I),pol(rO,A_FEED-1.0*DEG,ZG+.02*I),pol(rO,A_FEED-1.9*DEG,zg+.03*I),pol(rO,(A_FEED-1.9*DEG)*.4+aent*.6,zg)],2),SWD,asl_,vs,'groove')
    s_=np.linspace((f1.T_RING-.02*I)/math.cos(CANT),0,10); put(c-d*s_[:,None],D_O/2*I,ah,vh,'doublet')
    P=np.concatenate([s[0] for s in S]); r=np.concatenate([s[1] if len(s[1])==len(s[0]) else np.full(len(s[0]),s[1][0]) for s in S]); ar=np.concatenate([s[2] for s in S]); v=np.concatenate([s[3] for s in S]); g=sum([s[4] for s in S],[]); return P,r,ar,v,g,rot
def spl(C,step):
    from scipy.interpolate import CubicSpline
    C=np.array([np.asarray(c,float).ravel() for c in C]); L=np.r_[0,np.cumsum(np.sqrt(np.linalg.norm(np.diff(C,axis=0),axis=1)))]; f=CubicSpline(L,C); return dens(f(np.linspace(0,L[-1],200)),step)
def resample(P,r,a,v,g,rot):
    """one spline through everything (centripetal), light smoothing, step tied to the size of the passage"""
    from scipy.interpolate import PchipInterpolator,CubicSpline
    k=np.r_[True,np.linalg.norm(np.diff(P,axis=0),axis=1)>.4]; P,r,a,v=P[k],r[k],a[k],v[k]; g=[x for x,y in zip(g,k) if y]; L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]
    f=PchipInterpolator(L,P); s=[0.]; rr=lambda q:np.interp(q,L,r)
    while s[-1]<L[-1]: s.append(s[-1]+min(max(.30*rr(s[-1]),1.2),14))
    s=np.array(s[:-1]+[L[-1]]); Q=f(s)
    for _ in range(4): Q[1:-1]=.25*Q[:-2]+.5*Q[1:-1]+.25*Q[2:]
    j=np.clip(np.searchsorted(L,s,'right')-1,0,len(g)-1); return Q,rr(s),np.interp(s,L,a),np.interp(s,L,v),[g[i] for i in j]
def check(Q,rad,g):
    """is every path point on the liquid side of the nearest surface, and how close is the wall?  wheels are left out: they turn"""
    from scipy.spatial import cKDTree
    V,N=[],[]
    for k,ms in OUT.items():
        if k in('fuel-inducer','fuel-impeller','injector-holes'): continue
        v,n,t=join(ms); V+=[v[t].mean(1),v]; N+=[unit(n[t].sum(1)),n]
    V,N=np.concatenate(V),np.concatenate(N); d,i=cKDTree(V).query(Q,k=6); s=(((Q[:,None]-V[i])*N[i]).sum(-1)); bad=(np.median(s,1)<0); return d[:,0],bad
def main():
    ROT=('fuel-inducer','fuel-impeller'); COL={'injector-holes':'0a0a0a'}; g=f1.GLB(); n=0; rep={}
    for k,ms in OUT.items():
        if k in ('fuel-duct-1','primary-tubes','secondary-tubes') and '--all' not in sys.argv: continue      # the page draws these bores itself
        v,nn,t=join(ms); assert np.isfinite(v).all() and np.isfinite(nn).all(),k; inst=None;locs=None
        if k=='primary-tubes': inst,locs=NB_P,INST
        if k=='secondary-tubes': inst,locs=NB_S,INST
        e=dict(id=k,inside=True); 
        if k in ROT: e['spin_axis_xy']=[X/1000,0]
        fx=lambda m:((m[0]/1000).astype('f4'),m[1].astype('f4'),m[2].astype('u4')); L=[([0,0,0],[0,0,math.sin(j*PIT/2),math.cos(j*PIT/2)]) for j in locs] if locs else None
        g.part(k+'-in',fx((v,nn,t)),fx(inst) if inst else None,L,COL.get(k) or f1.PARTS[k][3],e); n+=len(t); rep[k]=(len(v),len(t))
    fn=HERE+'/out/ride_web.glb'; g.save(fn); print('ride_web.glb',round(os.path.getsize(fn)/1e6,3),'MB',n,'triangles',rep)
    P,r,a,v,s,rot=drop(); Q,r,a,v,s=resample(P,r,a,v,s,rot); d,bad=check(Q,r,s); st=list(dict.fromkeys(s)); print('drop:',len(Q),'points, length',round(np.linalg.norm(np.diff(Q,axis=0),axis=1).sum()/1000,2),'m; largest turn per step',round(math.degrees(max(np.arccos(np.clip((unit(np.diff(Q,axis=0))[1:]*unit(np.diff(Q,axis=0))[:-1]).sum(1),-1,1)))),1),'deg'); print(rot['check'])
    from scipy.spatial import cKDTree
    v_,nn,t=join(OUT['fuel-inducer']+OUT['fuel-impeller']); W=pol(np.array(rot['r'])*1000,np.array(rot['theta_rel']),np.array(rot['z'])*1000,X); cc=v_[t].mean(1); cn=unit(nn[t].sum(1)); dw,iw=cKDTree(cc).query(W,k=5); ow=np.median(((W[:,None]-cc[iw])*cn[iw]).sum(-1),1)<0; print('in the turning frame: nearest blade or shroud',round(dw[:,0].min(),1),'mm; points inside metal',int(ow.sum()),'of',len(W))
    tu=np.degrees(np.arccos(np.clip((unit(np.diff(Q,axis=0))[1:]*unit(np.diff(Q,axis=0))[:-1]).sum(1),-1,1))); print('sharpest turns',[(s[k+1],round(float(tu[k]),1)) for k in np.argsort(-tu)[:8]])
    for x in st:
        i=[j for j,y in enumerate(s) if y==x]; print(f"  {x:10s} n={len(i):4d}  wall distance min {d[i].min():6.1f} mm  outside {int(bad[i].sum()):3d}  radius {r[i].min():.1f}-{r[i].max():.1f} mm  speed {v[i].min():.1f}-{v[i].max():.1f} m/s")
    fp=HERE+'/out/paths.json'; J=[q for q in json.load(open(fp)) if q['id']!='drop']
    assert len(Q)==len(s)==len(r)==len(a)==len(v)
    J.append(dict(id='drop',fluid='rp1',note='one drop from the No. 1 fuel inlet to the injector face; lab frame at full speed. radius_m = clear radius round the line, area_m2 = open area of the whole passage at that place, v_full_m_s = computed speed at full power',points=(Q/1000).round(6).tolist(),stage=[{'slot':'manifold','groove':'injector','doublet':'injector'}.get(x,x) for x in s],detail=s,radius_m=(r/1000).round(5).tolist(),area_m2=[float(f'{x:.4g}') for x in a],v_full_m_s=v.round(2).tolist(),rotating=rot,tubes=dict(down=K_DOWN,up=K_UP,pitch_rad=PIT),doublet=dict(centre=[round(float(c)/1000,6) for c in pol(Q_RING*I,A_PAIR,zi_)],meets_below_face_m=round(HS/math.tan(CANT)/1000,5))))
    json.dump(J,open(fp+'.tmp','w'),separators=(',',':')); os.replace(fp+'.tmp',fp)
if __name__=='__main__': main()
