"""Light meshes for the web model: the heavy round parts drawn as skins, tubes with 6 sides, blades with 14 triangles.
Same dimensions as the solids in f1.py. mm in, metres out: (positions, normals, triangles)."""
import math
import numpy as np
from numba import njit
from f1 import I,PI
import f1
def unit(a): return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-12)
def out(L,scale=1000.):
    n=0;V,N,T=[],[],[]
    for v,k,t in L: V.append(v);N.append(k);T.append(np.asarray(t)+n);n+=len(v)
    return (np.concatenate(V)/scale).astype('f4'),np.concatenate(N).astype('f4'),np.concatenate(T).astype('u4')
def orient(V,N,T):
    f=np.cross(V[T[:,1]]-V[T[:,0]],V[T[:,2]]-V[T[:,0]]); b=(f*N[T].sum(1)).sum(1)<0; T=np.where(b[:,None],T[:,::-1],T); a=np.linalg.norm(f,axis=1); return V,N,T[a>1e-6]
def quads(n,m,wrap):
    i,j=np.meshgrid(np.arange(n-1),np.arange(m if wrap else m-1),indexing='ij'); a=i*m+j; b=a+m; c=(i+1)*m+(j+1)%m; d=i*m+(j+1)%m
    return np.concatenate([np.stack([a,b,c],-1).reshape(-1,3),np.stack([a,c,d],-1).reshape(-1,3)])
def turn(prof,m=64,x0=0,side=1,split=.80):
    """revolve [(r,z)] about x=x0; side=+1 normals away from the axis or, on flat faces, to the left of travel; sharp corners stay sharp"""
    q=np.array(prof,float); q=q[np.r_[True,np.linalg.norm(np.diff(q,axis=0),axis=1)>1e-6]]; d=unit(np.diff(q,axis=0)); nl=np.stack([-d[:,1],d[:,0]],-1)*side; runs=[];s=0; th=np.linspace(0,2*PI,m,endpoint=False); c,si=np.cos(th),np.sin(th); O=[]
    for i in range(1,len(d)):
        if d[i]@d[i-1]<split: runs.append((s,i));s=i
    for a,b in runs+[(s,len(d))]:
        k=q[a:b+1]; w=nl[a:b]; nn=unit(np.concatenate([w[:1],w[:-1]+w[1:],w[-1:]])); V=np.stack([x0+k[:,:1]*c,k[:,:1]*si,np.repeat(k[:,1:],m,1)],-1).reshape(-1,3); N=np.stack([nn[:,:1]*c,nn[:,:1]*si,np.repeat(nn[:,1:],m,1)],-1).reshape(-1,3); O.append(orient(V,N,quads(len(k),m,True)))
    return O
def skin(P,C,wrap=True):
    """grid of points (n,m,3) round centres C: smooth normals pointing away from C"""
    du=np.gradient(P,axis=0); dv=(np.roll(P,-1,1)-np.roll(P,1,1)) if wrap else np.gradient(P,axis=1); N=unit(np.cross(du,dv)); s=np.sign(((P-C)*N).sum(-1,keepdims=True)); s[s==0]=1; N=N*s; return orient(P.reshape(-1,3),N.reshape(-1,3),quads(*P.shape[:2],wrap))
def shingles(p):
    """opening profile lines of nozzle_extension(), outer skin with bands and hot wall"""
    W=p.wall(); z0,z1,n=p.z_joint,p.z_exit,p.n_shingle; t=.06*I; H=(z0-z1)/n; wj=f1._wj(p)
    def outr(z): u=min(1,(z0-z)/(5*I)); return max(float(W(z)),wj if z>z0-.6*I else 0)+(.85*(1-.5*(z0-z)/(z0-z1))*u+(1-u)*1.20)*I+t
    o=[(wj+1.3*I,z0),(wj+3.0*I,z0),(wj+3.0*I,z0-.7*I),(outr(z0-.75*I),z0-.7*I),(outr(z0-2.5*I),z0-2.5*I),(outr(z0-5*I),z0-5*I)]
    for k in range(1,12): z=z0+(z1-z0)*k/12; w=1.8*I; g=.03*I; a,b=outr(z+w/2)+g,outr(z-w/2)+g; o+=[(a,z+w/2),(a+1.05*I,z+w*.24),(b+1.05*I,z-w*.24),(b,z-w/2)]
    r=outr(z1); o+=[(outr(z1+3.2*I),z1+3.2*I),(r+1.7*I,z1+2.6*I),(r+1.7*I,z1),(r,z1)]
    h=[(wj-1.1*I,z0-.14*I)]
    for k in range(n): a=z0-k*H; b=a-H; A=(wj if k==0 else float(W(a)))+.30*I; B=float(W(max(b,z1)))+.02*I; h+=[(A,a-.14*I if k==0 else a),(B,max(b,z1))]
    return o,h
def nozzle_extension(p,m=64): o,h=shingles(p); return out(turn(o,56)+turn(h,44,side=-1)),None
def hatbands(p,m=50):
    O=[]
    for hh,hat in f1.BANDS:
        z=p.z_tubes_end+hh*I; w=(1.7 if hat else 1.3)*I; g=.05*I; a,b=p.r_out(z+w/2)+g,p.r_out(z-w/2)+g
        O+=turn([(a,z+w/2),(a+1.05*I,z+w*.24),(b+1.05*I,z-w*.24),(b,z-w/2)] if hat else [(a+.2*I,z+w/2),(b+.2*I,z-w/2)],m)
    return out(O),None
def sections(p,th,off=0.,n=12):
    """outline of the exhaust collar at angle th: arc points, then the flat against the chamber"""
    pl,f,_=f1._man_sec(p,th,0,off); e=[q for q in f.edges() if q.length>1]; arc=max(e,key=lambda q:q.length/((q@0)-(q@1)).length); return np.array([tuple(arc@(i/(n-1))) for i in range(n)])
def exhaust_manifold(p):
    n=13; T=[math.radians(x) for x in np.linspace(0,180,17)]; S=[sections(p,t,0,n) for t in T]; mir=lambda s:s*np.array([1,-1,1]); ring_=np.array(S+[mir(s) for s in S[-2::-1]]); O=[skin(ring_,ring_.mean(1,keepdims=True),False)]
    fl=np.stack([ring_[:,0],ring_[:,-1]],1); O.append(skin(fl,ring_.mean(1,keepdims=True),False))
    for k in range(15):
        a=math.radians(24+k*(360-48)/14); h=.45*I
        s=sections(p,a if a<=PI else 2*PI-a,.5*I,n); s=s if a<=PI else mir(s); b=sections(p,a if a<=PI else 2*PI-a,0,n); b=b if a<=PI else mir(b); d=np.array([-math.sin(a),math.cos(a),0])*h
        for u,v in ((b-d,s-d),(s-d,s+d),(s+d,b+d)): G=np.array([u,v]); c=b.mean(0) if u is not b-d else 0; V,N,Q=skin(G,s.mean(0)[None,None],False); O.append((V,N,Q))
    xb=p.hx_x2+p.dx; zt=p.hx_z2; zc=p.man(0)[1]; rl=f1._man_sec(p,0,0)[2]; xo=sum(p.man(0)[::2])-.4*I; rn=(xo-rl-.5*I)/2; xn=xo-rn; Q=[(xb,zt,12.2*I),(xb+.08*(xn-xb),zt-6*I,12.0*I),(xn,zc,rn)]; from_=np.linspace(0,1,7); from scipy.interpolate import CubicSpline
    f=CubicSpline([0,.35,1],np.array(Q)); a=np.linspace(0,2*PI,28,endpoint=False); G=f(from_); P=np.stack([G[:,:1]+G[:,2:]*np.cos(a),G[:,2:]*np.sin(a),np.repeat(G[:,1:2],28,1)],-1); O.append(skin(P,np.stack([G[:,0],0*G[:,0],G[:,1]],-1)[:,None]))
    O+=turn([(12.2*I,zt-.7*I),(13.4*I,zt-.7*I),(13.4*I,zt),(12.2*I,zt)],32,xb,side=-1)
    W0,zj=f1._wj(p),p.z_joint; rB=W0+f1.SLOT[1]; O+=turn([(rB+.14*I,zj+1.3*I),(rB+.14*I,zj+.24*I),(W0+3.0*I,zj+.24*I),(W0+3.0*I,zj+.02*I)],64)
    return out(O),None
def hx_lines(p):
    from scipy.interpolate import PchipInterpolator
    Q=p.hx(); zz=[q[0] for q in Q][::-1]; return Q,Q[0][0],Q[0][0]-Q[-1][0],PchipInterpolator(zz,[q[1] for q in Q][::-1]),PchipInterpolator(zz,[q[2] for q in Q][::-1])
def pipe_skin(a,b,r0,r1,m=12,cap=True):
    a,b=np.array(a,float),np.array(b,float); d=unit(b-a); u=unit(np.cross(d,[0,0,1.] if abs(d[2])<.9 else [1.,0,0])); v=np.cross(d,u); t=np.linspace(0,2*PI,m,endpoint=False); c=np.cos(t)[:,None]*u+np.sin(t)[:,None]*v; P=np.array([a+r0*c,b+r1*c]); O=[skin(P,np.array([[a],[b]]))]
    if cap: V=np.concatenate([P[1],[b]]); O.append(orient(V,np.repeat(d[None],m+1,0),np.array([(i,(i+1)%m,m) for i in range(m)])))
    return O
def heat_exchanger(p):
    Q,z0,L,fx,fr=hx_lines(p); m=36; a=np.linspace(0,2*PI,m,endpoint=False); O=[]
    def tube_(zs,xs,rs): P=np.stack([np.asarray(xs)[:,None]+np.asarray(rs)[:,None]*np.cos(a),np.asarray(rs)[:,None]*np.sin(a),np.repeat(np.asarray(zs)[:,None],m,1)],-1); return skin(P,np.stack([xs,0*np.asarray(xs),zs],-1)[:,None])
    zs=np.r_[z0-L*np.array([0,.07,.14,.2,.27,.34,.40,.46,.52,.58,.64,.69]),z0-L*np.array([.895,.93,.97,1.])]; O.append(tube_(zs[:12],fx(zs[:12]),fr(zs[:12]))); O.append(tube_(zs[12:],fx(zs[12:]),fr(zs[12:])))
    f=np.linspace(.69,.895,33); z=z0-L*f; O.append(tube_(z,fx(z),fr(z)+.62*I*(np.arange(33)%4>=1)*(np.arange(33)%4<=3)*np.where(np.arange(33)%4==2,1,.75)))       # bellows as one wavy skin
    z=z0-.27*L; r=float(fr(z)); O+=turn([(r,z+.4*I),(r+.9*I,z+.4*I),(r+.9*I,z-.4*I),(r,z-.4*I)],m,float(fx(z)))
    zf=z0; O+=turn([(19.95*I,zf),(22.25*I,zf),(22.25*I,zf-.9*I),(19.95*I,zf-.9*I)],48,p.tp_x); x2,z1=Q[-1][1],Q[-1][0]; O+=turn([(12.2*I,z1+.7*I),(13.4*I,z1+.7*I),(13.4*I,z1),(12.2*I,z1)],32,x2)
    for g,h in ((150,.15),(210,.15),(130,.33),(230,.33)):
        c,s=math.cos(math.radians(g)),math.sin(math.radians(g)); z=z0-h*L; x,r=float(fx(z)),float(fr(z)); q=lambda k:(x+(r+k*I)*c,(r+k*I)*s,z); O+=pipe_skin(q(-.1),q(2.6),1.3*I,1.3*I,10,False)+pipe_skin(q(2.6),q(3.2),2.2*I,2.2*I,12)
    return out(O),None
def coils(p):
    Q,z0,L,fx,fr=hx_lines(p); O=[]
    def tor(R,a,z,x,n=28,m=6): t=np.linspace(0,2*PI,n+1)[:,None]; f=np.linspace(0,2*PI,m,endpoint=False)[None]; C=np.stack([x+R*np.cos(t),R*np.sin(t),z+0*t],-1); O.append(skin(np.stack([x+(R+a*np.cos(f))*np.cos(t),(R+a*np.cos(f))*np.sin(t),z+a*np.sin(f)+0*t],-1),C))
    for k in range(5): z=z0-.09*L-k*2.1*I; [tor(q*I,.55*I,z,float(fx(z))) for q in (17.2,14.6)]
    for k in range(9): z=z0-.40*L-k*2.2*I; tor(float(fr(z))-2.6*I,.75*I,z,float(fx(z)))
    return out(O)
def tubes(p,kind):
    """hot half 3 sides and back half 3 sides, exact ellipse normals"""
    prim=kind=='primary-tubes'; a=np.radians([0,45,90,135,180,225,270,315])[:]; a=np.radians([0,60,120,180,240,300]); O=[]
    zs=np.array([p.z_flange/I-.9,15,7,0,-6,-15,p.z_bif/I])*I if prim else np.linspace(p.z_bif,p.z_tubes_end,5); jobs=[(p.n_tubes,0)] if prim else [(2*p.n_tubes,s*PI/2/p.n_tubes) for s in (1,-1)]
    for n,off in jobs:
        P=[];N=[]
        for pl,b,h in f1._tube_secs(p,list(zs),n,off):
            o,x,y=(np.array(tuple(q)) for q in (pl.origin,pl.x_dir,pl.y_dir)); e=1.0; P.append(o+(b/2*np.cos(a))[:,None]*x+(h/2*np.sin(a))[:,None]*y); N.append(unit((np.cos(a)/b)[:,None]*x+(np.sin(a)/h)[:,None]*y))
        P=np.array(P);N=np.array(N); O.append(orient(P.reshape(-1,3),N.reshape(-1,3),quads(len(zs),6,True)))
    return out(O)
def bucket(c,hgt,camber,th,flip,place):
    s=np.linspace(-1,1,4); k=-1 if flip else 1; A=np.stack([c/2*s,k*(camber*(1-s*s)+th*.5*(1-s*s)+.02*I)],1); B=np.stack([c/2*s,k*(camber*(1-s*s)-th*.5*(1-s*s)-.02*I)],1); O=[]
    for q,sg in ((A,1),(B,-1)):
        d=unit(np.gradient(q,axis=0)); n=np.stack([-d[:,1],d[:,0]],1)*sg*k; V=np.concatenate([np.stack([np.full(4,h),q[:,1],-q[:,0]],1) for h in (0,hgt)]); N=np.tile(np.stack([0*n[:,0],n[:,1],-n[:,0]],1),(2,1)); O.append(orient(V+np.array(place),N,quads(2,4,False)))
    V=np.array([[hgt,A[i,1],-A[i,0]] for i in range(4)]+[[hgt,B[i,1],-B[i,0]] for i in (1,2)])+np.array(place); O.append((V,np.repeat([[1.,0,0]],6,0),np.array([(0,1,4),(1,2,4),(2,5,4),(2,3,5)]))); return out(O)
def one(p,name):
    if name in('primary-tubes','secondary-tubes'): return tubes(p,name)
    rp=p.d_tpitch/2; z1,zs,z2=p.zt()
    if name in('turbine-wheel-1','turbine-wheel-2'): h,z=(p.h_b1,z1) if name[-1]=='1' else (p.h_b2,z2); return bucket(p.w_blade*.97,h-.1*I,.36*I,.2*I,False,(rp-h/2+.003*I,-.18*I,z))
    if name=='turbine-stator': return bucket(.95*I,p.h_st-.02*I,.28*I,.13*I,True,(rp-p.h_st/2+.01*I,.14*I,zs))
BASE={'nozzle-extension':nozzle_extension,'hatbands':hatbands,'exhaust-manifold':exhaust_manifold,'heat-exchanger':heat_exchanger}
# ------------------------------------------------------------------ what can be seen from outside
@njit(cache=True)
def _ids(P,W,zb,idb):
    for k in range(len(P)):
        x=P[k,:,0];y=P[k,:,1];z=P[k,:,2]; d=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])
        if abs(d)<1e-12: continue
        for j in range(max(0,int(y.min())),min(W-1,int(y.max())+1)+1):
            for i in range(max(0,int(x.min())),min(W-1,int(x.max())+1)+1):
                u=((i-x[0])*(y[2]-y[0])-(x[2]-x[0])*(j-y[0]))/d; v=((x[1]-x[0])*(j-y[0])-(i-x[0])*(y[1]-y[0]))/d
                if u<0 or v<0 or u+v>1: continue
                q=z[0]+u*(z[1]-z[0])+v*(z[2]-z[0])
                if q>zb[j,i]: zb[j,i]=q; idb[j,i]=k
def seen(tris,n=90,W=1500):
    """count of pixels in which each triangle is the front one, over n directions round the whole engine"""
    c=(tris.reshape(-1,3).min(0)+tris.reshape(-1,3).max(0))/2; R=np.linalg.norm(tris.reshape(-1,3)-c,axis=1).max()*1.01; s=np.zeros(len(tris),int)
    for i in range(n):
        z=1-2*(i+.5)/n; a=i*PI*(3-5**.5); d=np.array([math.sqrt(1-z*z)*math.cos(a),math.sqrt(1-z*z)*math.sin(a),z]); u=unit(np.cross(d,[0,0,1.] if abs(z)<.95 else [1.,0,0])); v=np.cross(d,u); Q=(tris-c)@np.stack([u,v,d],1); Q[...,:2]=(Q[...,:2]/R+1)*W/2; zb=np.full((W,W),-1e9); ib=np.full((W,W),-1,np.int64); _ids(Q,W,zb,ib); k,m=np.unique(ib[ib>=0],return_counts=True); s[k]+=m
    return s
