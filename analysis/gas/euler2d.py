"""Axisymmetric Euler, finite volume on a structured body-fitted grid. MUSCL (van Albada, primitive) + HLLC,
HLL near strong shocks (cures carbuncles at Mach discs), 2-stage SSP Runge-Kutta, local time steps to steady state.
General EOS p=rho f(e) from gasmodel.Gas. All areas and volumes are per radian."""
import numpy as np, numba as nb
nb.set_num_threads(min(3,nb.get_num_threads()))
NG=2
@nb.njit(inline='always',fastmath=True)
def tab(e,de,t):
    x=e/de
    if x<0: x=0.
    i=int(x); n=t.shape[0]
    if i>n-2: i=n-2
    return t[i]+(x-i)*(t[i+1]-t[i])
@nb.njit(inline='always',fastmath=True)
def lim(a,b):
    ab=a*b
    if ab<=0: return 0.
    return ab*(a+b)/(a*a+b*b)
@nb.njit(inline='always',fastmath=True)
def flux(rl,ul,vl,pl,rr,ur,vr,pr,nx,ny,f0,df,ef,at2,hll):
    xl=pl/rl-f0; xr=pr/rr-f0; el=tab(xl,df,ef); er=tab(xr,df,ef); al=np.sqrt(tab(xl,df,at2)); ar=np.sqrt(tab(xr,df,at2))
    ql=ul*nx+vl*ny; qr=ur*nx+vr*ny
    El=rl*(el+.5*(ul*ul+vl*vl)); Er=rr*(er+.5*(ur*ur+vr*vr))
    wl=np.sqrt(rl); wr=np.sqrt(rr); w=1/(wl+wr); qa=(wl*ql+wr*qr)*w
    aa=np.sqrt((wl*al*al+wr*ar*ar)*w+.5*wl*wr*w*w*(qr-ql)**2)
    sl=min(ql-al,qa-aa); sr=max(qr+ar,qa+aa)
    if sl>=0: return rl*ql, rl*ql*ul+pl*nx, rl*ql*vl+pl*ny, (El+pl)*ql
    if sr<=0: return rr*qr, rr*qr*ur+pr*nx, rr*qr*vr+pr*ny, (Er+pr)*qr
    if hll:
        k=1/(sr-sl)
        return (k*(sr*rl*ql-sl*rr*qr+sl*sr*(rr-rl)), k*(sr*(rl*ql*ul+pl*nx)-sl*(rr*qr*ur+pr*nx)+sl*sr*(rr*ur-rl*ul)),
                k*(sr*(rl*ql*vl+pl*ny)-sl*(rr*qr*vr+pr*ny)+sl*sr*(rr*vr-rl*vl)), k*(sr*(El+pl)*ql-sl*(Er+pr)*qr+sl*sr*(Er-El)))
    sm=(pr-pl+rl*ql*(sl-ql)-rr*qr*(sr-qr))/(rl*(sl-ql)-rr*(sr-qr))
    if sm>=0:
        c=rl*(sl-ql)/(sl-sm); d=sm-ql
        return (rl*ql+sl*(c-rl), rl*ql*ul+pl*nx+sl*(c*(ul+d*nx)-rl*ul), rl*ql*vl+pl*ny+sl*(c*(vl+d*ny)-rl*vl),
                (El+pl)*ql+sl*(c*(El/rl+d*(sm+pl/(rl*(sl-ql))))-El))
    c=rr*(sr-qr)/(sr-sm); d=sm-qr
    return (rr*qr+sr*(c-rr), rr*qr*ur+pr*nx+sr*(c*(ur+d*nx)-rr*ur), rr*qr*vr+pr*ny+sr*(c*(vr+d*ny)-rr*vr),
            (Er+pr)*qr+sr*(c*(Er/rr+d*(sm+pr/(rr*(sr-qr))))-Er))
@nb.njit(parallel=True,fastmath=True,cache=True)
def residual(W,FI,FJ,Sx,Sy,Tx,Ty,A,R,order,shock,f0,df,ef,at2,wall):
    ni=W.shape[0]-4; nj=W.shape[1]-4
    for i in nb.prange(ni+4):
        for j in range(nj+4):
            s=0.
            if 0<i<ni+3 and 0<j<nj+3:
                p=W[i,j,3]
                for q in (W[i-1,j,3],W[i+1,j,3],W[i,j-1,3],W[i,j+1,3]):
                    m=max(p,q)/min(p,q)
                    if m>s: s=m
            shock[i,j]=s>1.8
    for i in nb.prange(ni+1):
        for j in range(nj):
            I=i+2; J=j+2; a=Sx[i,j]; b=Sy[i,j]; S=np.hypot(a,b)
            L=np.empty(4); Q=np.empty(4)
            for k in range(4):
                w0=W[I-2,J,k]; w1=W[I-1,J,k]; w2=W[I,J,k]; w3=W[I+1,J,k]
                L[k]=w1+order*.5*lim(w1-w0,w2-w1); Q[k]=w2-order*.5*lim(w2-w1,w3-w2)
            h=shock[I-1,J] or shock[I,J]
            f=flux(L[0],L[1],L[2],L[3],Q[0],Q[1],Q[2],Q[3],a/S,b/S,f0,df,ef,at2,h)
            for k in range(4): FI[i,j,k]=f[k]*S
    for i in nb.prange(ni):
        L=np.empty(4); Q=np.empty(4)
        for j in range(nj+1):
            I=i+2; J=j+2; a=Tx[i,j]; b=Ty[i,j]; S=np.hypot(a,b)
            if S<1e-14:
                for k in range(4): FJ[i,j,k]=0.
                continue
            for k in range(4):
                w0=W[I,J-2,k]; w1=W[I,J-1,k]; w2=W[I,J,k]; w3=W[I,J+1,k]
                L[k]=w1+order*.5*lim(w1-w0,w2-w1); Q[k]=w2-order*.5*lim(w2-w1,w3-w2)
            if wall and j==nj:             # impermeable wall: no leak, linearised Riemann wall pressure
                q=L[1]*a/S+L[2]*b/S; pw=L[3]+L[0]*q*np.sqrt(tab(L[3]/L[0]-f0,df,at2)); pw=max(pw,.1*L[3])
                FJ[i,j,0]=0.; FJ[i,j,1]=pw*a; FJ[i,j,2]=pw*b; FJ[i,j,3]=0.
                continue
            h=shock[I,J-1] or shock[I,J]
            f=flux(L[0],L[1],L[2],L[3],Q[0],Q[1],Q[2],Q[3],a/S,b/S,f0,df,ef,at2,h)
            for k in range(4): FJ[i,j,k]=f[k]*S
    for i in nb.prange(ni):
        for j in range(nj):
            for k in range(4): R[i,j,k]=FI[i,j,k]-FI[i+1,j,k]+FJ[i,j,k]-FJ[i,j+1,k]
            R[i,j,2]+=W[i+2,j+2,3]*A[i,j]
@nb.njit(parallel=True,fastmath=True,cache=True)
def update(W,U0,R,V,Sx,Sy,Tx,Ty,cfl,stage,de,ft,f0,df,ef,at2,dts,rho_floor,p_floor):
    ni,nj=V.shape; res=0.
    for i in nb.prange(ni):
        loc=0.
        for j in range(nj):
            r,u,v,p=W[i+2,j+2,0],W[i+2,j+2,1],W[i+2,j+2,2],W[i+2,j+2,3]; e=tab(p/r-f0,df,ef)
            if stage==0:
                a=np.sqrt(tab(p/r-f0,df,at2))
                sx=.5*(Sx[i,j]+Sx[i+1,j]); sy=.5*(Sy[i,j]+Sy[i+1,j]); tx=.5*(Tx[i,j]+Tx[i,j+1]); ty=.5*(Ty[i,j]+Ty[i,j+1])
                lam=abs(u*sx+v*sy)+a*np.hypot(sx,sy)+abs(u*tx+v*ty)+a*np.hypot(tx,ty)
                dts[i,j]=cfl/lam
                U0[i,j,0]=r; U0[i,j,1]=r*u; U0[i,j,2]=r*v; U0[i,j,3]=r*(e+.5*(u*u+v*v))
            k=dts[i,j]
            a0=r+k*R[i,j,0]; a1=r*u+k*R[i,j,1]; a2=r*v+k*R[i,j,2]; a3=r*(e+.5*(u*u+v*v))+k*R[i,j,3]
            if stage==1:
                a0=.5*(a0+U0[i,j,0]); a1=.5*(a1+U0[i,j,1]); a2=.5*(a2+U0[i,j,2]); a3=.5*(a3+U0[i,j,3])
                loc+=abs(a0-U0[i,j,0])/U0[i,j,0]
            a0=max(a0,rho_floor); u=a1/a0; v=a2/a0; e=a3/a0-.5*(u*u+v*v)
            p=a0*tab(e,de,ft)
            if e<=0 or p<p_floor: p=max(p_floor,a0*ft[0])
            W[i+2,j+2,0]=a0; W[i+2,j+2,1]=u; W[i+2,j+2,2]=v; W[i+2,j+2,3]=p
        res+=loc
    return res/(ni*nj)
def metrics(X,Y):
    """X,Y node arrays (ni+1,nj+1)."""
    dx=X[:,1:]-X[:,:-1]; dy=Y[:,1:]-Y[:,:-1]; ym=.5*(Y[:,1:]+Y[:,:-1]); Sx=dy*ym; Sy=-dx*ym
    dx=X[1:]-X[:-1]; dy=Y[1:]-Y[:-1]; ym=.5*(Y[1:]+Y[:-1]); Tx=-dy*ym; Ty=dx*ym
    x=[X[:-1,:-1],X[1:,:-1],X[1:,1:],X[:-1,1:]]; y=[Y[:-1,:-1],Y[1:,:-1],Y[1:,1:],Y[:-1,1:]]
    A=0;V=0
    for k in range(4):
        c=x[k]*y[(k+1)%4]-x[(k+1)%4]*y[k]; A=A+c/2; V=V+c*(y[k]+y[(k+1)%4])/6
    return Sx,Sy,Tx,Ty,A,V     # V = integral of y dA
class Solver:
    """bc: dict with 'left': callable(W) or fixed ghost array (nj,4); 'top': 'wall' or fixed state (4,) ; right: extrapolation"""
    def __init__(s,X,Y,gas,W0,left,top='wall'):
        s.X,s.Y,s.gas=X,Y,gas; s.m=[np.ascontiguousarray(q) for q in metrics(X,Y)]
        ni,nj=X.shape[0]-1,X.shape[1]-1; s.ni,s.nj=ni,nj
        s.W=np.zeros((ni+4,nj+4,4)); s.W[2:-2,2:-2]=W0; s.left,s.top=left,top
        s.FI=np.zeros((ni+1,nj,4)); s.FJ=np.zeros((ni,nj+1,4)); s.R=np.zeros((ni,nj,4)); s.U0=np.zeros((ni,nj,4)); s.dt=np.zeros((ni,nj))
        s.sh=np.zeros((ni+4,nj+4),np.bool_)
        Tx,Ty=s.m[2][:,-1],s.m[3][:,-1]; S=np.hypot(Tx,Ty); s.nx,s.ny=Tx/S,Ty/S; s.hist=[]
        s.floor=(1e-9,1e-4)
    def bc(s):
        W=s.W
        W[2:-2,1]=W[2:-2,2]; W[2:-2,0]=W[2:-2,3]; W[2:-2,:2,2]*=-1
        if isinstance(s.top,str):
            for g in (0,1):
                a=W[2:-2,-3-g]; b=W[2:-2,-2+g]; q=a[:,1]*s.nx+a[:,2]*s.ny
                b[:,0]=a[:,0]; b[:,3]=a[:,3]; b[:,1]=a[:,1]-2*q*s.nx; b[:,2]=a[:,2]-2*q*s.ny
        else: W[2:-2,-2:]=s.top
        if callable(s.left): W[1,2:-2]=W[0,2:-2]=s.left(W[2,2:-2])
        else: W[0:2,2:-2]=s.left
        W[-2]=W[-3]; W[-1]=W[-3]
    def run(s,n,cfl=0.8,order=1.0,tol=1e-7,every=200,verbose=False,cb=None):
        g=s.gas; Sx,Sy,Tx,Ty,A,V=s.m
        for it in range(n):
            for st in (0,1):
                s.bc(); residual(s.W,s.FI,s.FJ,Sx,Sy,Tx,Ty,A,s.R,order,s.sh,g.f0,g.df,g.ef,g.a2,isinstance(s.top,str))
                r=update(s.W,s.U0,s.R,V,Sx,Sy,Tx,Ty,cfl,st,g.de,g.ftab,g.f0,g.df,g.ef,g.a2,s.dt,*s.floor)
            if it%every==0:
                s.hist.append(r)
                if verbose: print(it,f'{r:.3e}',*( [cb(s)] if cb else []),flush=True)
                if r<tol: break
                h=s.hist
                if it>n//2 and len(h)>12 and min(h[-6:])>.8*min(h[:-6]): break      # residual has levelled off (limiter ringing); no more to gain
        s.bc(); return it
    def fields(s):
        w=s.W[2:-2,2:-2]; r,u,v,p=[w[...,k] for k in range(4)]; T=s.gas.T(p,r); M=np.hypot(u,v)/s.gas.a(p,r)
        xc=.25*(s.X[:-1,:-1]+s.X[1:,:-1]+s.X[1:,1:]+s.X[:-1,1:]); yc=.25*(s.Y[:-1,:-1]+s.Y[1:,:-1]+s.Y[1:,1:]+s.Y[:-1,1:])
        return xc,yc,r,u,v,p,T,M
