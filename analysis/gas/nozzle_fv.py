"""Nozzle interior by the finite-volume Euler solver. python nozzle_fv.py [ni nj]"""
import sys, os, numpy as np, time
from euler2d import Solver; from gasmodel import Gas; import geom, spec
HERE=os.path.dirname(os.path.abspath(__file__))
def grid(ni,nj,r,x0,x1,stretch=1.0):
    # points clustered at the throat
    s=np.linspace(0,1,4001); X=x0+(x1-x0)*s; rt=r(0.0); w=1/(0.012+0.022*np.clip(np.abs(X)/rt,0,1.6)); c=np.cumsum(w); c=(c-c[0])/(c[-1]-c[0])
    x=np.interp(np.linspace(0,1,ni+1),c,X); eta=np.linspace(0,1,nj+1); eta=eta*(1+0.35*(1-eta))   # mild wall clustering
    Y=r(x)[:,None]*eta[None,:]; return np.repeat(x[:,None],nj+1,1),Y
def inflow(gas):
    """stagnation inlet: chamber isentrope plus the outgoing acoustic characteristic, p_b-p_i = rho a (u_b-u_i)"""
    o_=np.argsort(gas.Vt); Vs,ls,rs=gas.Vt[::-1],gas.lpu[::-1],gas.lrt[::-1]
    # finer near stagnation, where V(p) is steep
    u_=np.linspace(0,Vs[-1]*.5,4000); h=gas.h0-.5*u_*u_; L=np.interp(h,gas.h,gas.lp); D=np.exp(np.interp(L,gas.lp,np.log(gas.rho)))
    P=gas.p0*np.exp(np.concatenate([[0],np.cumsum(-.5*(u_[1:]/np.exp(L[1:])*D[1:]+u_[:-1]/np.exp(L[:-1])*D[:-1])*np.diff(u_))]))     # dp=-rho u du
    def f(w):
        o=np.empty_like(w); p,ui=w[:,3],w[:,1]; Z=w[:,0]*gas.a(p,w[:,0]); u=np.clip(ui,0,u_[-1])
        for k in range(4): u=np.clip(u-(np.interp(u,u_,P)-p-Z*(u-ui))/(-np.interp(u,u_,D)*u-Z),0,u_[-1])
        o[:,0]=np.interp(u,u_,D); o[:,1]=u; o[:,2]=0; o[:,3]=np.interp(u,u_,P); return o
    return f
def q1d_init(gas,X,Y,r):
    x=.5*(X[1:,0]+X[:-1,0]); R=r(x); i0=np.argmin(R); eps=np.maximum((R/R.min())**2,1.0001)
    p=np.where(np.arange(len(x))<=i0,gas.p_sub(eps),gas.p_sup(eps)); q=np.log(p); rho=np.exp(np.interp(q,gas.lpu,gas.lrt)); V=np.interp(q,gas.lpu,gas.Vt)
    W=np.zeros((X.shape[0]-1,X.shape[1]-1,4)); W[...,0]=rho[:,None]; W[...,1]=V[:,None]; W[...,3]=p[:,None]
    yc=.25*(Y[1:,1:]+Y[:-1,1:]+Y[1:,:-1]+Y[:-1,:-1]); sl=np.gradient(R,x); W[...,2]=V[:,None]*sl[:,None]*yc/R[:,None]; return W
def solve(ni,nj,gas,r,x0,x1,n=20000,tol=2e-7,verbose=False,**k):
    X,Y=grid(ni,nj,r,x0,x1); s=Solver(X,Y,gas,q1d_init(gas,X,Y,r),inflow(gas)); s.run(n,tol=tol,verbose=verbose,every=250,cb=lambda s:thrust(s)[0]/spec.LBF,**k); return s
def thrust(s):
    """vacuum thrust N, mass flow kg/s from exit-face fluxes; and from the wall-pressure route"""
    fx=2*np.pi*s.FI[-1,:,1].sum(); m=2*np.pi*s.FI[-1,:,0].sum(); m_in=2*np.pi*s.FI[0,:,0].sum()
    Fin=2*np.pi*s.FI[0,:,1].sum(); pw=-2*np.pi*s.FJ[:,-1,1].sum()
    return fx,m,m_in,Fin+pw
def wall_values(s):
    """pressure at the wall face, linear extrapolation from two cells (ln p); T, Mach from the wall streamline isentrope"""
    xc,yc,r,u,v,p,T,M=s.fields(); xw=.5*(s.X[1:,-1]+s.X[:-1,-1]); yw=.5*(s.Y[1:,-1]+s.Y[:-1,-1])
    lp=np.log(p); t=(yw-yc[:,-1])/(yc[:,-1]-yc[:,-2]); pw=np.exp(lp[:,-1]+t*(lp[:,-1]-lp[:,-2]))
    q=np.log(np.minimum(pw,s.gas.p0)); rho=np.exp(np.interp(q,s.gas.lpu,s.gas.lrt)); V=np.interp(q,s.gas.lpu,s.gas.Vt)
    return xw,yw,pw,s.gas.T(pw,rho),V/s.gas.a(pw,rho)
if __name__=='__main__':
    ni,nj=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (120,40)
    gas=Gas('shifting'); r,dr,(x0,x1),_=geom.wall(); t=time.time(); s=solve(ni,nj,gas,r,x0,x1,verbose=True)
    F,m,mi,F2=thrust(s); w=wall_values(s); Gs=gas.q1d()[0]*np.pi*r(0)**2
    print('Fvac lbf',F/spec.LBF,'wall route',F2/spec.LBF,'Cd',m/Gs,mi/Gs,'pwall exit psia',w[2][-1]/spec.PSI,'t',time.time()-t)
