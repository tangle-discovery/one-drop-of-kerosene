"""Plume from the computed exit profile, inviscid axisymmetric Euler (no mixing, no afterburning, single engine, no vehicle base flow).
Ambient air is carried by the same EOS with its true p and rho, so pressure matching at the boundary is right; its temperature label is not used.
Still air: an inviscid steady jet only feels the ambient pressure, but the slip line against still air is Kelvin-Helmholtz unstable and a time-marching
code never settles. For the pad case the air is therefore replaced by a light co-moving gas at the same pressure (rho = LIGHT*jet, u = COFLOW*jet), whose
dynamic pressure is small; the bias is measured by varying LIGHT. In flight the real density and speed are used.
"""
import sys, os, numpy as np, time
LIGHT,COFLOW=0.03,0.5
from euler2d import Solver
def grid(ni,nj,L,H,Re,frac=0.45,kx=2.0):
    """uniform-ish core to y=Re (frac of cells) then stretched to H; x mildly stretched"""
    n1=int(nj*frac); y1=np.linspace(0,Re,n1+1); d=Re/n1; m=nj-n1
    from scipy.optimize import brentq
    g=brentq(lambda g:d*(g**(m+1)-g)/(g-1)-(H-Re),1.0000001,2.0); y=np.concatenate([y1,Re+d*np.cumsum(g**np.arange(1,m+1))])
    s=np.linspace(0,1,ni+1); x=L*(s+(kx-1)*s*s)/kx
    return np.repeat(x[:,None],nj+1,1),np.repeat(y[None,:],ni+1,0)
def solve(gas,prof,Re,amb,L,H,ni,nj,n=12000,frac=0.45,kx=2.0,cfl=0.7,verbose=False,W0=None,n1=None,tol=1e-6,ease=True):
    """prof: function y->(rho,u,v,p) in the jet; amb=(rho,u,0,p). ease: begin with first-order steps. Some jets have two steady answers here, one with a Mach disc and one
    with a plain crossing, and the start decides which is reached (see RESULTS.md), so anything said about a disc must be run both ways"""
    X,Y=grid(ni,nj,L,H,Re,frac,kx); yc=.5*(Y[0,1:]+Y[0,:-1]); left=np.tile(np.array(amb,float),(nj,1)); k=yc<Re; left[k]=np.array(prof(yc[k])).T
    fresh=W0 is None
    if fresh:
        W0=np.tile(np.array(amb,float),(ni,nj,1)); j=np.where(k)[0]; W0[:max(2,ni//20),k]=left[k]
    s=Solver(X,Y,gas,W0,left,top=np.array(amb,float)); s.floor=(amb[0]*1e-7,amb[3]*1e-6)
    if (fresh and ease) or n1: s.run(n1 or n//4,cfl=cfl*.6,order=0.0,verbose=verbose,every=500)
    s.run(n,cfl=cfl,verbose=verbose,every=500,tol=tol); s.jet=(yc<Re).sum()
    return s
def transfer(s,ni,nj,L,H,Re,frac,kx):
    """solution of s interpolated to another grid, as a starting guess (grid sequencing)"""
    from scipy.interpolate import RegularGridInterpolator as RGI
    xc,yc=s.fields()[:2]; X,Y=grid(ni,nj,L,H,Re,frac,kx); a=.5*(X[1:,0]+X[:-1,0]); b=.5*(Y[0,1:]+Y[0,:-1]); A,Bb=np.meshgrid(np.clip(a,xc[0,0],xc[-1,0]),np.clip(b,yc[0,0],yc[0,-1]),indexing='ij')
    return np.stack([RGI((xc[:,0],yc[0]),s.W[2:-2,2:-2,k])((A,Bb)) for k in range(4)],-1)
def jet_fraction(s):
    """jet mass fraction from total enthalpy (constant in each stream of a steady inviscid flow), and the value of it at half jet volume"""
    xc,yc,r,u,v,p,T,M=s.fields(); f=p/r; H=s.gas.e_of_f(f)+f+.5*(u*u+v*v); Y=(H-H[0,-1])/(H[0,0]-H[0,-1])
    rj=np.median(r[0,yc[0]<yc[0][np.argmax(Y[0]<.5)]]); pj=np.median(p[0,yc[0]<yc[0][np.argmax(Y[0]<.5)]]); pa=p[0,-1]; k=r[0,-1]/(rj*(pa/pj)**.83)
    return Y,1/(1+k)
def boundary(s):
    """slip line: outermost radius where the jet fills half the volume"""
    Y,t=jet_fraction(s); xc,yc=s.fields()[:2]; out=[]
    for i in range(Y.shape[0]):
        k=np.where(Y[i]>=t)[0]; k=k[-1] if len(k) else 0; k=min(k,Y.shape[1]-2); a,b=Y[i,k],Y[i,k+1]
        out.append(yc[i,k]+(yc[i,k+1]-yc[i,k])*np.clip((a-t)/(a-b+1e-30),0,1))
    return xc[:,0],np.array(out)
def clean(s):
    """T and Mach with the numerically mixed cells beside the slip line and in the thin turbine-exhaust layer, replaced by the outermost pure core cell of the same station"""
    f=s.fields(); T,M=f[6].copy(),f[7].copy(); Y,_=jet_fraction(s); g=s.gas; H=lambda j:(lambda w:g.e_of_f(w[3]/w[0])+w[3]/w[0]+.5*(w[1]**2+w[2]**2))(s.W[2,j]); Hj,Ha=H(2),H(-3); tol=.015*abs(Hj/(Hj-Ha))
    for i in range(Y.shape[0]):
        ok=np.concatenate([[0],(np.abs(Y[i]-1)<tol).astype(int),[0]]); d=np.diff(ok); a,b=np.where(d==1)[0],np.where(d==-1)[0]
        k=b[np.argmax(b-a)]-1 if len(a) else 0             # outer end of the longest run of cells whose total enthalpy is the core's within 1.5 %
        T[i,k+1:]=T[i,k]; M[i,k+1:]=M[i,k]
    return np.minimum(T,getattr(s.gas,'T0',1e9)),M      # steady adiabatic flow cannot exceed the chamber temperature
def axis_shocks(s):
    """axial positions of compressions on the axis (local maxima of dln p/dx) and centreline p maxima"""
    xc,yc,r,u,v,p,T,M=s.fields(); x=xc[:,0]; q=np.log(p[:,1]); g=np.gradient(q,x); i=np.where((g[1:-1]>g[:-2])&(g[1:-1]>=g[2:])&(g[1:-1]>0.3*g.max()))[0]+1
    return x[i]
