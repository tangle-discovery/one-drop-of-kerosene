"""Gas-side contour for the flow solvers, from spec.contour(). Throat arc radii 1.5 Rt upstream and 0.382 Rt downstream are assumed (usual bell proportions; none found for the F-1)."""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..'))
import spec
from scipy.interpolate import CubicSpline, PchipInterpolator
RU=1.5; RD=0.382
def wall(rd=RD,ru=RU,lam=1e-5):
    """returns r(x), dr/dx(x), (x_injector,x_exit), [] with x=-z positive downstream.
    spec.contour() (the wall of NASA's 1993 CFD mesh, NTRS 19950017010) is smoothed to remove its digitising steps, which would launch false waves; the throat gets
    circular arcs; the step at the exhaust slot is bridged by a ramp, because run_all.Film already puts the turbine exhaust there."""
    z,r=spec.contour(600); x=-np.asarray(z,float); r=np.asarray(r,float); rt=spec.r_eps(1); I=spec.IN; x1=x[-1]
    k=(x>-35*I)&(x<135*I)&~((x>86*I)&(x<101*I))&((x<-9*I)|(x>5.5*I))
    from scipy.interpolate import make_smoothing_spline
    xa,xb=-.25*rt,.5*rd*rt; X1=np.concatenate([np.linspace(xa,0,8),np.linspace(0,xb,8)[1:]]); Rr=np.where(X1<0,ru,rd)*rt; r1=rt+Rr-np.sqrt(Rr**2-X1**2)
    u=np.concatenate([[x[0]],x[k],X1,[x1]]); w=np.concatenate([[r[0]],r[k],r1,[r[-1]]]); W=np.concatenate([[1.],np.full(k.sum(),1.),np.full(len(X1),2000.),[3000.]]); o=np.argsort(u)
    f=make_smoothing_spline(u[o],w[o],w=W[o],lam=lam); s=np.linspace(-.1,.1,2001); r0=float(f(s).min()); xm=s[np.argmin(f(s))]      # minimum exactly at x=0, r=Rt
    F=lambda y:f(y+xm*np.exp(-(y/.3)**2))+(rt-r0)*np.exp(-(y/.3)**2); X=np.linspace(x[0],x1,2500); q=CubicSpline(X,F(X)); return q,q.derivative(),(x[0],x1),[]
if __name__=='__main__':
    q,dq,(a,b),_=wall(); z,r=spec.contour(); X=np.linspace(a,b,1000); d=q(X)-np.interp(X,-z,r); print('largest change from spec.contour(): %.1f mm at x=%.2f m'%(1e3*np.abs(d).max(),X[np.abs(d).argmax()]))
    for v in np.linspace(a,b,28): print(f'{v:7.3f} r={q(v):.4f} slope={np.degrees(np.arctan(dq(v))):6.2f}')
