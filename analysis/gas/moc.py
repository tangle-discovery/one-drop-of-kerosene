"""Axisymmetric method of characteristics (isentropic, irrotational), inverse marching.
Independent of euler2d.py: other equations (compatibility relations), other grid, other start (Sauer's transonic series at the throat).
Along C-: d(theta+nu)=+sin(mu)sin(theta)ds/r ; along C+: d(theta-nu)=-sin(mu)sin(theta)ds/r. nu=int sqrt(M^2-1)dV/V from the gas table.
Cannot represent shocks; weak compressions from the wall are smeared isentropically."""
import numpy as np
from scipy.interpolate import CubicSpline
class Tab:
    def __init__(s,gas):
        i=gas.q1d()[2]; lp=np.linspace(np.log(gas.p[3]),np.log(gas.q1d()[1]),6000)[::-1]
        rho=np.exp(np.interp(lp,gas.lp,np.log(gas.rho))); h=np.interp(lp,gas.lp,gas.h); V=np.sqrt(2*(gas.h0-h)); a=gas.a(np.exp(lp),rho)
        a[0]=V[0]; M=np.maximum(V/a,1.0); g=np.sqrt(M*M-1)/V; nu=np.concatenate([[0],np.cumsum(.5*(g[1:]+g[:-1])*np.diff(V))])
        s.nu,s.M,s.V,s.lp,s.lr=nu,M,V,lp,np.log(rho)
    def g(s,k,nu): return np.interp(nu,s.nu,getattr(s,k))
def march(gas,r,dr,x1,nj=80,Rc=1.5,cfl=0.8,keep=60):
    t=Tab(gas); rt=float(r(0.)); eta=np.linspace(0,1,nj+1)
    Gs,pt,_=gas.q1d(); a_s=t.V[0]; j=np.argmin(np.abs(gas.p-pt)); ln=lambda q:np.log(q)
    # fundamental derivative at the sonic point plays the role of (gamma+1)/2
    lr=np.log(gas.rho); a=gas.a(gas.p,gas.rho); k=slice(max(j-25,0),j+26); Gam=1+np.polyfit(lr[k],np.log(a[k]),1)[0]; g1=2*Gam
    al=np.sqrt(2/(g1*Rc))/rt; eps=g1*al*rt**2/8
    R0=eta*rt; X0=1.12*eps*(1-eta**2)                                        # start line, geometric x (throat plane x=0)
    xs=X0-eps; du=al*xs+g1*al**2*R0**2/4; v=g1*al**2*xs*R0/2+g1**2*al**3*R0**3/16
    V=a_s*np.hypot(1+du,v); th=np.arctan2(v,1+du); th[0]=0; th[-1]=0; nu=np.interp(V,t.V,t.nu); nu=np.maximum(nu,1e-4)
    out=dict(x=[0.],pw=[np.exp(t.g('lp',nu[-1]))],r=[rt]); fld=[]
    rho=np.exp(t.g('lr',nu)); p=np.exp(t.g('lp',nu)); V=t.g('V',nu)
    def integ(R,X,rho,V,th,p):
        # fluxes through the slanted line: normal area = (dr,-dx)
        f=lambda q:np.trapezoid(q,R)*2*np.pi; dX=np.gradient(X,R) if len(R)>2 else 0; u=V*np.cos(th); w=V*np.sin(th); qn=u-w*dX
        return f(rho*qn*R),f((rho*qn*u+p)*R)
    mdot,F0=integ(R0,X0,rho,V,th,p); F=F0; X,R=X0,R0; xw=0.
    while xw<x1-1e-9:
        M=t.g('M',nu); mu=np.arcsin(1/M); A=np.diff(R)
        tp=np.tan(np.clip(th+mu,-1.45,1.45)); tm=np.tan(np.clip(th-mu,-1.45,1.45)); 
        lim=np.maximum(np.abs(tp),np.abs(tm)); d=cfl*min((A/np.maximum(lim[1:],lim[:-1])).min(),0.02*rt+0.02*xw)
        xn=min(xw+d,x1); Rn=eta*float(r(xn)); s=max(0.,1-xn/(6*rt)); X0n=xn+1.12*eps*(1-eta**2)*s**1  # slant fades out by 6 rt
        if np.any(X0n[:-1]-np.interp(Rn[:-1],R,X)<0.2*d): X0n=np.maximum(X0n,np.interp(Rn,R,X)+0.2*d); X0n[-1]=xn
        ct,cn,cX=[CubicSpline(R,q,bc_type='natural') if False else (lambda y,q=q:np.interp(y,R,q)) for q in (th,nu,X)]
        # local quadratic interpolation (second order)
        def quad(y,q):
            i=np.clip(np.searchsorted(R,y),1,nj-1); a,b,c=R[i-1],R[i],R[i+1]
            return q[i-1]*(y-b)*(y-c)/((a-b)*(a-c))+q[i]*(y-a)*(y-c)/((b-a)*(b-c))+q[i+1]*(y-a)*(y-b)/((c-a)*(c-b))
        thn,nun=np.interp(Rn,R,th),np.interp(Rn,R,nu); yp=Rn-d*.5; ym=Rn+d*.5
        thp=nup=thm=num=None
        for it in range(4):
            mun=np.arcsin(1/t.g('M',nun))
            for q in range(3):
                yp_=np.clip(yp,0,R[-1]); ym_=np.clip(ym,0,R[-1]); a1,b1=quad(yp_,th),quad(yp_,nu); a2,b2=quad(ym_,th),quad(ym_,nu)
                m1=np.arcsin(1/t.g('M',np.maximum(b1,1e-6))); m2=np.arcsin(1/t.g('M',np.maximum(b2,1e-6)))
                sp=.5*(np.tan(a1+m1)+np.tan(thn+mun)); sm=.5*(np.tan(a2-m2)+np.tan(thn-mun))
                yp=Rn-(X0n-quad(yp_,X))*sp; ym=Rn-(X0n-quad(ym_,X))*sm
            yp_=np.clip(yp,0,R[-1]); ym_=np.clip(ym,0,R[-1])
            sr=lambda T,y,q0: np.where(y>1e-9,np.sin(T)/np.maximum(y,1e-9),q0)
            ax=th[1]/R[1]; axn=thn[1]/Rn[1]
            Sn=np.sin(mun)*sr(thn,Rn,axn); S1=np.sin(m1)*sr(a1,yp_,ax); S2=np.sin(m2)*sr(a2,ym_,ax)
            d1=np.hypot(X0n-quad(yp_,X),Rn-yp_); d2=np.hypot(X0n-quad(ym_,X),Rn-ym_)
            Kp=a1-b1-.5*(S1+Sn)*d1; Km=a2+b2+.5*(S2+Sn)*d2
            tn=.5*(Kp+Km); nn=.5*(Km-Kp)
            tn[0]=0; nn[0]=Km[0]                                  # axis: only the C- arrives
            tw=float(np.arctan(dr(xn))); tn[-1]=tw; nn[-1]=tw-Kp[-1]   # wall: only the C+ arrives
            thn,nun=tn,np.maximum(nn,1e-6)
        pw=float(np.exp(t.g('lp',nun[-1]))); F+=np.pi*(Rn[-1]**2-R[-1]**2)*.5*(pw+out['pw'][-1])
        out['x'].append(xn); out['pw'].append(pw); out['r'].append(Rn[-1]); th,nu,X,R,xw=thn,nun,X0n,Rn,xn
        if len(out['x'])%4==0 or xn>=x1-1e-9: fld.append((X,R,t.g('M',nu),np.exp(t.g('lp',nu)),th))
    rho=np.exp(t.g('lr',nu)); p=np.exp(t.g('lp',nu)); V=t.g('V',nu); me,Fe=integ(R,X,rho,V,th,p)
    out={k:np.array(v) for k,v in out.items()}; out.update(mdot=mdot,mdot_exit=me,F_wall=F,F_exit=Fe,Cd=mdot/(Gs*np.pi*rt**2),fld=fld,p_exit=p,M_exit=t.g('M',nu),R=R,th=th); return out
if __name__=='__main__':
    import geom,spec,time; from gasmodel import Gas
    g=Gas(); r,dr,(x0,x1),_=geom.wall()
    for nj in (30,60,120):
        t0=time.time(); o=march(g,r,dr,x1,nj); print(nj,len(o['x']),'Fvac wall',o['F_wall']/spec.LBF,'exit',o['F_exit']/spec.LBF,'Cd',o['Cd'],o['mdot_exit']/o['mdot'],'pe wall psia',o['pw'][-1]/spec.PSI,'axis',o['p_exit'][0]/spec.PSI,round(time.time()-t0,1),flush=True)
