"""Hand estimates of what the inviscid nozzle leaves out: wall friction, and what a different throat radius or frozen flow would do (see results.json).
Friction: flat-plate turbulent skin friction (Schultz-Grunow type, reference temperature), run length from the injector, integrated over the wetted wall."""
import json,os,numpy as np
import geom,spec; from gasmodel import Gas
HERE=os.path.dirname(os.path.abspath(__file__))
def friction():
    g=Gas(); r,dr,(x0,x1),_=geom.wall(); x=np.linspace(x0,x1,1500); R=r(x); e=np.maximum((R/R.min())**2,1.000001); i=R.argmin()
    p=np.where(np.arange(len(x))<=i,g.p_sub(e),g.p_sup(e)); q=np.log(p); rho=np.exp(np.interp(q,g.lpu,g.lrt)); V=np.interp(q,g.lpu,g.Vt); T=g.T(p,rho)
    s=np.cumsum(np.hypot(np.gradient(x),np.gradient(R))); Tw=np.interp(x,[x0,0,x1],[800.,797.,1100.])       # wall K: 975 F at the throat published, ends assumed
    Tr=T+.89*(g.T0-T); Ts=.5*(T+Tw)+.22*(Tr-T); rs=rho*T/Ts; mu=8.9e-5*(Ts/3000)**.65                     # combustion gas viscosity, assumed power law
    Re=rs*V*np.maximum(s,.05)/mu; cf=.370/np.log10(Re)**2.584; tau=.5*cf*rs*V**2
    return float(np.trapezoid(tau*2*np.pi*R,x)/spec.LBF),float(Re.max())
if __name__=='__main__': F,Re=friction(); print('friction drag lbf',F,'Re max',Re)
