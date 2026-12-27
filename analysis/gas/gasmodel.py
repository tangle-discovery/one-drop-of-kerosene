"""Gas model for the flow solvers: p/rho = f(e) tabulated along the CEA equilibrium isentrope.
For this family of EOS the isentrope obeys de = f(e) dln(rho), so the chamber isentrope is reproduced exactly;
off it (behind shocks) composition is taken as a function of e alone. Sound speed^2 = f(1+f').
Internal energy is shifted so that e=0 at the cold end of the table."""
import os, numpy as np
from scipy.interpolate import PchipInterpolator
HERE=os.path.dirname(os.path.abspath(__file__))
class Gas:
    def __init__(s,mode='shifting',n=6000,stretch=1.,gamma=None,R=287.05,T0=None,p0=None):
        s.mode=mode
        if gamma is None:
            d=np.load(os.path.join(HERE,'gas_table.npz')); g=lambda k:d[f'{mode}_{k}']
            s.p0=g('p')[0]; keep=g('T')>30
            e=g('h')-g('p')/g('rho'); f=g('p')/g('rho'); T=g('T'); M=g('M')
            e,f,T,M,p,rho,h=[x[keep][::-1] for x in (e,f,T,M,g('p'),g('rho'),g('h'))]
            s.eshift=e[0]; e=e-e[0]
            slope=(f[-1]-f[-6])/(e[-1]-e[-6]); de=(0.25+stretch-1)*e[-1]      # extend above chamber (recompression never exceeds it much)
            E=np.append(e,e[-1]+de); F=np.append(f,f[-1]+slope*de)
            Tx=np.append(T,T[-1]+de*(T[-1]-T[-6])/(e[-1]-e[-6])); Mx=np.append(M,M[-1])
            s.f_=PchipInterpolator(E,F); s.T_=PchipInterpolator(E,Tx); s.emax=E[-1]
            s.p,s.rho,s.h=p,rho,h-s.eshift; s.h0=s.h[-1]; s.rho0=rho[-1]; s.T0=T[-1]
        else:
            cv=R/(gamma-1); s.p0=p0; s.T0=T0; s.emax=1.3*cv*T0*stretch; s.eshift=0.
            s.f_=lambda e:(gamma-1)*np.asarray(e,float); s.T_=lambda e:np.asarray(e,float)/cv
            s.p=p0*np.exp(-np.linspace(18,0,700)); s.rho=p0/(R*T0)*(s.p/p0)**(1/gamma); s.h=gamma/(gamma-1)*s.p/s.rho
            s.h0=s.h[-1]; s.rho0=s.rho[-1]
        s.de=s.emax/(n-1); eg=np.arange(n)*s.de
        s.ftab=np.asarray(s.f_(eg),float); s.fptab=np.gradient(s.ftab,s.de); s.Ttab=np.asarray(s.T_(eg),float)
        from scipy.ndimage import uniform_filter1d
        s.fptab=uniform_filter1d(s.fptab,9,mode='nearest')
        s.f0=s.ftab[0]; fg=np.linspace(s.ftab[0],s.ftab[-1],2*n); s.df=fg[1]-fg[0]; s.ef=np.interp(fg,s.ftab,eg)   # inverse tables, uniform in p/rho
        s.a2=fg*(1+np.interp(s.ef,eg,s.fptab))
        s.lp=np.log(s.p); s.V=np.sqrt(np.maximum(2*(s.h0-s.h),0)); s.G=s.rho*s.V
        s.lpu=np.linspace(s.lp[0],s.lp[-1],4000); s.lrt=np.interp(s.lpu,s.lp,np.log(s.rho)); s.Vt=np.sqrt(np.maximum(2*(s.h0-np.interp(s.lpu,s.lp,s.h)),0))
    def f(s,e): return np.interp(e,np.arange(len(s.ftab))*s.de,s.ftab)
    def e_of_f(s,f): return np.interp(f,s.ftab,np.arange(len(s.ftab))*s.de)
    def a(s,p,rho):
        e=s.e_of_f(p/rho); return np.sqrt(p/rho*(1+np.interp(e,np.arange(len(s.ftab))*s.de,s.fptab)))
    def T(s,p,rho): return np.interp(s.e_of_f(p/rho),np.arange(len(s.ftab))*s.de,s.Ttab)
    def q1d(s):
        """throat mass flux and p at throat; interpolator p(area ratio) supersonic"""
        i=np.argmax(s.G); c=np.polyfit(s.lp[i-3:i+4]-s.lp[i],s.G[i-3:i+4]/s.G[i],2); x=-c[1]/2/c[0]
        Gs=s.G[i]*np.polyval(c,x); return Gs,np.exp(s.lp[i]+x),i
    def p_sup(s,eps):
        Gs,_,i=s.q1d(); return np.exp(np.interp(np.log(1/np.asarray(eps)),np.log(s.G[2:i+1]/Gs),s.lp[2:i+1]))
    def p_sub(s,eps):
        Gs,_,i=s.q1d(); return np.exp(np.interp(-1/np.asarray(eps),-s.G[i:]/Gs,s.lp[i:]))
