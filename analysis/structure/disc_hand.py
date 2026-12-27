"""Disc by hand: closed form for a uniform rotating ring disc, then the classical variable-thickness plane-stress equation marched in 1-D (two starts, superposed)."""
import numpy as np, common as C
def uniform(h=None):
    M=C.R41; a,b=C.PROF[0][0],C.RIM; nu=M['nu']; p=C.blade_loads()['rim']*C.NB/(2*np.pi*b*C.hdisc(b)); w=C.OMEGA
    s=M['rho']*w*w/4*((3+nu)*b*b+(1-nu)*a*a); return dict(bore_hoop=(s+2*p*b*b/(b*b-a*a))/1e6)
def march(n=4000,thermal=True,nb=119):
    M=C.R41; nu=M['nu']; a,b=C.PROF[0][0],C.RIM; r=np.linspace(a,b,n); h=C.hdisc(r); T=C.Tdisc(r) if thermal else np.full(n,600.); E=np.interp(T,M['T'],M['E']); th=np.interp(T,M['Ta'],M['a'])*(T-C.T0); rw=M['rho']*C.OMEGA**2
    def go(u0,on):   # state: u, F=h r sr
        f=lambda x,y:(lambda hx,Ex,tx:(lambda sr:(lambda er:(er,(Ex*(y[0]/x-tx*on)+nu*sr)*hx-on*rw*x*x*hx))((sr*(1-nu*nu)/Ex)-nu*y[0]/x+(1+nu)*tx*on))(y[1]/hx/x))(np.interp(x,r,h),np.interp(x,r,E),np.interp(x,r,th))
        y=np.array([u0,0.]); Y=[y]; d=r[1]-r[0]
        for x in r[:-1]:
            k1=np.array(f(x,y));k2=np.array(f(x+d/2,y+d/2*k1));k3=np.array(f(x+d/2,y+d/2*k2));k4=np.array(f(x+d,y+d*k3)); y=y+d/6*(k1+2*k2+2*k3+k4); Y.append(y)
        return np.array(Y)
    A=go(0.,1.);B=go(1e-3,0.); target=C.blade_loads()['rim']*nb/(2*np.pi); c=(target-A[-1,1])/B[-1,1]; Y=A+c*B; sr=Y[:,1]/h/r; st=E*(Y[:,0]/r-th)+nu*sr
    i=np.argmin(abs(r-8*C.IN)); return dict(bore_hoop=st[0]/1e6,web_radial=sr[i]/1e6,web_hoop=st[i]/1e6,rim_hoop=st[-1]/1e6,avg_hoop=np.trapezoid(st*h,r)/np.trapezoid(h,r)/1e6,rim_growth_mm=Y[-1,0]*1e3)
if __name__=='__main__': print(uniform()); print(march(1000)); print('no gradient',march(1000,False)); print('109',march(1000,nb=109))
