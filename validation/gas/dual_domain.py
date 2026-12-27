"""Where can a steady shock reflection be regular, Mach, or either? The two classical limits for a perfect gas.
Detachment: the reflected shock can no longer turn the flow back parallel (theta1 > theta_max at M2). Regular reflection is impossible above it.
von Neumann (mechanical equilibrium): the pressure behind the regular pair equals that behind one normal shock at M1. Mach reflection is impossible below it.
Between them both are allowed: the dual-solution domain. These limits are for plane flow; at the axis of a round jet they are only a local guide."""
import numpy as np
from scipy.optimize import brentq
def theta(M,b,g): return np.arctan(2/np.tan(b)*(M*M*np.sin(b)**2-1)/(M*M*(g+np.cos(2*b))+2))
def p2(M,b,g): return 1+2*g/(g+1)*((M*np.sin(b))**2-1)
def M2(M,b,g):
    n=(M*np.sin(b))**2; return np.sqrt((1+(g-1)/2*n)/(g*n-(g-1)/2))/np.sin(b-theta(M,b,g))
def bmax(M,g): return np.arcsin(np.sqrt(((g+1)/4*M*M-1+np.sqrt((g+1)*(1+(g-1)/2*M*M+(g+1)/16*M**4)))/(g*M*M)))
def weak(M,t,g):
    a,b=np.arcsin(1/M),bmax(M,g); return brentq(lambda q:theta(M,q,g)-t,a+1e-10,b)
def detachment(M,g=1.4):
    f=lambda b:theta(M2(M,b,g),bmax(M2(M,b,g),g),g)-theta(M,b,g); b=np.linspace(np.arcsin(1/M)+1e-3,bmax(M,g)-1e-3,4000)
    for a,c in zip(b[:-1],b[1:]):
        if M2(M,c,g)<=1.0001 or f(c)<0: return np.degrees(brentq(f,a,c)) if M2(M,c,g)>1.0001 else np.degrees(a)
def von_neumann(M,g=1.4):
    """returns the angle, or None where the criterion does not exist (weak-shock range, M below about 2.2 for gamma 1.4)"""
    bd=np.radians(detachment(M,g))
    def f(b): t=theta(M,b,g); m=M2(M,b,g); return p2(M,b,g)*p2(m,weak(m,t,g),g)-p2(M,np.pi/2,g)
    lo=np.arcsin(1/M)+1e-3; return np.degrees(brentq(f,lo,bd-1e-6)) if f(lo)*f(bd-1e-6)<0 else None
if __name__=='__main__':
    # check on the numbers usually quoted for gamma 1.4: about 39.3 and 30.9 degrees at M=5 (Ivanov, Ben-Dor and others)
    for M in (2.5,3,4,4.5,4.96,5,6,7,8): print(M,'von Neumann',von_neumann(M),'detachment',detachment(M))
