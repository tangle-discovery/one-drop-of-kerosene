"""Shared inputs for the three structural routes (hand, CalculiX, FEniCSx). Materials with sources."""
import os, sys, math, json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); sys.path[:0]=[ROOT,ROOT+'/analysis/thermal']
F2K=lambda f:(f-32)/1.8+273.15; KSI=6.894757e6; T0=294.3
# Inconel X-750, Special Metals SMC-067: Table 5 static E, Table 3 mean expansion from 70 F and k, Table 8 strength (equalized + aged)
X=dict(T=[F2K(t) for t in (80,500,1000,1200,1350,1500)],E=[31.0e3*KSI,28.7e3*KSI,25.0e3*KSI,23.0e3*KSI,21.0e3*KSI,18.5e3*KSI],nu=.29,
 Ta=[F2K(t) for t in (70,200,400,600,800,1000,1200,1400,1600)],a=[6.9e-6*1.8,7.0e-6*1.8,7.2e-6*1.8,7.5e-6*1.8,7.8e-6*1.8,8.1e-6*1.8,8.4e-6*1.8,8.8e-6*1.8,9.3e-6*1.8],
 k=[x*.144228 for x in (83,89,98,109,120,131,143,154,164)],
 Ty=[F2K(t) for t in (70,600,800,1000,1100,1200,1350,1500)],sy=[x*KSI for x in (126,116.5,114,115,112,110,98.3,64.7)],su=[x*KSI for x in (184,169,166,163.5,159,143,107,65.4)],RA=[.415,.35,.39,.25,.13,.078,.10,.195])
# Rene 41 = Haynes R-41 brochure H-3056C (2019): 1400 F age tensile table, E, mean expansion, density
R41=dict(rho=8250.,T=[F2K(t) for t in (80,300,500,700,900,1000,1100,1200,1400)],E=[x*1e9 for x in (218,213,204,198,190,188,182,179,171)],nu=.32,
 Ta=[F2K(t) for t in (70,1000,1200,1400)],a=[13.0e-6,13.5e-6,14.0e-6,14.8e-6],Ty=[F2K(t) for t in (70,400,800,1000,1200,1400,1500)],sy=[x*1e6 for x in (1064,974,978,964,954,869,774)],su=[x*1e6 for x in (1416,1367,1252,1259,1353,1040,883)])
# Alloy 713C: density NASA TN (19690016814); strength of cast bar ASSUMED (about 100 ksi yield, 125 ksi UTS near 1400 F, usual handbook values)
A713=dict(rho=7910.,E=172e9,nu=.30,sy=690e6,su=862e6)
ip=np.interp
def tube_load():
    """Throat tube state from the calibrated march (down tube, highest coolant pressure) and gas static pressure at M=1."""
    import regen as R; from spec import v,PSI
    s=json.load(open(ROOT+'/analysis/thermal/results.json'))['soot_multiplier']; m=R.march(soot=s); i=int(np.argmin(abs(m['z']))); a=m['down']; t=m['opt']['t']; ro=float(a['w'][i]/2)
    g=1.222; pg=v('pc_stag')*PSI*(2/(g+1))**(g/(g-1))
    return dict(ro=ro,ri=ro-t,t=t,U=float(1/(1/a['hg'][i]+a['Rs'][i])),hg=float(a['hg'][i]),Taw=float(a['Taw'][i]),Tb=float(a['T'][i]),hc=float(a['hc'][i]),pc=float(a['p'][i]),pg=pg)
# turbine first rotor: SP-8110 Table IV (pitch dia 34.90 in, H 1.862/2.484 in, 119 blades, 1.50 in axial width)
IN=.0254; OMEGA=5492*2*math.pi/60; RP=34.90/2*IN; H=(1.862+2.484)/2*IN; RT=RP-H/2; NB=119; BW=1.5*IN
# disc profile ASSUMED from the proportions of SP-8110 figure 4 (cut-away drawing): radius [m], axial thickness [m]
RIM=RT-0.85*IN                                 # live rim under the fir-tree slots; root length read off SP-8110 fig 21 (+/-0.1 in)
PROF=[(3.6*IN,2.2*IN),(6.0*IN,2.2*IN),(8.0*IN,1.25*IN),(13.4*IN,1.0*IN),(14.6*IN,1.55*IN),(RIM,1.55*IN)]
def hdisc(r): return np.interp(r,[p[0] for p in PROF],[p[1] for p in PROF])
def Tdisc(r):   # metal temperature ASSUMED: bore 500 K (fuel-cooled bearing side), rim 890 K (mean of 1453 F inlet and 1138 F exit less 100 K), quadratic
    x=(np.asarray(r)-PROF[0][0])/(RIM-PROF[0][0]); return 500+390*np.clip(x,0,1)**2
def blade_section(n=2001):
    """Impulse crescent, ASSUMED: axial width 1.5 in (published), 62 deg metal angles, max thickness 9 mm. returns outline, A, centroid, I about axial axis, y extremes"""
    c=BW; b=math.radians(62); R1=c/2/math.sin(b); d1=R1*(1-math.cos(b)); d2=d1+9e-3; R2=(c*c/4+d2*d2)/2/d2
    x=np.linspace(-c/2,c/2,n); y1=np.sqrt(R1*R1-x*x)-(R1-d1); y2=np.sqrt(np.maximum(R2*R2-x*x,0))-(R2-d2)
    y2=y2+5e-4                                  # blunt 0.5 mm leading and trailing edges
    dx=x[1]-x[0]; tz=np.trapezoid; A=tz(y2-y1,x); yc=tz((y2**2-y1**2)/2,x)/A; I=tz((y2**3-y1**3)/3,x)-A*yc**2
    return dict(x=x,y1=y1,y2=y2,A=A,yc=yc,I=I,ytop=y2.max()-yc,ybot=yc-0.0,R1=R1,R2=R2,d1=d1,d2=d2)
def blade_loads():
    s=blade_section(); m_air=A713['rho']*s['A']*H
    msh=.25*m_air      # tip shroud ASSUMED 25 % of airfoil mass
    mroot=.90*m_air    # platform + fir-tree ASSUMED 90 % of airfoil mass (fig 21 proportions)
    P=53146*745.69987; F=.65*P/OMEGA/RP/NB      # first row share of the work ASSUMED 65 % (velocity-compounded pair)
    Fsh=msh*OMEGA**2*(RT+H); Fair=m_air*OMEGA**2*RP; Froot=mroot*OMEGA**2*(RT-.3*IN)
    return dict(sec=s,m_air=m_air,m_sh=msh,m_root=mroot,F_tan=F,F_sh=Fsh,F_air=Fair,F_root=Froot,pull=Fsh+Fair,rim=Fsh+Fair+Froot)
if __name__=='__main__':
    print(tube_load()); b=blade_loads(); print({k:v for k,v in b.items() if k!='sec'}, {k:b['sec'][k] for k in('A','I','yc','ytop','d1','d2')}); print('rim',RIM,'tip speed',OMEGA*(RT+H),'rim pressure MPa',b['rim']*NB/(2*math.pi*RIM*hdisc(RIM))/1e6)
