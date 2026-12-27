"""LOX/RP-1 equilibrium for the F-1 thrust chamber. Minimises Gibbs energy with Cantera on NASA CEA (nasa9) data.
Inputs: spec.py (published pc_stag 982 psia, TC mixture ratio 2.40) and thermo_cho.inp (NASA CEA subset).
Writes combustion.json and gas_table.npz (the equilibrium isentrope the flow solvers use)."""
import os, sys, json
import numpy as np, cantera as ct
from scipy.optimize import brentq
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..'))
import spec
RU=ct.gas_constant; G0=9.80665; FT=0.3048
fl=lambda s: float(s.replace('D','E').replace(' ','')) if s.strip() else 0.0
def load(fn=os.path.join(HERE,'thermo_cho.inp')):
    L=[l for l in open(fn).read().split('\n') if not l.startswith('!')]; i=0; gas={}; reac={}
    while i<len(L) and L[i].strip():
        name=L[i][:18].split()[0]; h=L[i+1]; k=int(h[:2]); comp={}
        for j in range(5):
            f=h[10+8*j:18+8*j]
            if f[:2].strip(): comp[f[:2].strip().title()]=float(f[2:])
        W=float(h[52:65]); Hf=float(h[65:80])
        if k==0: reac[name]=(comp,W,Hf); i+=3; continue
        co=[1e5,k]                        # ref pressure 1 bar, zones
        for z in range(k):
            a=L[i+2+3*z]; b=L[i+3+3*z]; c=L[i+4+3*z]
            A=[fl(b[16*m:16*m+16]) for m in range(5)]+[fl(c[0:16]),fl(c[16:32]),fl(c[48:64]),fl(c[64:80])]
            co.append((float(a[:11]),float(a[11:21]),A))
        gas[name]=(comp,W,co); i+=2+3*k
    return gas,reac
GAS,REAC=load()
def solution(names):
    import yaml
    sp=[]
    for n in names:
        comp,W,co=GAS[n]; z=co[2:]
        sp.append(dict(name=n.split(',')[0],composition={k:v for k,v in comp.items()},
          thermo=dict(model='NASA9',**{'reference-pressure':1e5,'temperature-ranges':[z[0][0]]+[q[1] for q in z],'data':[q[2] for q in z]})))
    y=dict(units=dict(quantity='mol'),phases=[dict(name='g',thermo='ideal-gas',elements=['C','H','O'],species='all')],species=sp)
    return ct.Solution(yaml=yaml.dump(y))
CHO=['CO','CO2','H2O','H2','OH','H','O','O2','HO2','H2O2','HCO','COOH','CH4','HCHO,formaldehy']
def feed(OF):
    """elemental mole string and enthalpy J/kg of the propellants (RP-1 at 298.15 K, LOX at 90.17 K)."""
    c,W,H=REAC['RP-1']; o,Wo,Ho=REAC['O2(L)']; mf=1/(1+OF); mo=1-mf
    return dict(C=mf/W, H=1.95*mf/W, O=2*mo/Wo), (mf*H/W+mo*Ho/Wo)*1000
def chamber(OF,p,dh=0.0):
    g=solution(CHO); e,h=feed(OF)
    x={'CO':e['C'],'H2':e['H']/2,'O2':(e['O']-e['C'])/2}
    g.TPX=3500,p,x; g.equilibrate('TP'); g.HP=h+dh,p; g.equilibrate('HP',rtol=1e-10)
    return g
def isentrope(g0,p,mode):
    """arrays of (T,rho,h,M,a) along the isentrope from g0; mode 'shifting' or 'frozen'."""
    s,Y0=g0.s,g0.Y.copy(); g=solution(CHO); g.TPY=g0.T,g0.P,Y0; out=[]
    for q in p:
        if mode=='shifting' and g.T>1100: g.SP=s,q; g.equilibrate('SP',rtol=1e-10)
        else: g.SP=s,q                    # composition frozen below 1100 K (table tail; kinetics stopped long before)
        out.append((g.T,g.density,g.h,g.mean_molecular_weight))
    A=np.array(out).T; lp=np.log(p); lr=np.log(A[1])
    a2=np.gradient(p,lr)/A[1]; gs=a2*A[1]/p
    return dict(p=np.array(p),T=A[0],rho=A[1],h=A[2],M=A[3],a=np.sqrt(a2),gs=gs)
def performance(t,h0,eps):
    """1-D: throat by max mass flux; exit by area ratio. returns dict."""
    from scipy.interpolate import CubicSpline
    lp=np.log(t['p'])[::-1]; V=np.sqrt(np.maximum(2*(h0-t['h']),0)); G=(t['rho']*V)[::-1]
    f=CubicSpline(lp,G); r=f.derivative().roots(extrapolate=False); r=r[np.argmax(f(r))]; Gt=float(f(r))
    I=lambda k,x: float(CubicSpline(lp,t[k][::-1])(x)); p0=t['p'][0]
    xe=brentq(lambda x:f(x)-Gt/eps,lp[2],r); pe=np.exp(xe); Ve=np.sqrt(2*(h0-I('h',xe)))
    cs=p0/Gt; iv=(Ve+pe*eps/Gt)
    return dict(p_throat=float(np.exp(r)),T_throat=I('T',r),cstar=cs,p_exit=float(pe),T_exit=I('T',xe),V_exit=Ve,M_exit=Ve/I('a',xe),
                isp_vac=iv/G0,cf_vac=iv/cs,gs_throat=I('gs',r))
def main(write=True):
    p0=spec.v('pc_stag')*spec.PSI; OF=spec.v('mr_tc'); g=chamber(OF,p0)
    p=np.concatenate([p0*np.exp(-np.linspace(0,1.2,121)), p0*np.exp(-np.linspace(1.2,18,421)[1:])])
    R={}; tab={}
    for m in ('shifting','frozen'):
        t=isentrope(g,p,m); r=performance(t,g.h,spec.v('eps_exit')); R[m]=r; tab[m]=t
        pa=14.696*spec.PSI; r['isp_sl']=r['isp_vac']-pa*spec.v('eps_exit')/(p0/r['cstar'])/G0
    F=lambda T:T*1.8-459.67
    mdot=(spec.v('mdot_fuel_tc')+spec.v('mdot_lox_tc'))*spec.LBM; At=spec.v('area_throat')*spec.IN**2
    cs_hand=p0*At/mdot
    out=dict(inputs=dict(pc_stag_Pa=p0,OF=OF,fuel='RP-1 CH1.95, Hf -24717.7 J/mol at 298.15 K (NASA CEA thermo.inp, Mehta AIAA 95-2962)',lox='O2(L) -12979 J/mol at 90.17 K (NASA CEA)'),
      chamber=dict(T_K=g.T,T_F=F(g.T),M=g.mean_molecular_weight,cp_frozen=g.cp_mass,gamma_frozen=g.cp/g.cv,gamma_s=float(tab['shifting']['gs'][1]),
                   X={k:round(v,5) for k,v in g.mole_fraction_dict().items() if v>1e-4}),
      shifting=R['shifting'],frozen=R['frozen'],
      published=dict(T_chamber_F=5970,T_throat_F=5328,T_exit_F=1922,cstar_fts=5451,p_exit_psia=9.6,isp_sl_engine=265.3),
      cstar_from_published_flow_fts=cs_hand/FT,eta_cstar_shifting=5451*FT/R['shifting']['cstar'],eta_cstar_frozen=5451*FT/R['frozen']['cstar'])
    for m in ('shifting','frozen'):
        r=R[m]; r.update(T_throat_F=F(r['T_throat']),T_exit_F=F(r['T_exit']),cstar_fts=r['cstar']/FT,p_exit_psia=r['p_exit']/spec.PSI)
    # constant-gamma gas implied by the three published temperatures
    Tc,Tt,Te=[(x+459.67)/1.8 for x in (5970,5328,1922)]
    gt=2*Tc/Tt-1; M2=lambda y:2/(y-1)*(Tc/Te-1)
    ar=lambda y:(2/(y+1)*(1+(y-1)/2*M2(y)))**((y+1)/2/(y-1))/np.sqrt(M2(y))
    out['implied']=dict(gamma_from_throat_T=gt,gamma_from_exit_T_at_eps16=brentq(lambda y:ar(y)-16,1.1,1.4))
    if write:
        json.dump(out,open(os.path.join(HERE,'combustion.json'),'w'),indent=1)
        np.savez(os.path.join(HERE,'gas_table.npz'),h0=g.h,**{f'{m}_{k}':v for m in tab for k,v in tab[m].items()})
    return out
if __name__=='__main__': print(json.dumps(main(),indent=1))
