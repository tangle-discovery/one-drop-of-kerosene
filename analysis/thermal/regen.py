"""F-1 regenerative cooling march. Bartz gas side + carbon layer, Inconel X-750 wall, RP-1 coolant.
Run: python regen.py   (writes results.json, web.json is written by export_web.py)
All SI. z=0 throat, + toward the injector (spec.contour)."""
import os, sys, json, math, functools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0,ROOT)
import spec; from spec import v, IN, PSI, LBM
F2K=lambda f:(f-32)/1.8+273.15
# ---------- Inconel X-750, Special Metals SMC-067 Table 3 (triple heat treated) ----------
_TK=np.array([F2K(t) for t in (70,200,400,600,800,1000,1200,1400,1600)])
_kW=np.array([83,89,98,109,120,131,143,154,164])*0.144228      # Btu.in/hr/ft2/F -> W/mK
def k_x750(T): return np.interp(T,_TK,_kW)
# ---------- RP-1 near 6-12 MPa: NIST IR 6646 (2007) Table 10 mean of the 5 points nearest 9 MPa per isotherm ----------
_Tn=np.array([302.6,354.2,403.1,450.5,503.9,547.8,608.6,648.9])
_rho=np.array([799.3,761.5,732.4,697.8,659.4,619.7,569.1,511.5]); _kf=np.array([.1125,.1037,.0975,.0900,.0832,.0774,.0747,.0699])
_d=np.loadtxt(os.path.join(HERE,'n_dodecane_9MPa_nist.txt'),delimiter='\t',skiprows=1,usecols=(0,8,11))
MU_RATIO=1.145   # RP-1 / n-dodecane viscosity: NIST IR 6646 eq.(1)+8% for on-spec fuel, matches at 313 and 333 K; ASSUMED above 333 K
CP_RATIO=0.91    # RP-1 / n-dodecane cp: ASSUMED (about 2.0 kJ/kg.K at 300 K, the usual handbook RP-1 value)
def rp1(T):
    r=np.interp(T,_Tn,_rho) if T<648.9 else 511.5-1.43*(T-648.9)
    if T<302.6: r=799.3-0.72*(T-302.6)
    k=np.interp(T,_Tn,_kf); return max(r,250.), CP_RATIO*1e3*np.interp(T,_d[:,0],_d[:,1]), MU_RATIO*1e-6*np.interp(T,_d[:,0],_d[:,2]), k
# ---------- combustion gas: Cantera equilibrium, RP-1 = CH1.95 (hf -24.7 kJ/mol C, NASA CEA), LOX -12.98 kJ/mol ----------
@functools.lru_cache(None)
def gas(OF,p):
    import cantera as ct
    g=ct.Solution('gri30.yaml'); nC=1/(12.011+1.95*1.008); nO2=OF/31.998      # kmol per kg fuel
    h=(nC*-24.717e6+nO2*-12.979e6)/(1+OF)                                    # J/kg
    g.TPX=3500,p,f'C:{nC},H:{1.95*nC},O:{2*nO2}'; g.equilibrate('TP'); g.HP=h,p; g.equilibrate('HP')
    a=g.sound_speed; T0=g.T; M=g.mean_molecular_weight; cpf=g.cp; mu=g.viscosity; k=g.thermal_conductivity
    s=g.s; g.SP=s,p*0.97; g.equilibrate('SP'); gs=math.log(0.97)/math.log(g.density/ (p*M/8314.46/T0))
    rho0=p*M/8314.46/T0
    # equilibrium choked mass flux -> c*
    best=0
    for pr in np.linspace(.53,.62,19):
        g.SP=s,p*pr; g.equilibrate('SP'); G=g.density*math.sqrt(max(0,2*(h-g.h))); 
        if G>best: best=G; Tt=g.T
    return dict(T0=T0,M=M,cp=cpf,mu=mu,Pr=mu*cpf/k,gam_s=gs,gam_f=cpf/(cpf-8314.46/M),cstar=p/best,Tthroat=Tt)
def mach(eps,gam,sup):
    f=lambda M:(1/M)*((2/(gam+1))*(1+(gam-1)/2*M*M))**((gam+1)/2/(gam-1))-eps
    if eps<=1.0000001: return 1.0
    from scipy.optimize import brentq
    return brentq(f,1.0000001,20) if sup else brentq(f,1e-4,.9999999)
def bartz(D,Dt,rc,pc,cstar,g,M,Tw,gam):
    """Bartz 1957 closed form with sigma; returns h[W/m2K], Taw. Frozen cp and Pr, viscosity exponent 0.6."""
    c=1+(gam-1)/2*M*M; sig=1/((.5*Tw/g['T0']*c+.5)**(.8-.12)*c**.12)
    h=.026/Dt**.2*(g['mu']**.2*g['cp']/g['Pr']**.6)*(pc/cstar)**.8*(Dt/rc)**.1*(Dt/D)**1.8*sig
    r=g['Pr']**(1/3); return h, g['T0']*(1+r*(gam-1)/2*M*M)/c
def r_soot(G):
    """Carbon-layer resistance m2K/W; NASA TP-2862 eq.(10): exp(11.7-7.26G) cm2.s.K/kcal, G in kg/cm2.s."""
    return math.exp(11.7-7.26*G*1e-4)*1e-4/4184
def hc_sieder(mdot,A,Dh,Tb,Tw):
    r,cp,mu,k=rp1(Tb); muw=rp1(Tw)[2]; Re=mdot/A*Dh/mu; Pr=mu*cp/k
    return .027*Re**.8*Pr**(1/3)*(mu/muw)**.14*k/Dh, Re, Pr
def hc_db(mdot,A,Dh,Tb,Tw):
    r,cp,mu,k=rp1(Tb); Re=mdot/A*Dh/mu; Pr=mu*cp/k
    return .023*Re**.8*Pr**.4*k/Dh, Re, Pr
def fric(Re,rel):   # Haaland, Darcy
    return (-1.8*math.log10((rel/3.7)**1.11+6.9/Re))**-2
DEF=dict(t=0.018*IN,          # tube wall: published NASA SP-8087 Table III
  soot=1.0, zoned=1.0,        # soot multiplier on r_soot; zoned = gas-side h multiplier for a fuel-rich outer ring
  hc='sieder', flat=0.0,      # flat=0 round tube of width = pitch; 1 = stock perimeter kept, booked deep (racetrack)
  rough=1.5e-6, area=1.2,     # drawn tube roughness (assumed); heated-surface / projected-area factor (assumed, 1..pi/2)
  Kin=0.5, Kturn=1.0, Kout=1.0, # manifold loss coefficients (assumed)
  Tin=300.0, frac=None, rc_throat=None, n=240)
def tube(z,r,o):
    """tube count per 360deg, per-path flow split, outer width, inner area, inner wetted perimeter, crown inner radius"""
    prim = z>v('z_bifurcation')*IN
    N=178 if prim else 356; stock=(1.09375 if prim else 1.0)*IN
    w=2*math.pi*r/N/(1-math.pi/N); wo=min(w,stock*1.02) if not prim else w
    wi=w-2*o['t']; dep=max(0,math.pi*(stock-w)/2)*o['flat']
    return N,w,math.pi/4*wi*wi+wi*dep, math.pi*wi+2*dep, wi/2
def march(**kw):
    o={**DEF,**kw}; z,r=spec.contour(o['n']); m=z>=v('z_exit_tubes')*IN-1e-9; z,r=z[m],np.minimum(r[m],np.where(z[m]<0,spec.r_eps(v('eps_tubes')),9.))   # tubes stop at 10:1; the contour's smoothed exhaust-slot step starts just after
    pc=v('pc_stag')*PSI; cs=v('cstar')*.3048; Dt=2*spec.r_eps(1); g=gas(v('mr_tc'),pc); gam=1.222   # T*/T0 published 5788/6430 R
    # published stagnation temperature replaces our equilibrium one
    g={**g,'T0':F2K(v('t_chamber'))}
    frac=o['frac'] or v('jacket_fraction'); mj=frac*v('mdot_fuel_tc')*LBM
    rc=o['rc_throat'] or Dt/2   # throat wall curvature radius ~ 1 throat radius: assumed
    n=len(z); geo=[tube(a,b,o) for a,b in zip(z,r)]
    ds=np.r_[np.hypot(np.diff(z),np.diff(r)),0]
    Mx=[mach((b/(Dt/2))**2,gam,a<0) for a,b in zip(z,r)]
    G=[pc/cs*(Dt/2/b)**2 for b in r]
    hcf=hc_sieder if o['hc']=='sieder' else hc_db
    def station(i,Tb):
        N,w,A,Pw,ri=geo[i]; md=mj/(N/2); Dh=4*A/Pw; ro=ri+o['t']; Tg,Tc=800.,600.
        for it in range(60):
            hg,Taw=bartz(2*r[i],Dt,rc,pc,cs,g,Mx[i],Tg,gam); hg*=o['zoned']
            Rs=o['soot']*r_soot(G[i]); hc,Re,Pr=hcf(md,A,Dh,Tb,Tc); kw_=k_x750((Tg+Tc)/2)
            Rw=ro*math.log(ro/ri)/kw_; Rt=1/hg+Rs+Rw+ro/ri/hc
            q=(Taw-Tb)/Rt; Tg2=Taw-q*(1/hg+Rs); Tc2=Tb+q*ro/ri/hc
            if abs(Tg2-Tg)+abs(Tc2-Tc)<1e-6: break
            Tg+=.7*(Tg2-Tg); Tc+=.7*(Tc2-Tc)
        rho,cp,mu,k=rp1(Tb); V=md/A/rho; f=fric(Re,o['rough']/Dh)*(rp1(Tc)[2]/mu)**.0
        return dict(q=q,Tg=Tg,Tc=Tc,hg=hg,Rs=Rs,hc=hc,Re=Re,Taw=Taw,V=V,f=f,Dh=Dh,rho=rho,cp=cp,md=md,N=N,w=w,A=A)
    keys=('q','Tg','Tc','hg','hc','V','T','p','Taw','Rs','Re','w','Dh'); out={}
    Tb=o['Tin']; p=v('p_fuel_manifold')*PSI; dpf=dpk=0; Qtot=0
    for path,order in (('down',range(n)),('up',range(n-1,-1,-1))):
        a={k:np.zeros(n) for k in keys}; order=list(order)
        for j,i in enumerate(order):
            s=station(i,Tb)
            if j==0:
                K=o['Kin'] if path=='down' else 0.5*o['Kturn']; d=K*.5*s['rho']*s['V']**2; p-=d; dpk+=d
            a['q'][i],a['Tg'][i],a['Tc'][i],a['hg'][i],a['hc'][i],a['V'][i],a['T'][i],a['p'][i],a['Taw'][i],a['Rs'][i],a['Re'][i],a['w'][i],a['Dh'][i]=s['q'],s['Tg'],s['Tc'],s['hg'],s['hc'],s['V'],Tb,p,s['Taw'],s['Rs'],s['Re'],s['w'],s['Dh']
            L=ds[i] if path=='down' else (ds[i-1] if i>0 else 0)
            dQ=s['q']*s['w']*o['area']*L; Qtot+=dQ*s['N']/2
            Tb+=dQ/(s['md']*s['cp']); d=s['f']*L/s['Dh']*.5*s['rho']*s['V']**2; p-=d; dpf+=d
            # bifurcation: area change loss at 3:1 (sudden change both ways, Borda-Carnot, assumed)
            if j+1<n:
                i2=order[j+1]
                if geo[i][0]!=geo[i2][0]:
                    V2=mj/(geo[i2][0]/2)/geo[i2][2]/s['rho']; d=.5*s['rho']*(max(s['V'],V2)-min(s['V'],V2))**2*(1 if V2<s['V'] else .5); p-=d; dpk+=d
        K=0.5*o['Kturn'] if path=='down' else o['Kout']; d=K*.5*s['rho']*s['V']**2; p-=d; dpk+=d
        out[path]=a
    it=int(np.argmin(abs(z)))
    head=dict(q_throat=max(out['down']['q'][it],out['up']['q'][it]),Twg_throat_down=out['down']['Tg'][it],Twg_throat_up=out['up']['Tg'][it],
      Twc_throat_up=out['up']['Tc'][it],Twg_max=max(out['up']['Tg'].max(),out['down']['Tg'].max()),Twc_max=max(out['up']['Tc'].max(),out['down']['Tc'].max()),z_Twg_max=float(z[int(np.argmax(out['up']['Tg']))]),
      Q_total=Qtot,T_out=Tb,T_turn=out['up']['T'][-1],dp_fric=dpf,dp_minor=dpk,dp_total=dpf+dpk,V_throat=out['down']['V'][it],V_max=max(out['down']['V'].max(),out['up']['V'].max()),
      hg_throat=out['down']['hg'][it],hc_throat=out['down']['hc'][it],Rs_throat=out['down']['Rs'][it])
    return dict(z=z,r=r,down=out['down'],up=out['up'],mdot_jacket=mj,head={k:float(x) for k,x in head.items()},opt=o)
def volume(**kw):
    """inside volume, m3: tubes from the march geometry; the two manifold rings from photo-scaled sizes (cad/f1.py), 5.14 in bore
    at 24.6 in radius (+/-0.6 in on the diameter) and a guessed 0.62 x 1.69 in return channel at 55.9 in.
    Compared with the published 105 gal jacket prefill (R-3896-1 p207); no input was set to match it."""
    m=march(soot=0,**kw); o=m['opt']; z,r=m['z'],m['r']; ds=np.hypot(np.diff(z),np.diff(r)); g=[tube(a,b,o) for a,b in zip(z,r)]; f=np.array([x[0]*x[2] for x in g]); prim=np.array([x[0]==178 for x in g])
    return dict(total=float((ds*(f[1:]+f[:-1])/2).sum()),primary=float((ds*(f[1:]+f[:-1])/2)[prim[1:]].sum()),length=float(ds.sum()),
      inlet_ring=2*math.pi*24.6*math.pi*2.57**2*IN**3,return_ring=2*math.pi*55.9*.62*1.69*IN**3)
def calibrate(**kw):
    """carbon multiplier that puts the mean of down/up crown temperature at the throat on the published 975 F"""
    from scipy.optimize import brentq
    T=F2K(v('t_wall_throat')); f=lambda s:(lambda h:.5*(h['Twg_throat_down']+h['Twg_throat_up'])-T)(march(soot=s,n=120,**kw)['head'])
    return brentq(f,0,20,xtol=1e-4)
def calibrate_film():
    """the other extreme: no carbon at all, a cool fuel-rich wall layer (gas-side h multiplier) does all the work"""
    from scipy.optimize import brentq
    T=F2K(v('t_wall_throat')); return brentq(lambda x:(lambda h:.5*(h['Twg_throat_down']+h['Twg_throat_up'])-T)(march(soot=0,zoned=x,n=120)['head']),.02,1,xtol=1e-4)
def fit_depth(s):
    """extra tube depth (share of the stock-perimeter shape) that puts the total drop on the published 242 psi: a second calibration, NOT used in the page data"""
    from scipy.optimize import brentq
    return brentq(lambda f:march(soot=s,flat=f,n=120)['head']['dp_total']/PSI-v('dp_jacket'),0,1,xtol=1e-4)
def show(n,h): print(f"{n:28s} q {h['q_throat']/1e6:6.2f} MW/m2  Twg {h['Twg_throat_down']:.0f}/{h['Twg_throat_up']:.0f} K  max {h['Twg_max']:.0f} at z={h['z_Twg_max']:.2f}  Twc max {h['Twc_max']:.0f}  Tout {h['T_out']:.0f}  Q {h['Q_total']/1e6:.1f} MW  dp {h['dp_fric']/PSI:.0f}+{h['dp_minor']/PSI:.0f}={h['dp_total']/PSI:.0f} psi  V {h['V_throat']:.1f}  hg {h['hg_throat']:.0f} hc {h['hc_throat']:.0f} Rs {h['Rs_throat']:.2e}")
if __name__=='__main__':
    print({k:round(x,4) for k,x in gas(v('mr_tc'),v('pc_stag')*PSI).items()})
    show('clean Bartz',march(soot=0)['head']); show('Bartz+zoned',march(soot=0,zoned=.53)['head']); show('Bartz+soot',march()['head']); show('zoned+soot',march(zoned=.53)['head'])
    s=calibrate(); print('soot multiplier',s); show('calibrated',march(soot=s)['head'])
    show('cal, DB',march(soot=s,hc='db')['head']); show('cal, flat tubes',march(soot=s,flat=1)['head'])
