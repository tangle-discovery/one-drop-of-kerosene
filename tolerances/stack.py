"""Two tolerance stacks: (1) first-rotor turbine tip clearance, inches of rub; (2) engine thrust, pounds and m/s at staging.
Worst case, RSS (3 sigma) and Monte Carlo. Half-widths are 3-sigma normal unless noted. python tolerances/stack.py"""
import sys, os, json, math, csv, io, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(H); sys.path[:0]=[R,R+'/analysis/structure',R+'/analysis/thermal',R+'/analysis/balance']
import common as C
from spec import v
IN=.0254; rng=np.random.default_rng(1967); N=400000; out={}
def alpha(T): return float(np.interp(T,C.R41['Ta'],C.R41['a']))
def grow(r,T): return r*alpha(T)*(T-C.T0)/IN            # inches
# ---------- 1. tip clearance ----------
S=json.load(open(R+'/analysis/structure/results.json')); disc=S['web']['disc_rim_growth_mm']['calculix']/25.4; spin_only=S['disc']['ccx_no_gradient']['rim_growth_mm']/25.4-grow(C.RIM,600.)
Rt=C.RT+C.H; blade=(Rt-C.RIM); rim_th=disc-spin_only
def rotor(Tb,dTr=0,sp=1): return disc+alpha(700+dTr/2)*C.RIM*dTr*.45/IN+(sp-1)*spin_only+blade*14e-6*(Tb-C.T0)/IN
def case(Tc): return grow(Rt,Tc)
Tb0,Tc0,nom=1000.,800.,v('turb_tip_clearance')     # metal temperatures assumed; 0.030 in taken as the RUNNING clearance (SP-8110 does not say).
# A casing hotter than about 870 K would need negative cold clearance to run at 0.030, so 800 K is the consistent choice.
g=dict(rotor_growth_in=rotor(Tb0),of_which_spin=spin_only,casing_growth_in=case(Tc0),net_opening_in=case(Tc0)-rotor(Tb0))
# contributors: name, half width, inches of clearance per unit
d=1e-3; A=[('casing bore radius, machined',.005,1.),('rotor tip radius over shrouds, ground',.004,1.),('bearing internal play and mount fit',.003,1.),('shaft bow and disc runout',.004,1.),('casing out-of-round, hot',.006,1.),
 ('casing temperature, +/-60 K',60.,(case(Tc0+1)-case(Tc0-1))/2),('disc rim temperature, +/-50 K',50.,(rotor(Tb0,1)-rotor(Tb0,-1))/2),('blade temperature, +/-60 K',60.,(rotor(Tb0+1)-rotor(Tb0-1))/2),('speed, +/-2 %',.02,2*spin_only)]
con=[(n,w,abs(w*s)) for n,w,s in A]; wc=sum(c[2] for c in con); rss=math.sqrt(sum(c[2]**2 for c in con)); mc=nom+sum(rng.normal(0,c[2]/3,N) for c in con)
# start transient: blades and spin arrive first, casing lags (fraction of steady growth reached): assumed
cold=nom-(case(Tc0)-rotor(Tb0)); bl=blade*14e-6*(Tb0-C.T0)/IN
tr=[dict(casing_heated=fc,disc_heated=fd,clearance_in=cold+fc*case(Tc0)-spin_only-bl-fd*rim_th) for fc,fd in ((0.,0.),(.2,.05),(.5,.2),(.8,.5),(1.,1.))]
g['cold_clearance_in']=cold; g['blade_growth_in']=bl; g['disc_thermal_in']=rim_th
out['clearance']=dict(nominal_in=nom,growth=g,contributors=[dict(name=a,half_width=b,inches=c) for a,b,c in con],worst_case_in=[nom-wc,nom+wc],rss3_in=[nom-rss,nom+rss],mc_mean=float(mc.mean()),mc_p0135=float(np.quantile(mc,.00135)),p_rub=float((mc<=0).mean()),start_transient=tr)
# ---------- 2. thrust ----------
rows=[l for l in open(R+'/validation/balance/influence_R3896-1_p245.csv') if l[0]!='#']; tab={r['output']:r for r in csv.DictReader(rows)}
import balance as B
def withA(k):
    a=B.AT; B.AT=a*k
    try: return B.solve()
    finally: B.AT=a
up,dn,n0=withA(1.005),withA(.995),B.solve(); at=lambda o:(up[o]-dn[o])/(.01*n0[o])
T=[('main fuel orifice resistance +/-2 % (the table prints no main LOX orifice row)',2.0,float(tab['thrust']['r_fuel_orifice']),float(tab['isp']['r_fuel_orifice'])),
 ('gas generator LOX orifice resistance +/-2 %',2.0,float(tab['thrust']['r_gg_lox_orifice']),float(tab['isp']['r_gg_lox_orifice'])),
 ('turbine nozzle area +/-1 %',1.0,float(tab['thrust']['a_turb_nozzle']),float(tab['isp']['a_turb_nozzle'])),
 ('turbine efficiency +/-1 %',1.0,float(tab['thrust']['eta_turb']),float(tab['isp']['eta_turb'])),
 ('c* +/-0.5 %',.5,float(tab['thrust']['cstar']),float(tab['isp']['cstar'])),
 ('throat radius +/-0.030 in (brazed tubes)',100*2*.030/(34.99/2),at('thrust'),at('isp')),
 ('LOX density +/-0.3 % (about 0.8 K)',.3,float(tab['thrust']['rho_lox']),float(tab['isp']['rho_lox'])),
 ('fuel density +/-0.5 %',.5,float(tab['thrust']['rho_fuel']),float(tab['isp']['rho_fuel']))]
F=v('thrust_sl'); con=[(n,w,s,abs(w*s),w*si) for n,w,s,si in T]; wc=sum(c[3] for c in con); rss=math.sqrt(sum(c[3]**2 for c in con)); z=[rng.normal(0,1/3,N) for _ in con]
mt=sum(x*c[1]*c[2] for x,c in zip(z,con)); mi=sum(x*c[4] for x,c in zip(z,con))
# staging speed, one engine of five: burn shorter by dF-dIsp (less gravity loss) plus exhaust speed. gravity loss 1,220 m/s and mass ratio 3.5 to staging: assumed round numbers
dv=(mt/100*1220+mi/100*v('isp_vac')*9.80665*math.log(3.5)-mi/100*1220)/5
fl=np.array([[float(x) for x in l.split(',')[1:]] for l in open(H+'/flight_thrust_AS501-508.csv') if l[0].isdigit()]).ravel(); lo,hi=1522*.985,1522*1.015
out['thrust']=dict(contributors=[dict(name=a,half_width_pct=b,influence=c,thrust_pct=d,lbf=d/100*F) for a,b,c,d,_ in con],worst_pct=wc,worst_lbf=wc/100*F,rss3_pct=rss,rss3_lbf=rss/100*F,mc_3s_pct=float(3*mt.std()),within_1p5=float((abs(mt)<=1.5).mean()),published_pct=1.5,published_lbf=.015*F,
  staging_m_s_3s_one_engine=float(3*dv.std()),staging_m_s_all_five_same=float(3*dv.std()*5),flight=dict(n=len(fl),mean=float(fl.mean()*1000),sd=float(fl.std(ddof=1)*1000),sd_pct=float(fl.std(ddof=1)/fl.mean()*100),min=float(fl.min()*1000),max=float(fl.max()*1000),outside_band=int(((fl<lo)|(fl>hi)).sum()),mean_vs_rating_pct=float((fl.mean()/1522-1)*100)))
json.dump(out,open(H+'/results.json','w'),indent=1)
if __name__=='__main__': print(json.dumps(out,indent=1))
