"""Steady engine balance of the F-1: pumps, lines, gas generator, turbine and chamber solved together.
Calibration uses ONLY the published nominal point (R-3896-1 figs 1-5, 3-13, 3-14, 3-19) and the published head
curves' slopes, plus two slopes from outside sources (slopes.py). Nothing is taken from Rocketdyne's influence table,
so all of it can be scored. That table (fig 3-43, engines F-2066 on: ours) is Rocketdyne's own PREDICTION at our thrust and speed:
model against model, not model against test."""
import sys, json, csv, pathlib, math
import numpy as np
from scipy.optimize import root
ROOT=pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from spec import v
G=32.174; J=778.169; HP=550.0
# ---- calibration constants, English engineering units (lb, s, psi, ft, degR) as in the source
GP=448.831
rho_f=v('mdot_fuel_engine')/v('fuel_flow_gpm')*GP; rho_o=v('lox_flow_gpm') and 3986/v('lox_flow_gpm')*GP
N0=v('rpm'); mf0=1636.; mo0=3933.; gf0=118.; go0=49.; hx=4.0; aux=2.0
CSN=v('cstar'); AT=v('area_throat'); AE=AT*v('eps_exit'); Pinj0=v('pc_injector'); Pst0=(mf0+mo0)*CSN/(G*AT)
K_ST=Pst0/Pinj0
TG0=v('turb_tin')+459.67; PG0=v('gg_pc'); PE0=v('turb_pout')
SL=json.load(open(pathlib.Path(__file__).parent/'slopes.json'))
DTDMR=SL['DTDMR']     # degF per unit GG mixture ratio: NASA SP-125 Table 6-4 p197
CSLOPE=SL['CSLOPE']   # dln(c*)/dln(MR): our shifting-equilibrium calculation
OLD=dict(DTDMR=8800.,CSLOPE=-0.066)   # the slopes used before, read from the influence table itself; kept only to report what that did to the score
GAM=1.13; CPG=0.66   # fuel-rich RP-1 gas, assumed (SP-125 Table 6-4 has 1.126 and 0.654 at this mixture); only the pressure-ratio exponent matters after calibration
# head curves at 5550 rpm: value and slope read from figs 3-16 / 3-18 (+/-10 ft, +/-40 ft)
def headfit(H,Q,slope,psi0):
    a=psi0*H; x=slope*Q; c=H-x-a; b=x+2*c; return a,b,c   # H = a n^2 + b n q - c q^2, n,q relative to curve point
QO,QF=25200.,15725.; LO=headfit(3166.,QO,-0.078,1.31); LF=headfit(5225.,QF,-0.177,1.20)
def head(L,Q0,Q,N):
    n=N/5550.; q=Q/Q0; return L[0]*n*n+L[1]*n*q-L[2]*q*q
qf0=(mf0+gf0+aux)/rho_f*GP; qo0=(mo0+go0+hx)/rho_o*GP
KHO=((v('lox_pout')-v('lox_pin'))*144/rho_o)/head(LO,QO,qo0,N0)     # published pressure / published curve
KHF=((v('fuel_pout')-v('fuel_pin'))*144/rho_f)/head(LF,QF,qf0,N0)
ETO=(3986*(v('lox_pout')-v('lox_pin'))*144/rho_o/HP)/v('lox_bhp'); ETF=(1756*(v('fuel_pout')-v('fuel_pin'))*144/rho_f/HP)/v('fuel_bhp')
RMF=(v('fuel_pout')-Pinj0)*rho_f/mf0**2; RMO=(v('lox_pout')-Pinj0)*rho_o/mo0**2
RGF=(v('fuel_pout')-PG0)*rho_f/gf0**2; RGO=(v('lox_pout')-PG0)*rho_o/go0**2
DPFO=v('fuel_pout')-v('dp_valve_fuel')-v('p_fuel_manifold')   # 194 psi: orifice plus duct, by subtraction of published pressures (upper bound for the orifice)
KT=(gf0+go0)*math.sqrt(TG0)/PG0; KE=PE0/((gf0+go0)*math.sqrt(TG0))
PROPS=0   # 1 = gas properties also follow mixture ratio (SP-125 Table 6-4). A diagnostic, added after the first honest score was seen; not in the headline.
def avail(T,pr,dm=0.): c=1+PROPS*SL['gas_slopes']['cp']*dm; g=GAM+PROPS*SL['gas_slopes']['gamma']*dm; return CPG*c*T*(1-pr**(-(g-1)/g))
U_C0=math.pi*v('d_turb_pitch')/12*N0/60/math.sqrt(2*G*J*avail(TG0,PG0/PE0)); XOPT=0.236   # two-row impulse optimum ~cos(a)/4
def etat(N,T,pr,dm=0.):
    x=(math.pi*v('d_turb_pitch')/12*N/60/math.sqrt(2*G*J*avail(T,pr,dm)))/XOPT; return 2*x-x*x
ET=v('turb_bhp')*HP/J/((gf0+go0)*avail(TG0,PG0/PE0)*etat(N0,TG0,PG0/PE0))
FEXH=85123./4.4482216  # lbf, vacuum thrust of the turbine exhaust film: computed, analysis/gas/results.json fv_shifting_180x58 F_film. The published total is met either way; the core coefficient takes up the difference
CF0=(v('thrust_vac')-FEXH)/(Pst0*AT); VEX=FEXH/((gf0+go0)*math.sqrt(TG0))
AEEFF=(v('thrust_vac')-v('thrust_sl'))/14.696
def solve(p_atm=1,rho_fuel=1,rho_lox=1,pin_fuel=1,pin_lox=1,cstar=1,r_fuel_orifice=1,r_gg_lox_orifice=1,a_turb_nozzle=1,eta_turb=1,**_):
    rf,ro=rho_f*rho_fuel,rho_o*rho_lox; pif,pio=v('fuel_pin')*pin_fuel,v('lox_pin')*pin_lox
    rmf=RMF*(1+(r_fuel_orifice-1)*DPFO/(v('fuel_pout')-Pinj0)); rgo=RGO*(1+(r_gg_lox_orifice-1)*261./(v('lox_pout')-PG0))
    def ev(x):
        mf,mo,gf,go,N,Pc,Pg=x*np.array([mf0,mo0,gf0,go0,N0,Pinj0,PG0])
        Qf=(mf+gf+aux)/rf*GP; Qo=(mo+go+hx)/ro*GP
        Hf=KHF*head(LF,QF,Qf,N); Ho=KHO*head(LO,QO,Qo,N); Pf=pif+rf*Hf/144; Po=pio+ro*Ho/144
        dm=go/gf-go0/gf0; T=TG0+DTDMR*dm; TR=T*(1+PROPS*SL['gas_slopes']['R']*dm); mg=gf+go; Pe=KE*mg*math.sqrt(TR)
        MR=mo/mf; cs=CSN*cstar*(MR/(mo0/mf0))**CSLOPE
        bh=((mf+gf+aux)*Hf/ETF+(mo+go+hx)*Ho/ETO)/HP
        bt=mg*avail(T,Pg/Pe,dm)*etat(N,T,Pg/Pe,dm)*ET*eta_turb*J/HP
        res=[(Pf-Pc-rmf*mf*mf/rf)/900,(Po-Pc-RMO*mo*mo/ro)/500,(Pf-Pg-RGF*gf*gf/rf)/900,(Po-Pg-rgo*go*go/ro)/600,
             (mg*math.sqrt(TR)-KT*a_turb_nozzle*Pg)/(KT*PG0),(Pc*K_ST-(mf+mo)*cs/(G*AT))/Pinj0,(bt-bh)/5e4]
        F=CF0*cstar**0*Pc*K_ST*AT+VEX*mg*math.sqrt(TR)-14.696*p_atm*AEEFF
        mft,mot=mf+gf+aux,mo+go
        out=dict(thrust=F,isp=F/(mft+mot),mr_engine=mot/mft,mdot_fuel=mft,mdot_lox=mot,pc_inj=Pc,gg_fuel=gf,gg_lox=go,rpm=N,t_gg=T-459.67,
          pf=Pf,po=Po,bhp=bt,p_gg=Pg,p_turb_exit=Pe,mf_tc=mf,mo_tc=mo,cstar=cs,cstar_actual=cs,p_gimbal_supply=Pf,p_exhaust_nozzle=Pe,eta_t=etat(N,T,Pg/Pe)*ET)
        return res,out
    s=root(lambda x:ev(x)[0],np.ones(7),tol=1e-11); assert s.success,s.message
    return ev(s.x)[1]
def hand():
    """Two lists. manual: printed values against other printed values; it shows the documents agree and says nothing about our model.
    model: rows where our own gas or turbine sums enter."""
    rows=[]
    def r(n,ours,pub,u,how): rows.append(dict(quantity=n,ours=ours,published=pub,unit=u,error_pct=100*(ours/pub-1),how=how))
    r('Nozzle stagnation pressure',(mf0+mo0)*v('cstar')/(G*AT),v('pc_stag'),'psia','flow x c* / (g At)')
    r('Sea-level thrust',5737*265.3,v('thrust_sl'),'lbf','total flow x Isp')
    r('Sea-level thrust from vacuum',v('thrust_vac')-14.696*AE,v('thrust_sl'),'lbf','vacuum thrust less 14.7 psi on the exit area')
    r('Fuel pump power',v('fuel_torque')*N0*2*math.pi/60/HP,v('fuel_bhp'),'hp','torque x speed')
    r('LOX pump power',v('lox_torque')*N0*2*math.pi/60/HP,v('lox_bhp'),'hp','torque x speed')
    r('Turbine power vs both pumps',v('fuel_bhp')+v('lox_bhp'),v('turb_bhp'),'hp','sum of pumps')
    r('Fuel pump discharge from head curve',v('fuel_pin')+rho_f/144*head(LF,QF,qf0,N0),v('fuel_pout'),'psia','fig 3-18 scaled to 5,492 rpm')
    r('LOX pump discharge from head curve',v('lox_pin')+rho_o/144*head(LO,QO,qo0,N0),v('lox_pout'),'psia','fig 3-16 scaled to 5,492 rpm')
    r('Fuel ladder: manifold to chamber',1466-242-96,1125,'psia','manifold less jacket and injector drops; the 194 psi before it is orifice plus duct')
    r('LOX ladder: pump to chamber',1602-91-57-312,1125,'psia','discharge less valve, dome, injector drops (ducts not subtracted)')
    r('Turbine pressure ratio',v('turb_pin')/v('turb_pout'),16.3,'-','R-3896-1 inlet total over exit static, against SP-8110 Table I')
    manual,rows=rows,[]
    r('Temperature drop through the turbine',v('turb_bhp')*HP/J/(167*CPG),v('turb_tin')-v('turb_tout'),'F',f'power/(flow cp), cp={CPG} assumed')
    r('Turbine velocity ratio U/C0',U_C0,0.20,'-','blade speed over ideal gas speed; printed in NASA SP-8110 Table I')
    r('Turbine efficiency',ET*etat(N0,TG0,PG0/PE0),0.605,'-','power over ideal power; gas cp and gamma assumed; printed in NASA SP-8110 Table I (for 1,550 F inlet)')
    r('Gas generator temperature at mixture 0.415',SL['T_at_F1_mixture_F'],v('turb_tin'),'F','NASA SP-125 Table 6-4; not used, our balance starts from the published temperature')
    return manual,rows
SAME={'p_exhaust_nozzle'}   # our model has one exhaust pressure for two printed rows; the second is listed but not scored
TRIVIAL={('cstar','cstar_actual')}   # c* against c*: true by definition
def influence(tab,h=.005,slopes=None,props=0):
    """our % per % beside the table's. slopes: temporary replacement for (DTDMR, CSLOPE)"""
    global DTDMR,CSLOPE,PROPS
    keep=DTDMR,CSLOPE,PROPS; cmp=[]; PROPS=props
    if slopes: DTDMR,CSLOPE=slopes
    try:
        nom=solve()
        for inp in tab[0]:
            if inp in ('output','t_fuel','accel'): continue
            up,dn=solve(**{inp:1+h}),solve(**{inp:1-h})
            for t in tab:
                o=t['output']; cmp.append(dict(input=inp,output=o,ours=(up[o]-dn[o])/(2*h*nom[o]),rocketdyne=float(t[inp]),evidence=o not in SAME and (inp,o) not in TRIVIAL))
    finally: DTDMR,CSLOPE,PROPS=keep
    return cmp
def score(cmp,rows=None):
    """headline counts only the large effects, 0.2 % per % and up: the small ones and exact zeros cannot disagree visibly"""
    ev=[c for c in cmp if c['evidence'] and (rows is None or c['output'] in rows)]; big=[c for c in ev if abs(c['rocketdyne'])>=.2]
    x=np.array([c['rocketdyne'] for c in big]); y=np.array([c['ours'] for c in big]); w=lambda t:sum(abs(c['ours']/c['rocketdyne']-1)<=t for c in big)
    return dict(n=len(ev),n_big=len(big),within10=w(.1),within20=w(.2),within50=w(.5),signs=sum(c['ours']*c['rocketdyne']>0 for c in big),rms_abs=float(np.sqrt(np.mean((x-y)**2))),r=float(np.corrcoef(x,y)[0,1]) if len(big)>2 else None)
def main():
    here=pathlib.Path(__file__).parent; nom=solve(); manual,rows=hand()
    lines=[l for l in open(ROOT/'validation/balance/influence_R3896-1_p245.csv') if l[0]!='#']
    tab=list(csv.DictReader(lines)); cmp=influence(tab); st=score(cmp)
    nine=['thrust','isp','mr_engine','mdot_fuel','mdot_lox','pc_inj','gg_fuel','gg_lox','rpm']; old=influence(tab,slopes=(OLD['DTDMR'],OLD['CSLOPE']))
    mid=influence(tab,slopes=(SL['DTDMR_measured_crosscheck'],CSLOPE))
    pr=influence(tab,props=1); prm=influence(tab,slopes=(SL['DTDMR_measured_crosscheck'],CSLOPE),props=1)
    st['by_output']={t['output']:score(cmp,[t['output']]) for t in tab}
    st['compare']=dict(old_slopes_nine_rows=score(old,nine),new_slopes_nine_rows=score(cmp,nine),measured_slope_nine_rows=score(mid,nine),measured_slope_all_rows=score(mid),diagnostic_gas_properties_nine_rows=score(pr,nine),diagnostic_gas_properties_all_rows=score(pr),diagnostic_measured_slope_and_properties_all_rows=score(prm),old_slopes_all_rows=score(old))
    st['table']='Rocketdyne prediction, R-3896-1 fig 3-43 p245, engines F-2066 on. It prints 1,556 F at the turbine manifold; the operating page prints 1,453 F for the same engines'
    json.dump(dict(nominal=nom,manual=manual,hand=rows,influence=cmp,stats=st,slopes=SL,eff=dict(lox=ETO,fuel=ETF,turbine=nom['eta_t'],u_over_c0=U_C0)),open(here/'results.json','w'),indent=1,default=float)
    return nom,rows,cmp,st
if __name__=='__main__':
    nom,rows,cmp,st=main()
    for r in hand()[0]+[None]+rows:
        if r is None: print('--- rows with our model in them'); continue
        print(f"{r['quantity']:38s}{r['ours']:12.1f}{r['published']:12.1f} {r['unit']:5s}{r['error_pct']:+7.2f}%  {r['how']}")
    print({k:round(x,3) for k,x in nom.items()}); print('eff LOX %.3f fuel %.3f turb %.3f U/C0 %.3f KHO %.3f KHF %.3f'%(ETO,ETF,nom['eta_t'],U_C0,KHO,KHF)); print({k:x for k,x in st.items() if k not in('by_output','compare')})
    for k,x in st['compare'].items(): print(k,x)
    for k,x in st['by_output'].items(): print('%-18s %d of %d within 20 %%'%(k,x['within20'],x['n_big']))
    ins=[]; [ins.append(c['input']) for c in cmp if c['input'] not in ins]
    print('%-10s'%''+''.join('%17s'%i[:16] for i in ins))
    for o in dict.fromkeys(c['output'] for c in cmp):
        print('%-10s'%o+''.join('%8.3f/%8.3f'%(next((c['ours'],c['rocketdyne']) for c in cmp if c['input']==i and c['output']==o)) for i in ins))
