"""Asks the engine balance a question about the historic F-1, and puts the answer on the page.
  python remix/whatif.py --lox-warmer 3            liquid oxygen 3 degrees C warmer in the tank
  python remix/whatif.py --lox-pressure -20        oxygen tank pressure, change in psi (--fuel-pressure for the kerosene)
  python remix/whatif.py --burn-time 160           the turbine as it was after 160 s, from the maker's own curves
Usually called by ./remix.sh, which takes the same words. Questions can be combined. Writes remix/out/whatif.json; ./remix.sh with no words takes it away again."""
import argparse, csv, json, pathlib, sys
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1]; sys.path[:0]=[str(R),str(R/'analysis/balance')]
from spec import v
# R-3896-1 figs 3-44, 3-44A and 3-44B (PDF p246 and p247), engines F-2066 on, read by eye. Percent change against burn time in seconds. Zero is at 35 s.
AREA=([0,15,35,90,160],[1.0,1.0,0,-2.78,-6.35]); EFF=([0,15,20,25,30,35,40,50,60,70,80,90,105,120,140,160],[.4,.4,.25,.15,.065,0,-.05,-.13,-.18,-.22,-.25,-.27,-.28,-.28,-.265,-.24])
TREND=([0,15,20,25,30,35,40,60,80,90,100,120,140,160],[9,9,6.2,3.8,1.7,0,-1.5,-5.9,-8.8,-10.1,-11.2,-13.1,-15.0,-16.5])     # thousand lbf
DRHO=-5.0/1142.     # oxygen density per degree near 90 K: 1142.8 kg/m3 at 90 K, 1132.7 at 92 K, 1117.5 at 95 K (Cantera pure-fluid oxygen, 4.5 bar)
def main():
    a=argparse.ArgumentParser(prog='./remix.sh',description='A what-if about the historic F-1.',epilog='Example: ./remix.sh --lox-warmer 3',allow_abbrev=False)
    a.add_argument('--lox-warmer',type=float,default=0,metavar='DEGREES',help='oxygen temperature change, -2 to 8 C'); a.add_argument('--lox-pressure',type=float,default=0,metavar='PSI',help='oxygen pump inlet pressure change, -40 to 40 psi')
    a.add_argument('--fuel-pressure',type=float,default=0,metavar='PSI',help='kerosene pump inlet pressure change, -30 to 40 psi'); a.add_argument('--burn-time',type=float,default=None,metavar='SECONDS',help='turbine wear and soot after this long, 0 to 160 s'); q=a.parse_args()
    for n,x,lo,hi in (('--lox-warmer',q.lox_warmer,-2,8),('--lox-pressure',q.lox_pressure,-40,40),('--fuel-pressure',q.fuel_pressure,-30,40),('--burn-time',q.burn_time or 0,0,160)):
        if not lo<=x<=hi: a.error(f'{n} must be between {lo} and {hi}. Outside that the balance has nothing to stand on.')
    k={};say=[]
    if q.lox_warmer: k['rho_lox']=1+DRHO*q.lox_warmer; say.append(f'the oxygen were {abs(q.lox_warmer):g} °C {"warmer" if q.lox_warmer>0 else "colder"}')
    if q.lox_pressure: k['pin_lox']=1+q.lox_pressure/v('lox_pin'); say.append(f'the oxygen tank pushed {abs(q.lox_pressure):g} psi {"harder" if q.lox_pressure>0 else "less"}')
    if q.fuel_pressure: k['pin_fuel']=1+q.fuel_pressure/v('fuel_pin'); say.append(f'the kerosene tank pushed {abs(q.fuel_pressure):g} psi {"harder" if q.fuel_pressure>0 else "less"}')
    if q.burn_time is not None: k['a_turb_nozzle']=1+np.interp(q.burn_time,*AREA)/100; k['eta_turb']=1+np.interp(q.burn_time,*EFF)/100; say.append(f'the turbine had already run for {q.burn_time:g} seconds')
    if not k: a.error('ask something, for example --lox-warmer 3')
    import balance as B, start as S
    n0,n1=B.solve(),B.solve(**k)
    s0,e0=S.run(t_end=9.0)
    # the same change, made to the start model: densities, inlet pressures, turbine
    ro=k.get('rho_lox',1.); base=S.dp; S.dp=lambda L,Q0,m,n,ref: ro*base(L,Q0,m/ro,n,ref) if ref=='o' else base(L,Q0,m,n,ref)
    S.RMO/=ro; S.RGO/=ro; S.TqO*=ro**S.KE     # torque of a pump moving lighter liquid, first order in the start model's own torque law
    for key,p_in,p_out,name in (('pin_lox','pio','Po0','lox_pin'),('pin_fuel','pif','Pf0','fuel_pin')): d=(k.get(key,1.)-1)*v(name)*S.psi; setattr(S,p_in,getattr(S,p_in)+d); setattr(S,p_out,getattr(S,p_out)+d)
    S.Pg0/=k.get('a_turb_nozzle',1.); S.Tq0*=k.get('eta_turb',1.)
    s1,e1=S.run(t_end=13.0,t_cut=9.0); L0=dict(zip(S.COL,s0[-1])); i=int(np.argmin(abs(s1[:,0]-8.98))); L1=dict(zip(S.COL,s1[i]))
    settle=lambda q: float(q[np.argmax(q[:,1]>=.9*q[-1,1]),0])
    row=lambda name,b,c,u,m=1.: dict(quantity=name,before=float(b*m),after=float(c*m),unit=u,change_pct=float(100*(c/b-1)))
    out=[row('Thrust at sea level',n0['thrust'],n1['thrust'],'MN',4.4482216e-6),row('Pump speed',n0['rpm'],n1['rpm'],'rpm'),row('Oxygen',n0['mdot_lox'],n1['mdot_lox'],'kg/s',.45359237),row('Kerosene',n0['mdot_fuel'],n1['mdot_fuel'],'kg/s',.45359237),
         row('Chamber pressure',n0['pc_inj'],n1['pc_inj'],'bar',.0689476),row('Turbine gas',(n0['t_gg']+459.67)/1.8,(n1['t_gg']+459.67)/1.8,'K'),row('Seconds a kilogram lasts (specific impulse)',n0['isp'],n1['isp'],'s'),row('Start to 90 % of its own full speed',settle(s0),settle(s1[s1[:,0]<8.99]),'s')]
    title='What if '+' and '.join(say)+'?'
    st=dict(cols=S.COL,events={x:float(y) for x,y in e1.items()},steady={x:float(y) for x,y in L1.items()},rows=[[float('%.4g'%x) for x in r] for r in s1.tolist()])
    st['events_cut']=st['events']; d=out[0]; short=title[8:-1]; short=short[0].upper()+short[1:]
    p=R/'remix/out'; p.mkdir(exist_ok=True); json.dump(dict(title=f'{title[8:]} Thrust {d["change_pct"]:+.1f} %',question=title,changes=[f'{x} x {y:.4f}' for x,y in k.items()],results=out,start=st),open(p/'whatif.json','w'),default=lambda x:None); json.dump(st,open(p/'start.json','w'))
    print('\n'+title); [print(f'  {r["quantity"]:44s}{r["before"]:9.2f} -> {r["after"]:9.2f} {r["unit"]:5s}{r["change_pct"]:+7.2f} %') for r in out]
    cross=100*(L1['thrust_MN']/L0['thrust_MN']-1); print(f'  Check: the start model, run to full thrust with the same change, gives thrust {cross:+.2f} %.')
    tab=next(csv.DictReader(l for l in open(R/'validation/balance/influence_R3896-1_p245.csv') if l[0]!='#')); print(f'  Rocketdyne\'s own table of sensitivities (R-3896-1 p245) gives thrust {sum(float(tab[x])*100*(y-1) for x,y in k.items()):+.2f} %.')
    if q.burn_time is not None and len(k)==2: b=B.solve(a_turb_nozzle=1.,eta_turb=1.)['thrust']; print(f'  The maker printed {np.interp(q.burn_time,*TREND):+.1f} thousand lbf for this (R-3896-1 fig 3-44B). We get {(n1["thrust"]-b)/1e3:+.1f}.')
if __name__=='__main__': main()
