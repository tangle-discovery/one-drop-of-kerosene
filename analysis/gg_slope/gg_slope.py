"""Why does Rocketdyne's influence table make the gas generator heat about 9,000 F per unit mixture ratio, three times other sources?
Uses only printed numbers. python gg_slope.py -> results.json"""
import json, os, sys, itertools
H=os.path.dirname(os.path.abspath(__file__)); SL=json.load(open(H+'/../balance/slopes.json'))
# R-3896-1 figs 3-39 (p239) and 3-43 (p245), columns fuel density and LOX density, % per +1 %
TAB={'fig 3-39, F-2029 to 2065':dict(gf=120.56,go=50.199,T=1560.,rho_fuel=dict(gf=.3877,go=-.8460,T=-2.8169,Px=-.5132,Pc=-.7232,Pf=-.6190,mf=.2815,mo=-1.2774),rho_lox=dict(gf=.6319,go=1.8511,T=2.9374,Px=1.5515,Pc=1.6718,Pf=1.6679,mf=.7503,mo=2.2972)),
     'fig 3-43, F-2066 on':dict(gf=117.95,go=49.045,T=1556.,rho_fuel=dict(gf=.4077,go=-.8182,T=-2.8035,Px=-.4888,Pc=-.6926,Pf=-.5947,mf=.2885,mo=-1.2321),rho_lox=dict(gf=.6122,go=1.8232,T=2.9285,Px=1.5281,Pc=1.7325,Pf=1.6450,mf=.7440,mo=2.2534))}
# R-3896-1 fig 3-19, Change 6 page, p212: three production blocks of the same gas generator (mixture, F)
NOM=[('F-2017 to 2027',.421,1465.),('F-2029 to 2065',.417,1453.),('F-2066 on',.416,1453.)]
out=dict(table={},pressure_row={},nominal_points={})
for n,t in TAB.items():
    mr=t['go']/t['gf']; mg=t['gf']+t['go']
    for c in ('rho_fuel','rho_lox'):
        q=t[c]; dm=mr*(q['go']-q['gf'])/100; dTF=t['T']*q['T']/100; dTR=(t['T']+459.67)*q['T']/100
        out['table'][n+', '+c]=dict(change_in_mixture=dm,slope_if_percent_of_F=dTF/dm,slope_if_percent_of_absolute=dTR/dm)
        # second witness in the same table: exhaust nozzle total pressure goes as flow x sqrt(R T_exit). T_exit = T_in less the drop; the drop follows pump work / flow
        dmg=(t['gf']*q['gf']+t['go']*q['go'])/mg; dRT=2*(q['Px']-dmg); d=lambda a:1. if c==a else 0.
        Wf=q['mf']-d('rho_fuel')+q['Pf']*1870/1825; Wo=q['mo']-d('rho_lox')+(q['Pc']*11.25+4.77*(2*q['mo']-d('rho_lox')))/15.37
        W=(22814*Wf+30332*Wo)/53146; drop=315*(W-dmg)/100; Tx=t['T']-315+459.67
        s={}
        for k,R in (('gas_constant_fixed',0.),('gas_constant_follows_mixture_SP125',SL['gas_slopes']['R']*dm*100)): s[k]=(Tx*(dRT-R)/100+drop)/dm
        out['pressure_row'][n+', '+c]=dict(turbine_work_change_pct=W,exit_RT_change_pct=dRT,slope=s)
(a,ma,ta),(b,mb,tb),(c,mc,tc)=NOM
f=lambda m1,t1,m2,t2:(t1-t2)/(m1-m2)
for n,m2,t2 in ((b,mb,tb),(c,mc,tc)):
    r=[f(ma+i*.0005,ta+j*.5,m2-i*.0005,t2-j*.5) for i,j in itertools.product((-1,1),(-1,1))]; out['nominal_points'][a+' against '+n]=dict(slope=f(ma,ta,m2,t2),range_from_rounding=[min(r),max(r)])
# the same with mixture from the printed flows
fl=[(117.6,49.5),(121.1,50.4),(118.5,49.2)]; m=[o/f_ for f_,o in fl]; out['nominal_points']['mixture from printed flows']=dict(mixtures=m,slope_1_2=(12)/(m[0]-m[1]),slope_1_3=12/(m[0]-m[2]))
out['outside']=dict(SP125=SL['DTDMR'],measured_Aerojet=SL['DTDMR_measured_crosscheck'])
json.dump(out,open(H+'/results.json','w'),indent=1); print(json.dumps(out,indent=1))
