"""The nozzle by hand formula: constant-gamma isentropic relations, nothing from the solvers.
gamma is the one that makes the two published temperatures (5,970 F chamber, 5,328 F throat) consistent: Tt=2Tc/(gamma+1)."""
import math,os,sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..')); import spec
def hand():
    Tc,Tt=[(spec.v(k)+459.67)/1.8 for k in('t_chamber','t_throat_static')]; g=2*Tc/Tt-1; e=spec.v('eps_exit')
    f=lambda M:(2/(g+1)*(1+(g-1)/2*M*M))**((g+1)/2/(g-1))/M-e; a,b=1.5,8.
    for _ in range(60): m=(a+b)/2; a,b=(m,b) if f(m)<0 else (a,m)
    pr=(1+(g-1)/2*a*a)**(-g/(g-1)); G=math.sqrt(g)*(2/(g+1))**((g+1)/2/(g-1)); cf=G*math.sqrt(2*g/(g-1)*(1-pr**((g-1)/g)))+pr*e; pA=spec.v('pc_stag')*spec.v('area_throat')
    return dict(gamma=g,M_exit=a,p_exit_psia=pr*spec.v('pc_stag'),T_exit_F=Tc/(1+(g-1)/2*a*a)*1.8-459.67,cf_vac=cf,F_vac_lbf=cf*pA,F_sl_lbf=cf*pA-14.696*e*spec.v('area_throat'),cstar_from_flow_fts=pA*32.174/(spec.v('mdot_fuel_tc')+spec.v('mdot_lox_tc')))
if __name__=='__main__': print({k:round(v,3) for k,v in hand().items()})
