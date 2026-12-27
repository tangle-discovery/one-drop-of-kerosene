"""Writes results.json and web.json (page data) from the march, plus the structure results if present."""
import json, os, numpy as np, regen as R
from spec import PSI, IN
import tube2d
H=R.HERE; s=R.calibrate(); zf=R.calibrate_film(); m=R.march(soot=s); cases={}
for n,kw in dict(clean_bartz=dict(soot=0),bartz_zoned=dict(soot=0,zoned=.53),bartz_soot=dict(),zoned_soot=dict(zoned=.53),calibrated=dict(soot=s),
    cal_dittus_boelter=dict(soot=s,hc='db'),cal_flat_tubes=dict(soot=s,flat=1),cal_half_flat=dict(soot=s,flat=.5),cal_wall_012=dict(soot=s,t=.012*IN),cal_wall_016=dict(soot=s,t=.0162*IN),cal_wall_020=dict(soot=s,t=.0198*IN),
    cal_area_1=dict(soot=s,area=1.0),cal_area_157=dict(soot=s,area=1.571),cal_no_minor=dict(soot=s,Kin=0,Kturn=0,Kout=0),cal_smooth=dict(soot=s,rough=1e-8),cal_rough5=dict(soot=s,rough=5e-6),
    cal_throat_radius_half=dict(soot=s,rc_throat=.5*R.spec.r_eps(1)),film_only=dict(soot=0,zoned=zf),cal_n120=dict(soot=s,n=120),cal_n480=dict(soot=s,n=480),cal_n960=dict(soot=s,n=960)).items(): cases[n]=R.march(**kw)['head']; R.show(n,cases[n])
GAL=.003785412; fd=R.fit_depth(s); vol={}
for n,f in dict(round=0.,depth_fitted_to_242psi=fd,stock_perimeter=1.).items():
    x=R.volume(flat=f); t=x['total']/GAL; k=(x['inlet_ring']+x['return_ring'])/GAL; vol[n]=dict(flat=f,tubes_gal=t,rings_gal=k,total_gal=t+k,published_gal=105,error_pct=100*((t+k)/105-1),dp_total_psi=R.march(soot=s,flat=f)['head']['dp_total']/PSI); print(n,vol[n])
pred=[dict(what='Jacket pressure drop, psi',ours=cases['calibrated']['dp_total']/PSI,published=242,source='R-3896-1 p207',tuned='no; loss coefficients and round tubes assumed'),
 dict(what='Jacket fill, gallons',ours=vol['round']['total_gal'],published=105,source='R-3896-1 p207',tuned='no; manifold sizes scaled from pictures')]
for a in pred: a['error_pct']=100*(a['ours']/a['published']-1)
calib=[dict(what='carbon thickness multiplier',value=s,set_to='975 F throat wall, R-3896-1 p207')]
res=dict(jacket_volume=vol,predictions=pred,calibrations=calib,soot_multiplier=s,film_only_multiplier=zf,cases=cases); json.dump(res,open(H+'/results.json','w'),indent=1)
i=np.unique(np.r_[np.arange(0,len(m['z']),2),np.argmin(abs(m['z'])),len(m['z'])-1]); f=lambda a,d=1:[round(float(x),d) for x in np.asarray(a)[i]]
D,U=m['down'],m['up']; h=m['head']; sp=R.ROOT+'/analysis/structure/results.json'
sig=json.load(open(sp)) if os.path.exists(sp) else {}
w=dict(meta=dict(schema='v1: arrays share index with z[m] (z=0 throat, + toward injector, tubes end at 10:1). down = fuel flowing injector->10:1, up = returning.',
   kind='computed',script='analysis/thermal/regen.py',calibration='carbon layer thickness scaled (x%.2f of NASA TP-2862 eq.10) so throat crown = published 975 F; that temperature is an input, not a prediction'%s,
   tube_wall_m=.018*IN,tubes=dict(above_3to1=178,below_3to1=356,down=89,up=89)),
 z=f(m['z'],4),r=f(m['r'],4),q=f((D['q']+U['q'])/2e6,3),Twg=f((D['Tg']+U['Tg'])/2),Twg_down=f(D['Tg']),Twg_up=f(U['Tg']),Twc_down=f(D['Tc']),Twc_up=f(U['Tc']),
 Tcoolant_down=f(D['T']),Tcoolant_up=f(U['T']),p_coolant_down=f(D['p'],0),p_coolant_up=f(U['p'],0),v_down=f(D['V'],2),v_up=f(U['V'],2),tube_width=f(D['w'],5),h_gas=f(D['hg'],0),h_coolant=f(D['hc'],0),
 scalars=dict(q_throat_MW_m2=h['q_throat']/1e6,Q_total_MW=h['Q_total']/1e6,T_fuel_in_K=300,T_fuel_out_K=h['T_out'],dp_friction_psi=h['dp_fric']/PSI,dp_total_psi=h['dp_total']/PSI,dp_published_psi=242,Q_total_MW_film_only=cases['film_only']['Q_total']/1e6,V_throat_m_s=h['V_throat'],
   Twg_no_carbon_K=cases['clean_bartz']['Twg_max'],Twg_published_K=R.F2K(975),mdot_jacket_kg_s=m['mdot_jacket']),
 predictions=pred,calibrations=calib,tube_section=tube2d.solve(m), stresses=sig.get('web',{}))
json.dump(w,open(H+'/web.json','w'),separators=(',',':')); print(os.path.getsize(H+'/web.json'),'bytes')
