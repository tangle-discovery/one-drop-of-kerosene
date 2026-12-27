"""Shared published numbers for the F-1 (engines with MD128/MD174, the 1,522,000 lbf standard).
Every entry: value, unit, kind (published/measured/computed/assumed), source.
MAN = Rocketdyne R-3896-1 "Engine Data", 31 Mar 1967 incl. Change 12 (12 May 1972), archive.org
      item r-3896-1-technical-manual-engine-data-f-1-rocket-engine-31-mar-1967; pN = page of the PDF."""
import math, json
IN=0.0254; LBF=4.4482216; LBM=0.45359237; PSI=6894.757; HP=745.69987; FT=0.3048
P={}
def a(k,v,u,kind,src): P[k]=dict(value=v,unit=u,kind=kind,source=src)
p7='MAN fig 3-13/3-14, p207'; p30='MAN fig 1-5, p30'; p34='MAN fig 1-7, p34'
a('thrust_sl',1522000,'lbf','published',p30); a('isp_sl',265.3,'s','published',p30)
a('mdot_total',5737,'lb/s','published',p30); a('mr_engine',2.27,'-','published',p30)
a('mdot_fuel_engine',1756,'lb/s','published',p30); a('mdot_lox_engine',3981,'lb/s','published',p30)
a('mdot_fuel_tc',1636,'lb/s','published',p7); a('mdot_lox_tc',3933,'lb/s','published',p7)
a('mr_tc',2.40,'-','published',p7); a('pc_injector',1125,'psia','published',p7); a('pc_stag',982,'psia','published',p7)
a('area_throat',961.4,'in2','published',p7); a('eps_exit',16.0,'-','published',p7); a('eps_tubes',10.0,'-','published',p34)
a('cstar',5451,'ft/s','published',p7); a('t_chamber',5970,'F','published',p7); a('t_throat_static',5328,'F','published',p7)
a('t_exit_static',1922,'F','published',p7); a('t_wall_throat',975,'F','published',p7); a('p_exit',9.6,'psia','published',p30)
a('dp_inj_lox',312,'psi','published',p7+' (309 on p34)'); a('dp_inj_fuel',96,'psi','published',p7+' (97 on p34)')
a('dp_jacket',242,'psi','published',p7+' (244 on p34)'); a('dp_dome_lox',57,'psi','published',p34)
a('dp_valve_lox',91,'psi','published',p34); a('dp_valve_fuel',210,'psi','published',p34); a('p_fuel_manifold',1466,'psia','published',p34)
a('lox_flow_gpm',25063,'gpm','published',p7); a('lox_pin',65,'psia','published',p7); a('lox_pout',1602,'psia','published',p7)
a('lox_bhp',30332,'bhp','published',p7); a('lox_torque',29022,'ft-lb','published',p7)
a('fuel_flow_gpm',15620,'gpm','published',p7); a('fuel_pin',45,'psia','published',p7); a('fuel_pout',1870,'psia','published',p7)
a('fuel_bhp',22814,'bhp','published',p7); a('fuel_torque',21829,'ft-lb','published',p7)
a('rpm',5492,'rpm','published',p7); a('d_impeller_lox',19.5,'in','published','MAN fig 3-16, p208')
a('turb_tin',1453,'F','published',p7); a('turb_tout',1138,'F','published',p7); a('turb_pin',945,'psia','published',p7)
a('turb_pout',58,'psia','published',p7); a('turb_mdot',167,'lb/s','published',p7); a('turb_bhp',53146,'bhp','published',p7)
a('gg_pc',980,'psia','published','MAN fig 3-19, p209'); a('gg_fuel',118,'lb/s','published','MAN p209'); a('gg_lox',49,'lb/s','published','MAN p209')
a('t_start_to_speed',5.2,'s','published',p30+' (turbopump initiation to rated speed)'); a('t_cutoff_to_zero',3.5,'s','published',p30)
a('mass_dry',18619,'lb','published',p30); a('mass_turbopump',3150,'lb','published','MAN p44')
a('turbopump_length',5,'ft','published','MAN p44'); a('turbopump_dia',4,'ft','published','MAN p44')
a('n_primary',178,'-','published','NASA SP-4206 p120'); a('n_secondary',356,'-','published','NASA SP-4206 p120')
a('d_primary',1.093,'in','published','enginehistory.org RPE08.12'); a('d_secondary',1.0,'in','published','enginehistory.org RPE08.12')
a('jacket_fraction',0.70,'-','published','heroicrelics.org thrust chamber page')
T4='NASA SP-8110 Table IV p31 (Mark 10)'
a('n_blades_1',119,'-','published',T4+'; enginehistory.org has 109 and 119 the other way round'); a('n_blades_2',109,'-','published',T4)
a('n_nozzle_vanes',61,'-','published',T4); a('n_stator_vanes',130,'-','published',T4); a('d_turb_pitch',34.90,'in','published',T4)
a('h_blade_1',2.484,'in','published',T4+' exit height'); a('h_stator',3.372,'in','published',T4+' exit height'); a('h_blade_2',4.223,'in','published',T4+' exit height'); a('w_blade',1.50,'in','published',T4)
a('t_tube',0.018,'in','published','NASA SP-8087 Table III p11'); a('turb_tip_clearance',0.030,'in','published','NASA SP-8110 Table V')
a('d_injector_face',39,'in','published','heroicrelics.org injector page (about 39 in exposed)')
a('tc_length',11,'ft','published','heroicrelics.org thrust chamber page (approx.)')
a('z_bifurcation',-24.4,'in','measured','3:1 plane on the NASA 1993 wall contour, +/-1 in; heroicrelics.org says about 30 in')
a('thrust_vac',1748200,'lbf','published','NTRS 20140011656'); a('isp_vac',304.1,'s','published','NTRS 20140011656')
# --- geometry not printed anywhere we found; first photo scaling, refined later ---
a('z_gimbal',57.9,'in','published','Rocketdyne F-1 General Configuration drawing, heroicrelics.org f-1-gen-cfg: gimbal centre to throat 57.90')
a('z_exit_tubes',-90,'in','measured','tube ends; joint plane at -92 from published 150.00 in gimbal-to-joint (R-3896-1 fig 2-22, p148) less 58; +/-3 in')
a('z_exit',-157.6,'in','published','R-3896-1 fig 2-22 p148: 215.50 gimbal to exit, less 57.90 (General Configuration drawing prints 158.00 throat to exit)')
a('z_injector',37.5,'in','measured','sources/geometry.csv; +/-3 in')
a('pump_offset',50.0,'in','published','R-3896-1 fig 2-21, p146'); a('d_impeller_fuel',22.85,'in','published','R-3896-1 p120')
a('rho_lox',1140,'kg/m3','computed','published lb/s over gpm'); a('rho_rp1',808,'kg/m3','computed','published lb/s over gpm')
def v(k): return P[k]['value']
def r_eps(e): return math.sqrt(v('area_throat')*e/math.pi)*IN
# Wall radius (z in from throat, r in), smoothed from a plotted CFD mesh of the F-1: J. Ruf, NASA MSFC 1993, NTRS 19950017010 p1441,
# digitised in validation/gas/nasa1993_contour.csv, +/-0.5 in. The step near z=-92 is the turbine exhaust slot.
WALL=[(20, 19.57), (16, 19.58), (12.5, 19.47), (9.5, 18.93), (7, 18.47), (4.5, 17.92), (2.5, 17.66), (-2.5, 18.23), (-5, 19.59), (-7.5, 21.12), (-10, 22.58), (-14, 24.76), (-18, 27.0), (-22, 29.11), (-26, 31.05), (-31, 33.41), (-37, 35.98), (-44, 39.1), (-52, 42.47), (-60, 45.65), (-68, 48.64), (-76, 51.38), (-83, 53.68), (-88, 55.24), (-93, 58.04), (-97, 59.55), (-104, 60.75), (-112, 62.05), (-122, 63.69), (-132, 65.39), (-142, 66.96), (-150, 68.18)]
def contour(n=240):
    """Inner wall [(z,r)] in metres, z=0 throat, + toward the injector, injector first."""
    import numpy as np
    from scipy.interpolate import PchipInterpolator
    rt=r_eps(1)/IN; rc=v('d_injector_face')/2; zi=v('z_injector'); ze=v('z_exit')
    pts=[(z,min(r,rc) if z>0 else r) for z,r in WALL]+[(0.,rt),(24.,rc),(zi,rc),(ze,r_eps(16)/IN)]
    pts=sorted({round(z,3):(z,r) for z,r in pts if ze<=z<=zi}.values())
    f=PchipInterpolator(*zip(*pts))
    zz=np.concatenate([np.linspace(zi,0,n//4,endpoint=False),-np.linspace(0,-ze,n-n//4)])
    return zz*IN,np.maximum(f(zz),rt)*IN
if __name__=='__main__': json.dump(P,open('spec.json','w'),indent=1); print(len(P),'values')
