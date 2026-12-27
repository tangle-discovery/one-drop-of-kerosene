"""Hand calculations: tube crown, fir-tree root, burst speed, jacket and hatbands."""
import math, numpy as np, common as C, disc_hand, blade_ccx
from spec import v, PSI, IN, r_eps
def tube():
    L=C.tube_load(); X=C.X; ro,ri,t=L['ro'],L['ri'],L['t']; nu=X['nu']
    k=lambda T:C.ip(T,X['Ta'],X['k']); To,Ti=800.,600.
    for _ in range(50):   # 1-D crown: gas film+carbon, wall, coolant film in series
        q=(L['Taw']-L['Tb'])/(1/L['U']+ro*math.log(ro/ri)/k((To+Ti)/2)+ro/ri/L['hc']); To=L['Taw']-q/L['U']; Ti=L['Tb']+q*ro/ri/L['hc']
    th=np.linspace(0,math.pi/2,2001); f=np.trapezoid(np.sqrt(np.maximum(np.cos(th),0)),th)/(math.pi/2)     # wall drop averaged over the exposed quarter: a ring cannot bend locally
    e=lambda T:C.ip(T,X['Ta'],X['a'])*(T-C.T0); E=lambda T:C.ip(T,X['T'],X['E'])
    mem=(L['pc']*ri-L['pg']*ro)/t; de=e(To)-e(Ti); Em=E((To+Ti)/2); bend=Em*de*f/2/(1-nu); full=Em*de/2/(1-nu)
    out={}
    for n,T,s,sr in (('outer',To,-1,-L['pg']),('inner',Ti,1,-L['pc'])):
        h=mem+s*bend; ax=nu*(h+sr)-E(T)*e(T); out[n]=dict(T=T,hoop=h/1e6,axial=ax/1e6,vm=(.5*((h-ax)**2+(ax-sr)**2+(sr-h)**2))**.5/1e6)
    out.update(membrane_hoop=mem/1e6,q_MW=q/1e6,bend_if_uniform=full/1e6,exposure_average=float(f),wall_drop_K=To-Ti,yield_outer=C.ip(To,X['Ty'],X['sy'])/1e6,yield_inner=C.ip(Ti,X['Ty'],X['sy'])/1e6,mech_strain_axial=e(To)); return out
def misc(avg_hoop):
    b=C.blade_loads(); M=C.R41; su=float(C.ip(700,M['Ty'],M['su'])); pit=2*math.pi*(C.RT-.4*IN)/C.NB; neck=.48*pit*C.BW; post=.42*pit*C.BW
    mpost=M['rho']*post*.85*IN; Fpost=b['rim']+mpost*C.OMEGA**2*(C.RIM+.4*IN)
    r=dict(blade_root_neck_MPa=b['rim']/neck/1e6,disc_post_neck_MPa=Fpost/post/1e6,burst_speed_ratio=math.sqrt(.85*su/1e6/avg_hoop),burst_rpm=5492*math.sqrt(.85*su/1e6/avg_hoop),blade_pull_N=b['rim'],blade_pull_lbf=b['rim']/4.4482216)
    # jacket around the combustion zone: measured OD 41.2 +/-0.7 in; inside = 39 in bore + two tube widths
    Ri=(39/2)*IN+2*C.tube_load()['ro']*0+2*math.pi*(39/2*IN)/178/(1-math.pi/178); t=41.2/2*IN-Ri; p=v('pc_injector')*PSI
    r.update(jacket_thickness_in=t/IN,jacket_hoop_MPa=p*Ri/t/1e6,jacket_hoop_ksi=p*Ri/t/C.KSI,jacket_min_thickness_in_at_yield=p*Ri/(C.X['sy'][0])/IN)
    from regen import mach
    M3=mach(3.,1.222,True); p3=v('pc_stag')*PSI*(1+.111*M3**2)**(-1.222/.222); s=4.7*IN; F=(p3-0)*r_eps(3)*s
    r.update(band_p_wall_psi_at_3to1=p3/PSI,band_tension_lbf_at_3to1=F/4.4482216,band_area_in2_needed_at_yield=F/C.X['sy'][0]/IN**2); return r
if __name__=='__main__':
    import json; print(json.dumps(tube(),indent=1,default=float)); print(json.dumps(misc(231.),indent=1,default=float))
