"""Everything in this folder, from the thermal march to results.json. python run_all.py  (about 5 min on 2 cores)"""
import json, os, subprocess, sys, math, common as C
os.environ.setdefault('F1_WORK','/tmp/f1work'); os.makedirs(os.environ['F1_WORK'],exist_ok=True); W=os.environ['F1_WORK']
import tube_ccx, disc_ccx, blade_ccx, disc_hand, hand
FEM=os.environ.get('FEM_PYTHON',sys.executable)
def inputs():
    L=C.tube_load(); L['X']=C.X; L['T0']=C.T0; json.dump(L,open(C.HERE+'/tube_load.json','w'),indent=1); b=C.blade_loads(); s=b['sec']; x,y1,y2=blade_ccx.outline(12)
    json.dump(dict(prof=C.PROF,M=C.R41,T0=C.T0,omega=C.OMEGA,p=float(b['rim']*C.NB/(2*math.pi*C.RIM*C.hdisc(C.RIM)))),open(C.HERE+'/disc_load.json','w'),indent=1)
    json.dump(dict(lower=[[float(a),float(c)] for a,c in zip(x,y1)],upper=[[float(a),float(c)] for a,c in zip(x,y2)],r0=C.RT,H=C.H,c=C.BW,E=C.A713['E'],nu=.3,rho=C.A713['rho'],omega=C.OMEGA,F_sh=float(b['F_sh']),pg=float(b['F_tan']/(C.BW*C.H)),yedge=float(-s['yc']),ymid=float(s['ytop'])),open(C.HERE+'/blade_load.json','w'),indent=1)
def fem(f,*a):
    env={k:v for k,v in os.environ.items() if k!='LD_LIBRARY_PATH'}; r=subprocess.run([FEM,f'{C.HERE}/{f}.py',*map(str,a)],env=env,capture_output=True,text=True)
    if r.returncode: raise RuntimeError(r.stderr[-1500:])
    return json.load(open(f'{W}/{f}.json'))
def tube_c(a,b): L=C.tube_load(); X,S=tube_ccx.deck(L,a,b,False,f'te{a}'); return tube_ccx.crown(X,S,L)
def main():
    inputs(); r=dict(tube=dict(hand=hand.tube(),ccx={f'{a}x{b}':tube_c(a,b) for a,b in ((24,2),(48,3),(96,6))},fenics=fem('tube_fenics',2,4,8)),
      disc=dict(hand_uniform=disc_hand.uniform(),hand=disc_hand.march(1000),ccx={f'{a}x{b}':disc_ccx.run(a,b) for a,b in ((20,2),(40,4),(80,8))},fenics=fem('disc_fenics',.012,.006,.003),ccx_no_gradient=disc_ccx.run(40,4,thermal=False),ccx_109_blades=disc_ccx.run(40,4,nb=109)),
      blade=dict(hand_root=blade_ccx.hand(0),hand=blade_ccx.hand(),ccx={str(a):blade_ccx.run(*a) for a in ((6,1,10),(10,2,10),(20,3,20))},fenics=fem('blade_fenics',.008,.005,.0035)))
    r['misc']=hand.misc(r['disc']['ccx']['80x8']['avg_hoop'])
    import tube_plastic as P; r['plastic']={}
    for a,b in ((24,2),(48,4)):
        o=P.run(a,b); o['life_universal_slopes']=P.life(o['outer']['range_cycle'],C.ip(797,C.X['Ty'],C.X['su']),C.ip(797,C.X['T'],C.X['E']),C.ip(797,C.X['Ty'],C.X['RA'])); r['plastic'][f'{a}x{b}']=o
    t,d,b=r['tube'],r['disc'],r['blade']; T3=lambda k,j:dict(hand=t['hand'][k][j],calculix=t['ccx']['96x6'][k][j],fenicsx=t['fenics']['8'][k][j]); D3=lambda k:dict(hand=d['hand'][k],calculix=d['ccx']['80x8'][k],fenicsx=d['fenics']['0.003'][k])
    r['web']=dict(units='MPa',tube_crown_outer_vm_elastic=T3('outer','vm'),tube_crown_outer_hoop=T3('outer','hoop'),tube_crown_inner_hoop=T3('inner','hoop'),tube_crown_membrane_hoop=dict(hand=t['hand']['membrane_hoop'],calculix=t['ccx']['96x6']['membrane_hoop'],fenicsx=t['fenics']['8']['membrane_hoop']),tube_yield_at_crown=t['hand']['yield_outer'],
      tube_plastic_strain_first_start=r['plastic']['48x4']['outer']['peeq'][0],tube_strain_range_per_start=r['plastic']['48x4']['outer']['range_cycle'],disc_bore_hoop=D3('bore_hoop'),disc_average_hoop=D3('avg_hoop'),disc_rim_growth_mm=D3('rim_growth_mm'),disc_burst_speed_ratio=r['misc']['burst_speed_ratio'],
      blade_035_span_max=dict(hand=b['hand']['max_zz'],calculix=b['ccx']['(20, 3, 20)']['max_zz'],fenicsx=b['fenics']['0.0035']['max_zz']),blade_root_nominal_hand=b['hand_root']['max_zz'],blade_pull_N=r['misc']['blade_pull_N'],jacket_hoop_hand=r['misc']['jacket_hoop_MPa'])
    json.dump(r,open(C.HERE+'/results.json','w'),indent=1,default=float); print(json.dumps(r['web'],indent=1,default=float)); print(json.dumps(r['misc'],indent=1,default=float)); print(json.dumps(t['hand'],indent=1,default=float)); print(json.dumps(r['plastic']['48x4'],default=float))
if __name__=='__main__': main()
