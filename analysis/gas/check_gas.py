"""Recomputes the headline gas numbers from source (small grids, under a minute) and fails on drift over 1 %.
python check_gas.py            compare with check_ref.json
                               and check web.json, the file the page draws, against sources it does not share (check_web.py)
python check_gas.py --prove    also raise each number array of web.json by 3 % in memory, one at a time, and fail if any would go unnoticed
python check_gas.py --store    write check_ref.json (do this only after a deliberate change, and say so in decisions.jsonl)"""
import sys,os,json,time,multiprocessing,numpy as np
import check_web, combustion, spec, geom, moc, nozzle_fv as N
from gasmodel import Gas
from run_all import film_nozzle, summary; from hand import hand
HERE=os.path.dirname(os.path.abspath(__file__)); FN=HERE+'/check_ref.json'
def small_grid(_=0):
    r,dr,(x0,x1),_=geom.wall(); s=N.solve(48,16,Gas(),r,x0,x1,n=2500,tol=1e-6); return s.W,s.FI,s.FJ      # thrust is summed from the face fluxes
def compute():
    pool=multiprocessing.get_context('fork').Pool(1); job=pool.apply_async(small_grid)      # the two flow solutions side by side: same numbers, less waiting
    c=combustion.main(write=False); gas=Gas(); r,dr,(x0,x1),_=geom.wall()
    def go(f,df): o=moc.march(gas,f,df,x1,40); return o['x'],o['pw'],o['F_wall'],o
    q,line,mo,_=film_nozzle(gas,go,r,x1); R=summary(q,gas); X,Y=N.grid(48,16,r,x0,x1); W,FI,FJ=job.get(); pool.terminate(); s=N.Solver(X,Y,gas,W[2:-2,2:-2],N.inflow(gas)); s.W[:]=W; s.FI[:]=FI; s.FJ[:]=FJ
    compute.ref=lambda:check_web.Ref(gas,s,mo,line,x0,x1,r)
    return dict(T_chamber_K=c['chamber']['T_K'],cstar_shifting_fts=c['shifting']['cstar_fts'],cstar_frozen_fts=c['frozen']['cstar_fts'],eta_cstar=c['eta_cstar_shifting'],isp_vac_shifting_s=c['shifting']['isp_vac'],
      isp_vac_frozen_s=c['frozen']['isp_vac'],moc40_F_vac_lbf=R['F_vac_lbf'],moc40_F_sl_lbf=R['F_sl_lbf'],moc40_film_lbf=R['F_film']/spec.LBF,fv48_F_vac_nofilm_lbf=N.thrust(s)[0]/spec.LBF,fv48_Cd=N.thrust(s)[1]/(gas.q1d()[0]*np.pi*r(0)**2),moc40_p_wall_exit_psia=R['p_wall_exit_psia'],hand_F_vac_lbf=hand()['F_vac_lbf'])
if __name__=='__main__':
    t=time.time(); v=compute()
    if '--store' in sys.argv: json.dump(v,open(FN,'w'),indent=1); print('stored',v); sys.exit(0)
    ref=json.load(open(FN)); bad=0
    for k,x in v.items(): d=x/ref[k]-1; f=abs(d)>.01; bad+=f; print(f'{"DRIFT" if f else "ok":5s} {k:26s} {x:14.4f} ref {ref[k]:14.4f} {100*d:+.3f} %')
    web=json.load(open(sys.argv[sys.argv.index('--web')+1] if '--web' in sys.argv else HERE+'/web.json')); R=compute.ref(); w=check_web.check(web,R,print); bad+=len(w)
    if '--prove' in sys.argv and not w:
        n,missed,al=check_web.prove(web,R); print(f'raised by 3 %: {n} arrays one at a time, {len(missed)} unnoticed {missed}; all together: {len(al)} checks go red'); bad+=len(missed)+(not al)
    print(f'{bad} wrong, {time.time()-t:.0f} s'); sys.exit(1 if bad else 0)
