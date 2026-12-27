"""Recomputes the thermal headline numbers and the outside-data errors from source; exits 1 if any moved more than 1 %."""
import json, os, sys, runpy, io, contextlib
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import regen as R
ref=json.load(open(H+'/results.json')); bad=0
def cmp(n,a,b,tol=.01):
    global bad; e=abs(a-b)/max(abs(b),1e-12); ok=e<=tol; bad+=not ok; print(f"{'ok  ' if ok else 'DRIFT'} {n:44s} now {a:12.5g} stored {b:12.5g} {100*e:6.2f} %")
s=R.calibrate(); cmp('carbon multiplier for 975 F',s,ref['soot_multiplier'])
for c,kw in dict(calibrated=dict(soot=s),bartz_soot={},clean_bartz=dict(soot=0),cal_flat_tubes=dict(soot=s,flat=1)).items():
    h=R.march(**kw)['head']
    for k in ('q_throat','Twg_max','Q_total','T_out','dp_fric','dp_total'): cmp(c+' '+k,h[k],ref['cases'][c][k])
x=R.volume(); cmp('jacket volume, round tubes, gal',(x['total']+x['inlet_ring']+x['return_ring'])/.003785412,ref['jacket_volume']['round']['total_gal'])
V=R.ROOT+'/validation/thermal'; old=json.load(open(V+'/results.json'))
with contextlib.redirect_stdout(io.StringIO()): new=runpy.run_path(V+'/validate.py')['out']
cmp('air nozzle throat error +1',1+new['air']['throat'],1+old['air']['throat']); cmp('air nozzle mean abs error',new['air']['mean_abs'],old['air']['mean_abs'])
for i,(a,b) in enumerate(zip(new['rp1']['clean_throat'],old['rp1']['clean_throat'])): cmp(f'LOX/RP-1 throat error +1, run {i+1}',1+a,1+b)
sys.exit(1 if bad else 0)
