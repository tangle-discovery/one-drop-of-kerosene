"""Reruns the structural headline numbers on the middle meshes (hand, CalculiX, FEniCSx) and the tolerance stack; exits 1 on >1 % drift.
The cyclic plastic run (about 1 min) is only rerun with --full."""
import json, os, sys, subprocess, tempfile
H=os.path.dirname(os.path.abspath(__file__)); W=tempfile.mkdtemp(); os.environ['F1_WORK']=W; sys.path.insert(0,H)
ref=json.load(open(H+'/results.json')); tref=json.load(open(H+'/../../tolerances/results.json')); import common as C, run_all as A, hand, disc_hand, disc_ccx, blade_ccx; bad=0
def cmp(n,a,b,tol=.01):
    global bad; a,b=float(a),float(b); e=abs(a-b)/max(abs(b),1e-12); ok=e<=tol; bad+=not ok; print(f"{'ok  ' if ok else 'DRIFT'} {n:44s} now {a:12.5g} stored {b:12.5g} {100*e:6.2f} %")
A.inputs(); env={k:v for k,v in os.environ.items() if k!='LD_LIBRARY_PATH'}
fe={f:subprocess.Popen([A.FEM,f'{H}/{f}.py',a],env=env,stdout=subprocess.DEVNULL) for f,a in (('tube_fenics','4'),('disc_fenics','0.006'))}
t=hand.tube(); cmp('tube outer vM, hand',t['outer']['vm'],ref['tube']['hand']['outer']['vm']); c=A.tube_c(48,3)
for k in ('outer','inner'): cmp(f'tube {k} vM, CalculiX',c[k]['vm'],ref['tube']['ccx']['48x3'][k]['vm']); cmp(f'tube {k} hoop, CalculiX',c[k]['hoop'],ref['tube']['ccx']['48x3'][k]['hoop'])
cmp('disc bore hoop, hand',disc_hand.march(1000)['bore_hoop'],ref['disc']['hand']['bore_hoop']); d=disc_ccx.run(40,4)
for k in ('bore_hoop','avg_hoop','rim_growth_mm'): cmp('disc '+k+', CalculiX',d[k],ref['disc']['ccx']['40x4'][k])
cmp('blade 0.35 span, hand',blade_ccx.hand()['max_zz'],ref['blade']['hand']['max_zz']); cmp('blade 0.35 span, CalculiX',blade_ccx.run(10,2,10)['max_zz'],ref['blade']['ccx']['(10, 2, 10)']['max_zz'])
m=hand.misc(ref['disc']['ccx']['80x8']['avg_hoop']); [cmp(k,m[k],ref['misc'][k]) for k in ('jacket_hoop_MPa','burst_rpm','blade_pull_N')]
for f,p in fe.items():
    if p.wait(): print('FAILED',f); bad+=1; continue
    r=list(json.load(open(f'{W}/{f}.json')).values())[0]
    if f[0]=='t': cmp('tube outer vM, FEniCSx',r['outer']['vm'],ref['tube']['fenics']['4']['outer']['vm']); cmp('tube inner hoop, FEniCSx',r['inner']['hoop'],ref['tube']['fenics']['4']['inner']['hoop'])
    else: cmp('disc bore hoop, FEniCSx',r['bore_hoop'],ref['disc']['fenics']['0.006']['bore_hoop'])
f=A.fem('blade_fenics',.005); cmp('blade 0.35 span, FEniCSx',f['0.005']['max_zz'],ref['blade']['fenics']['0.005']['max_zz'])
old={k:tref[k] for k in tref}; subprocess.run([sys.executable,H+'/../../tolerances/stack.py'],stdout=subprocess.DEVNULL,check=True); new=json.load(open(H+'/../../tolerances/results.json'))
cmp('thrust stack, 3 sigma %',new['thrust']['rss3_pct'],old['thrust']['rss3_pct']); cmp('tip clearance, 3 sigma low, in',new['clearance']['rss3_in'][0],old['clearance']['rss3_in'][0])
if '--full' in sys.argv:
    import tube_plastic as P; o=P.run(24,2); cmp('crown plastic strain, first start',o['outer']['peeq'][0],ref['plastic']['24x2']['outer']['peeq'][0]); cmp('crown strain range',o['outer']['range_cycle'],ref['plastic']['24x2']['outer']['range_cycle'])
sys.exit(1 if bad else 0)
