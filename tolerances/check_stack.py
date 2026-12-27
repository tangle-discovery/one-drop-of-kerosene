"""Reruns the tolerance stacks and exits 1 if a headline number moved more than 1 % (1 in 100 is above the Monte Carlo noise)."""
import json, os, runpy, sys, io, contextlib
H=os.path.dirname(os.path.abspath(__file__)); P=H+'/results.json'; txt=open(P).read(); a=json.loads(txt); bad=0
try:
    with contextlib.redirect_stdout(io.StringIO()): runpy.run_path(H+'/stack.py',run_name='__main__')
    b=json.load(open(P))
finally: open(P,'w').write(txt)
for s,k in (('thrust','worst_pct'),('thrust','rss3_pct'),('thrust','mc_3s_pct'),('thrust','staging_m_s_3s_one_engine'),('clearance','worst_case_in'),('clearance','rss3_in')):
    for x,y in zip(*[(q if isinstance(q,list) else [q]) for q in (b[s][k],a[s][k])]):
        ok=abs(x-y)<=.01*abs(y)+1e-12; bad+=not ok; print('ok  ' if ok else 'DRIFT',s,k,f'now {x:.5g} stored {y:.5g}')
sys.exit(1 if bad else 0)
