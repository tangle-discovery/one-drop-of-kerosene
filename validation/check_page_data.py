"""The page plays stored numbers. This works them out again from source, in a temporary copy, and compares every one.
start-up and balance <- analysis/balance; cooling <- analysis/thermal/export_web.py; the drop's journey <- analysis/drop/drop.py.
The gas field (analysis/gas/web.json) takes hours to make and is not redone here; check_gas.py covers its headline numbers on small grids."""
import json,math,os,pathlib,shutil,subprocess,sys,tempfile
R=pathlib.Path(__file__).resolve().parents[1]; bad=0
JOBS=[('start-up','analysis/balance/start.py','analysis/balance/start.json'),('balance','analysis/balance/balance.py','analysis/balance/results.json'),
      ('cooling','analysis/thermal/export_web.py','analysis/thermal/web.json'),("the drop's journey",'analysis/drop/drop.py','analysis/drop/drop.json')]
def diff(a,b,at=''):
    """-> numbers compared, list of (relative difference, place)"""
    if isinstance(a,dict) and isinstance(b,dict):
        n,o=0,[(math.inf,f'{at}/{k} is only on one side') for k in set(a)^set(b)]
        for k in set(a)&set(b): m,p=diff(a[k],b[k],f'{at}/{k}'); n+=m; o+=p
        return n,o
    if isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b): return 1,[(math.inf,f'{at} has {len(a)} entries, stored {len(b)}')]
        if a and all(type(x) in(int,float) for x in a+b):    # a column of numbers: differences against its own size
            s=max(map(abs,b)) or 1; e,i=max((abs(x-y)/s,i) for i,(x,y) in enumerate(zip(a,b))); return len(a),[(e,f'{at}[{i}]')]
        n,o=0,[]
        for i,(x,y) in enumerate(zip(a,b)): m,p=diff(x,y,f'{at}[{i}]'); n+=m; o+=p
        return n,o
    if type(a) in(int,float) and type(b) in(int,float): return 1,[(abs(a-b)/max(abs(a),abs(b),1e-9),at)]
    return 0,([] if a==b else [(math.inf,f'{at}: {str(a)[:40]} now, stored {str(b)[:40]}')])
with tempfile.TemporaryDirectory() as t:
    keep=subprocess.run(['git','ls-files','spec.py','analysis','validation','tolerances','cad/out/*.json','page/ride.config.json'],cwd=R,capture_output=True,text=True).stdout.split('\n')+['analysis/thermal/n_dodecane_9MPa_nist.txt']     # that one is fetched by get_nist.sh and never committed
    procs=[]
    for i,(n,s,o) in enumerate(JOBS):      # each in its own copy, so all run at once and each starts from the stored inputs
        T=pathlib.Path(t)/str(i)
        for f in keep:
            if f and (R/f).is_file(): (T/f).parent.mkdir(parents=True,exist_ok=True); shutil.copy(R/f,T/f)
        (T/o).unlink(missing_ok=True); procs.append((n,o,T,subprocess.Popen([sys.executable,str(T/s)],cwd=T,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True)))
    for n,o,T,p in procs:
        e=p.communicate(timeout=400)[1]
        if p.returncode or not (T/o).exists(): bad+=1; print(f"FAIL page data: {n} did not run: {(e.strip().splitlines() or ['no result written'])[-1][:160]}"); continue
        k,d=diff(json.loads((T/o).read_text()),json.loads((R/o).read_text())); w=max(d,default=(0,'')); ok=w[0]<=2e-3; bad+=not ok
        print(f"{'ok  ' if ok else 'FAIL'} page data: {n}, {k:,} numbers follow from source; largest change {100*w[0]:.3g} %{'' if ok else ' at '+w[1]}",flush=True)
sys.exit(bad>0)
