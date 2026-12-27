"""Checks the checks. Changes one number at a time in throwaway copies of the last commit and asks whether the matching check goes red.
   python validation/mutate.py [word in the name of a case]     about five minutes for all; exits 1 if a change went unnoticed"""
import subprocess,json,os,re,shutil,sys,concurrent.futures as cf
import tempfile
M=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); W=tempfile.mkdtemp()+'/'; D='validation/check_page_data.py'; quiet=0
def sub(f,a,b):
    def g(d):
        s=open(d+f).read(); assert s.count(a)>=1,(f,a); open(d+f,'w').write(s.replace(a,b,1))
    return g
def js(f,fn):
    def g(d):
        q=json.load(open(d+f)); fn(q); json.dump(q,open(d+f,'w'))
    return g
def scale_start(q):
    i=q['cols'].index('rpm')
    for r in q['rows']: r[i]*=1.02
def scale_web(q):
    def w(o):
        if isinstance(o,dict): return {k:w(v) for k,v in o.items()}
        if isinstance(o,list): return [w(v) for v in o]
        return o*1.03 if isinstance(o,float) else o
    n=w(q); q.clear(); q.update(n)
def drop(q): q['stages']['throat']['true_s']*=1.1; q['stages']['impeller']['true_s']*=1.1
def mass(d):
    L=open(d+'cad/masses.csv').read().split('\n'); c=L[2].split(','); c[3]=str(float(c[3])*1.05); L[2]=','.join(c); open(d+'cad/masses.csv','w').write('\n'.join(L))
B,G,T,S,N,K,C,F=['analysis/balance/check_balance.py','analysis/gas/check_gas.py','analysis/thermal/check_thermal.py','analysis/structure/check_structure.py','analysis/sound/check_sound.py','tolerances/check_stack.py','cad/check_cad.py','validation/check_frontier.py']
CASES=[('rotor inertia 29.5 to 31',sub('analysis/balance/start.py','I_ROT=29.5','I_ROT=31.0'),[B]),('oxygen pump head +2 %',sub('analysis/balance/balance.py','headfit(3166.','headfit(3229.'),[B,D]),
 ('page start.json: rpm +2 %',js('analysis/balance/start.json',scale_start),[D]),('page drop.json: times +10 %',js('analysis/drop/drop.json',drop),[D]),('page thermal web.json +3 %',js('analysis/thermal/web.json',scale_web),[D]),('page gas web.json +3 %',js('analysis/gas/web.json',scale_web),[G]),
 ('page balance results.json +3 %',js('analysis/balance/results.json',scale_web),[D]),('fuel heat capacity .91 to .95',sub('analysis/thermal/regen.py','CP_RATIO=0.91','CP_RATIO=0.95'),[T]),('blade work share .65 to .68',sub('analysis/structure/common.py','F=.65*','F=.68*'),[S]),
 ('chamber note 500 to 460',sub('analysis/sound/sound.py','CHAMBER_NOTE=500.','CHAMBER_NOTE=460.'),[N]),('blade tip clearance part .005 to .007',sub('tolerances/stack.py',"machined',.005","machined',.007"),[K]),
 ('one part 5 % heavier',mass,[C]),('nozzle throat curve .382 to .60',sub('analysis/gas/geom.py','RD=0.382','RD=0.60'),[G]),('story at a place that is not there',sub('frontier.jsonl','"place": "throat"','"place": "thraot"'),[F])]
def run(c):
    n,f,ck=c; d=W+re.sub(r'\W+','_',n)+'/'; shutil.rmtree(d,ignore_errors=True); subprocess.run(['git','clone','-q','--shared',M,d],check=True)
    try: f(d)
    except Exception as e: shutil.rmtree(d); return n,'COULD NOT CHANGE IT: '+repr(e)[:120]
    red=[]
    for k in ck:
        r=subprocess.run([sys.executable,k],cwd=d,capture_output=True,text=True,timeout=400)
        if r.returncode: red.append(os.path.basename(k)+(' (crash: '+r.stderr.strip().split('\n')[-1][:90]+')' if 'Traceback' in r.stderr else ''))
    shutil.rmtree(d); return n,('red: '+', '.join(red)) if red else 'NOBODY NOTICED  (asked '+', '.join(map(os.path.basename,ck))+')'
pick=[c for c in CASES if all(w in c[0] for w in sys.argv[1:])]
with cf.ThreadPoolExecutor(2) as ex:
    for f in cf.as_completed([ex.submit(run,c) for c in pick]): n,r=f.result(); quiet+=not r.startswith('red'); print(f'{n:40s} {r}',flush=True)
shutil.rmtree(W,ignore_errors=True); print(f'{len(pick)-quiet} of {len(pick)} changes were noticed'); sys.exit(quiet>0)
