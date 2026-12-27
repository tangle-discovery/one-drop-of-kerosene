"""The rows a visitor meets: complete, checked by somebody other than the finder, short enough to read, and pointing at files that exist."""
import json,pathlib,sys
R=pathlib.Path(__file__).resolve().parents[1]; bad=0
P={'inlet','inducer','impeller','volute','duct','valve','manifold','slot','tube down','turn','tube up','injector','groove','doublet','fire','throat','nozzle','plume','outside'}; K={'craft','settled','disputed','lost','open'}
L=[json.loads(l) for l in open(R/'frontier.jsonl') if l.strip()]
for r in L:
    e=[f for f in ('id','claim','who','when','how','physics','story','searched','checked') if not r.get(f)]
    if r['kind'] not in K: e.append('kind')
    if r['place'] not in P: e.append('place')
    if len(r['story'].split())>45: e.append(f"story {len(r['story'].split())} words")
    for q in [r['source'],*r.get('also',[]),*[s['source'] for s in r.get('sides',[])]]: e+=[f'source without {f}' for f in ('title','url','page','words') if not q.get(f) and not (f=='words' and q.get('page')=='photograph')]
    if r['kind']=='disputed' and sum(bool(s.get('side') and s.get('case')) for s in r.get('sides',[]))<2: e.append('needs both sides')
    if r['kind']=='open': e+=[f for f in ('tried','stopped','settles') if not r.get(f)]
    if r['model']['says'] not in ('agrees','disagrees','cannot say'): e.append('model says')
    if r['model'].get('file') and not (R/r['model']['file']).exists(): e.append('no file '+r['model']['file'])
    bad+=bool(e); print('FAIL' if e else 'ok  ','frontier:',r['id'],'; '.join(e))
n=len(L); ids=len({r['id'] for r in L}); k={r['kind'] for r in L}
print('ok  ' if ids==n else 'FAIL',f'frontier: {n} rows, no two alike; kinds used: '+', '.join(sorted(k))); sys.exit(int(bool(bad) or ids!=n))
