#!/usr/bin/env python
"""CAD checks.   python cad/check_cad.py            the stored exports against spec.py and against each other; seconds, no CAD kernel
               python cad/check_cad.py --full     also the two slow ones below, 3 processes, many minutes on a busy machine (or name one: overlap, rebuild)

overlap: does any named part cut into another? Points on every part's surface are tested against every part they come near; where one lies more
         than DEEP inside another, the common volume is computed exactly -> out/interference.csv. Bolt heads are skipped; of repeated tubes and
         blades every 8th is tested. A crossing narrower than the spacing of the points can be missed.
rebuild: throat area +/-5 %, exit length +/-10 %, turbopump +100 mm. Only parts that read a changed dimension are rebuilt (f1.py records what each
         part reads). Each must build, be a valid solid of positive volume and keep its number of solids -> out/rebuild.json"""
import sys,os,json,time,csv,itertools
from dataclasses import replace,fields
import multiprocessing as mp
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
I=25.4
def kernel():
    global f1,P,PARTS
    import f1; from f1 import P,PARTS
DEEP=.4; LIMIT=1000.; NPTS=500      # mm, mm3, points per solid
CASES={'throat area +5%':dict(area_throat=1.05),'throat area -5%':dict(area_throat=.95),'exit length +10%':dict(z_exit=1.1),'exit length -10%':dict(z_exit=.9),'turbopump +100 mm':dict(tp_x=100)}
SH=None
def load(n):
    r=dict(json.load(open(HERE+'/out/parts.json'))[n])
    if 'locs' in r: r['locs']=r['locs'][::8]
    return [s for s in f1.placed(n,r) if not f1._bolt(s)]
def prep(n):
    """per solid: box and points spread over its surface"""
    o=[]; rng=np.random.default_rng(1)
    for s in SH[n]:
        b=s.bounding_box(); m=f1.mesh([s],1,.35); v,N,t=m[0]*1000.,m[1],m[2]; c=v[t]; a=np.linalg.norm(np.cross(c[:,1]-c[:,0],c[:,2]-c[:,0]),axis=1); k=rng.choice(len(t),NPTS,p=a/a.sum())
        flat=np.abs(N[t[k]]-N[t[k]][:,:1]).max((1,2))<1e-3; w=np.where(flat[:,None],rng.dirichlet((1,1,1),NPTS),np.eye(3)[rng.integers(0,3,NPTS)])      # inside a flat facet, or at a corner of a curved one: always on the true surface
        o.append(((b.min.X,b.min.Y,b.min.Z,b.max.X,b.max.Y,b.max.Z),np.einsum('ni,nij->nj',w,c[k])))
    return n,o
INFO=None
def near(a,b): return all(a[i]<b[i+3]-DEEP and b[i]<a[i+3]-DEEP for i in range(3))
def pair(ab):
    """which solids of a and b cut into each other, and how deep the deepest tested point lies: [(i,j,depth mm,point)]"""
    from build123d import Compound; from OCP.BRepClass3d import BRepClass3d_SolidClassifier; from OCP.gp import gp_Pnt; from OCP.TopAbs import TopAbs_IN; from OCP.BRepExtrema import BRepExtrema_DistShapeShape; from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    a,b=ab; hits=[]; t=time.process_time()
    for (i,(ba,pa)),(j,(bb,pb)) in itertools.product(enumerate(INFO[a]),enumerate(INFO[b])):
        if not near(ba,bb): continue
        best=(0,None)
        for q,box,s in ((pa,bb,SH[b][j]),(pb,ba,SH[a][i])):
            q=q[np.all((q>np.array(box[:3])+DEEP)&(q<np.array(box[3:])-DEEP),axis=1)][:200]
            if not len(q): continue
            c=BRepClass3d_SolidClassifier(s.wrapped); inside=[]
            for x in q:
                c.Perform(gp_Pnt(*map(float,x)),1e-3)
                if c.State()==TopAbs_IN: inside.append(x)
            if not inside: continue
            sh=Compound(children=[Compound(q.wrapped) for q in s.shells()]).wrapped if len(s.shells())>1 else s.shell().wrapped      # a hollow solid has several skins
            for x in inside[::max(1,len(inside)//6)]:
                d=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float,x))).Vertex(),sh).Value()
                if d>best[0]: best=(d,x)
        if best[0]>DEEP: hits.append((i,j,best[0],[round(float(w)/I,1) for w in best[1]]))
    return a,b,hits,time.process_time()-t
def common(q):
    a,b,i,j=q; t=time.process_time()
    try: k=SH[a][i]&SH[b][j]; v=sum(x.volume for x in k.solids()) if k is not None else 0.
    except Exception: v=None
    return a,b,v,time.process_time()-t
def overlap(procs=3,first=()):
    """finished pairs are kept in out/brep/overlap.json and used again until one of the two parts changes, so a stopped run goes on where it was"""
    global SH,INFO
    t=time.time(); say=lambda *q: print(f'{time.time()-t:5.0f}s',*q,flush=True); SH={n:load(n) for n in PARTS}; say('loaded',sum(map(len,SH.values())),'solids')
    R=json.load(open(HERE+'/out/parts.json')); key=lambda a,b: '|'.join(f"{n}:{R[n]['vol']!r}:{R[n]['bb']}" for n in (a,b)); fn=HERE+'/out/brep/overlap.json'; kept=json.load(open(fn)) if os.path.exists(fn) else {}
    with mp.get_context('fork').Pool(procs) as pool: INFO=dict(pool.imap_unordered(prep,PARTS))
    todo=[(a,b) for a,b in itertools.combinations(PARTS,2) if any(near(x[0],y[0]) for x in INFO[a] for y in INFO[b])]; D={q:kept[key(*q)] for q in todo if key(*q) in kept}
    def save():
        json.dump({key(*q):v for q,v in D.items()},open(fn+'.tmp','w')); os.replace(fn+'.tmp',fn)
        rows=sorted(((a,b,v['mm3'],v['failed'],v['where'],round(v['depth'],2),v['solids']) for (a,b),v in D.items() if v['solids']),key=lambda r:-(r[2] if r[2] is not None else 1e12))
        with open(HERE+'/out/interference.csv','w',newline='') as f:
            w=csv.writer(f); w.writerow(['part_a','part_b','overlap_mm3','boolean_failures','where_in','depth_mm','solids']); w.writerows([a,b,'not computed' if v is None else round(v,1),e,c,d,n] for a,b,v,e,c,d,n in rows)
            w.writerow(['# tested',f'{len(D)} of {len(todo)} neighbouring pairs','','','','','']); [w.writerow(['# not tested',*q,'','','','']) for q in todo if q not in D]
        return rows
    left=sorted([q for q in todo if q not in D],key=lambda q:len(INFO[q[0]])*len(INFO[q[1]])); want=[set(q.split('+')) for q in first]; left.sort(key=lambda q:set(q) not in want)      # small ones first, after any asked for by name
    say('points spread;',len(todo),'pairs of parts come near each other,',len(D),'known from an earlier run'); save(); hits={}
    with mp.get_context('fork').Pool(procs) as pool:
        for n,(a,b,h,c) in enumerate(pool.imap_unordered(pair,left),1):
            m=max(h,key=lambda q:q[2]) if h else (0,0,0,None); D[a,b]=dict(mm3=None if h else 0,failed=0,where=m[3],depth=m[2],solids=len(h),cpu=round(c,1),ij=[q[:2] for q in h]); save()
            say(f'{len(D)}/{len(todo)} {a} into {b}: {len(h)} solids, deepest tested point {m[2]:.1f} mm at {m[3]} in' if h else f'{len(D)}/{len(todo)}',f'({c:.0f} cpu s)' if c>20 else '')
        for q,v in D.items():
            if v['mm3'] is None: hits[q]=[(*q,*ij) for ij in v['ij']]
        got={}
        for a,b,v,c in pool.imap_unordered(common,[x for q in hits.values() for x in q]):
            got.setdefault((a,b),[]).append(v)
            if len(got[a,b])==len(hits[a,b]): D[a,b]['mm3']=sum(x for x in got[a,b] if x is not None); D[a,b]['failed']=sum(x is None for x in got[a,b]); save(); say(f"volume {a} | {b}: {D[a,b]['mm3']/1000:.2f} cm3",'cut failed' if D[a,b]['failed'] else '')
    rows=save(); big=[r for r in rows if r[2]>LIMIT]; bad=[r for r in rows if r[3]]
    print(f'overlap: {len(todo)} neighbouring pairs, {len(big)} share more than {LIMIT/1000:.0f} cm3, {len(bad)} with a failed cut; {time.time()-t:.0f}s')
    for r in big: print(f'   {r[0]:20s} {r[1]:20s} {r[2]/1000:9.1f} cm3  at (in) {r[4]}')
    for r in bad: print('   cut failed:',r[0],r[1],r[3])
    return not big and not bad
def rebuild(procs=3):
    base=json.load(open(HERE+'/out/parts.json')); ok=True; log={}
    for c,ch in CASES.items():
        t=time.time(); p=P(); p=replace(p,**{k:getattr(p,k)+v if k=='tp_x' else getattr(p,k)*v for k,v in ch.items()}); names=[n for n in PARTS if set(ch)&set(base[n]['uses'])]; r=f1.build_all(p,names,web=False,procs=procs)
        e=[(n,(x['err'][:160] if 'err' in x else 'invalid solid')) for n,x in r.items() if 'err' in x or x['neg'] or not x['valid'] and base[n]['valid']]+[(n,f"solids {base[n]['nsol']} -> {x['nsol']}") for n,x in r.items() if 'err' not in x and x['nsol']!=base[n]['nsol']]
        known=[n for n,x in r.items() if 'err' not in x and not x['valid'] and not base[n]['valid']]
        cpu=sum(x['cpu'] for x in r.values()); ok&=not e; log[c]=dict(rebuilt=names,wall_s=round(time.time()-t),cpu_s=round(cpu),problems=e,flagged_in_the_base_model_too=known); print(f'rebuild {c:18s} {"ok  " if not e else "FAIL"} {len(names):2d} parts, {time.time()-t:4.0f}s wall, {cpu:4.0f}s cpu',*e,*(['already flagged in the base model:',*known] if known else []),flush=True)
        json.dump(log,open(HERE+'/out/rebuild.json','w'),indent=1)
    return ok
KNOWN={'lox-dome'}      # one face flagged by the kernel, see faults.md
def glb(fn):
    import struct
    b=open(fn,'rb').read(); n=struct.unpack('<I',b[12:16])[0]; g=json.loads(b[20:20+n]); B=b[28+n:]; out={}
    def acc(k):
        a=g['accessors'][k]; v=g['bufferViews'][a['bufferView']]; t={5120:'i1',5123:'u2',5125:'u4',5126:'f4'}[a['componentType']]; c=3 if a['type']=='VEC3' else 1; z=np.dtype(t).itemsize; r=np.ndarray((a['count'],c),t,B,v['byteOffset'],(v.get('byteStride',c*z),z)).astype(float); return r/65535 if a.get('normalized') and t=='u2' else r
    M={}
    for i in g['scenes'][0]['nodes']:
        nd=g['nodes'][i]; tri=0; V=[]; cnt=0
        for c in nd['children']:
            e=g['nodes'][c]; m=e['mesh']
            if m not in M: pr=g['meshes'][m]['primitives'][0]; M[m]=(acc(pr['attributes']['POSITION']),g['accessors'][pr['indices']]['count']//3)
            v=M[m][0]*np.array(e.get('scale',[1,1,1])); q=e.get('rotation')
            if q: a=2*np.arctan2(q[2],q[3]); v=v@np.array([[np.cos(a),np.sin(a),0],[-np.sin(a),np.cos(a),0],[0,0,1]])
            V.append(v+np.array(e.get('translation',[0,0,0]))); tri+=M[m][1]; cnt+=1
        out[nd['name']]=dict(tri=tri,n=cnt,v=np.concatenate(V)/.0254)
    return out,len(g['meshes'])
def stored():
    import re,math,spec
    t=time.time(); bad=[]; n=0; O=HERE+'/out/'; S=lambda k:spec.P[k]['v'] if isinstance(spec.P[k],dict) and 'v' in spec.P[k] else spec.v(k)
    def ok(name,got,want,tol):
        nonlocal n; n+=1; good=abs(got-want)<=tol; print(f'  {"ok  " if good else "FAIL"} {name:46s} {got:10.3f}  wanted {want:10.3f} +/-{tol:g}')
        if not good: bad.append(name)
    def yes(name,q,why=''):
        nonlocal n; n+=1; print(f'  {"ok  " if q else "FAIL"} {name} {why if not q else ""}'); 
        if not q: bad.append(name)
    src=open(HERE+'/f1.py').read(); ids=re.findall(r"^'([a-z0-9-]+)':\(",src[src.index('PARTS={'):],re.M); R=json.load(open(O+'parts.json')); core,m1=glb(O+'f1_core.glb'); rest,m2=glb(O+'f1_rest.glb'); G={**core,**rest}
    yes('every part of f1.py is in parts.json and in the web model',set(ids)==set(R) and set(ids)<=set(G),sorted(set(ids)^set(R)|set(ids)-set(G)))
    yes('all volumes positive',all(r['vol']>0 for r in R.values())); inv={k for k,r in R.items() if not r['valid']}; yes('no invalid solid beyond the known one',inv<=KNOWN,inv-KNOWN)
    ok('core triangles',sum(q['tri'] for q in core.values()),0,100000); ok('all triangles',sum(q['tri'] for q in G.values()),0,180000); ok('meshes',m1+m2,0,60)
    for k,c,w in (('primary-tubes','n_primary',1),('secondary-tubes','n_secondary',.5),('turbine-wheel-1','n_blades_1',1),('turbine-wheel-2','n_blades_2',1),('turbine-stator','n_stator_vanes',1),('turbine-manifold+inside','n_nozzle_vanes',1)):
        want=(2*S('n_primary') if c=='n_secondary' else S(c))*w; ok('copies drawn: '+k,G[k]['n']-(0 if 'tubes' in k else 1),want,0)
    r=lambda k:np.hypot(G[k]['v'][:,0],G[k]['v'][:,1]); z=lambda k:G[k]['v'][:,2]
    ok('throat radius, in (tubes, inside)',r('primary-tubes').min(),math.sqrt(S('area_throat')/math.pi),.15); k=z('nozzle-extension')<S('z_exit')+.01; ok('nozzle exit plane, in',z('nozzle-extension').min(),S('z_exit'),.1); ok('nozzle exit radius, in',r('nozzle-extension')[k].min(),math.sqrt(S('area_throat')*S('eps_exit')/math.pi),.5)
    ok('injector flange radius, in',r('injector').max(),22,.05); ok('turbopump axis from engine axis, in',(G['shaft']['v'][:,0].min()+G['shaft']['v'][:,0].max())/2,50,.1); ok('LOX inlet face above throat, in',z('lox-inlet').max(),58.81,.1)
    worst=max(((abs(x-y),k) for k in ids for x,y in zip(np.r_[np.minimum.reduce([G[q]['v'].min(0) for q in G if q.split('+')[0]==k]),np.maximum.reduce([G[q]['v'].max(0) for q in G if q.split('+')[0]==k])],np.array(R[k]['bb'])/I))); ok(f'web model fills the box of its solids (worst: {worst[1]}), in',worst[0],0,1.6)
    ride,_=glb(O+'ride_web.glb'); ok('ride triangles',sum(q['tri'] for q in ride.values()),0,90000); P_=[q for q in json.load(open(O+'paths.json')) if q['id']=='drop']; yes('one "drop" path, all its lists equally long',len(P_)==1 and len({len(P_[0][k]) for k in ('points','stage','detail','radius_m','area_m2','v_full_m_s')})==1); X=np.array(P_[0]['points']); yes('drop path has no jump over 30 mm',np.linalg.norm(np.diff(X,axis=0),axis=1).max()<.03); ok('drop ends on the injector face, in',X[-1,2]/.0254,S('z_injector'),.05)
    rows=list(csv.reader(open(HERE+'/masses.csv'))); mass={q[0]:float(q[3]) for q in rows[1:] if q[0] in R}; ok('masses.csv follows parts.json, kg apart',max(abs(mass[k]-R[k]['vol']*1e-9*float(next(q[2] for q in rows if q[0]==k))) for k in ids),0,.02)
    for fn,w in (('interference.csv','overlap'),('rebuild.json','rebuild')):
        q=O+fn; part=next((r[1] for r in csv.reader(open(q)) if r[0]=='# tested'),'') if w=='overlap' and os.path.exists(q) else ''; print(f'  note {w}: {part} '+(('last run '+('is OLDER than f1.py' if os.path.getmtime(q)<os.path.getmtime(HERE+'/f1.py') else 'is newer than f1.py')) if os.path.exists(q) else 'never completed')+f'; run check_cad.py {w}')
    print(f'{n-len(bad)} of {n} checks hold, {time.time()-t:.0f}s'); return not bad
if __name__=='__main__':
    sys.path.insert(0,HERE+'/..'); w=[a for a in sys.argv[1:] if not a.startswith('-')]; full='--full' in sys.argv; good=True
    if not w: good&=stored()
    if full or w: kernel()
    if full or 'overlap' in w: good&=overlap()
    if full or 'rebuild' in w: good&=rebuild()
    sys.exit(0 if good else 1)
