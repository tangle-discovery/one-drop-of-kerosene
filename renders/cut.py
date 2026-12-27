#!/usr/bin/env python
"""Cut the engine open for the picture `cutaway`: takes away the quarter x>0, y<0 (towards the lens), so one cut runs through the chamber and the pump, the other through the No. 1 valve.
  python renders/cut.py [out dir] [module,module]     reads cad2/out/*.npz (or $CADOUT), writes per module only the pieces it had to cut, in the same format plus c<k>: 1 for every triangle that is a fresh cut face,
and `gone`: (part, placement) of every whole piece the picture must hide, because it was cut or stood wholly in the quarter."""
import sys,os,json,time; import numpy as np; from manifold3d import Manifold,Mesh
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); IN=os.environ.get('CADOUT') or os.path.join(H,'cad2','out'); OUT=sys.argv[1] if len(sys.argv)>1 else os.path.join(H,'renders','cut'); os.makedirs(OUT,exist_ok=True); only=sys.argv[2].split(',') if len(sys.argv)>2 else None
B=9000.; TOOL=Manifold.cube((B,B,2*B)).translate((0,-B,-B)); EPS=.02
SKIP=('stand',)
def cut(fn):
    z=np.load(os.path.join(IN,fn)); g=json.loads(str(z['meta'])); o={}; P=[]; k=0; n=[0,0,0]; gone=[]
    def keep(q,v,f,M,c):
        nonlocal k
        o[f'v{k}']=v; o[f'f{k}']=f; o[f'm{k}']=M; o[f'c{k}']=c; P.append(dict(q,n=len(M))); k+=1
    for i,q in enumerate(g['parts']):
        v,f,X=z[f'v{i}'],z[f'f{i}'],z[f'm{i}']
        if len(X)==0 or len(f)==0: continue
        lo,hi=v.min(0),v.max(0); C8=np.array([[x,y,w] for x in(lo[0],hi[0]) for y in(lo[1],hi[1]) for w in(lo[2],hi[2])]); S=None
        for jj,M in enumerate(X):
            c=C8@M[:3,:3].T+M[:3,3]
            if c[:,0].max()<=EPS or c[:,1].min()>=-EPS: n[0]+=1; continue
            w=v@M[:3,:3].T+M[:3,3]; a=w[:,0]>EPS; b=w[:,1]<-EPS
            if not a.any() or not b.any(): n[0]+=1; continue
            if a.all() and b.all(): n[1]+=1; gone.append((i,jj)); continue
            try:
                S=S if S is not None else Manifold(Mesh(vert_properties=v.astype('f4'),tri_verts=f.astype('u4'))); s=S.transform(np.asarray(M,float)[:3,:4])-TOOL
                gone.append((i,jj))
                if s.is_empty(): n[1]+=1; continue
                m=s.to_mesh(); V=np.asarray(m.vert_properties)[:,:3].astype('f4'); F=np.asarray(m.tri_verts).astype('u4'); T=V[F]; fx=(np.abs(T[:,:,0])<EPS).all(1)&(T[:,:,1]<EPS).all(1); fy=(np.abs(T[:,:,1])<EPS).all(1)&(T[:,:,0]>-EPS).all(1); keep(q,V,F,np.eye(4,dtype='f4')[None],(fx|fy).astype('u1')); n[2]+=1
            except Exception as x: print('  left whole:',q['name'],repr(x)[:80])
    g['parts']=P; o['gone']=np.array(gone,'i4').reshape(-1,2); o['meta']=np.array(json.dumps(g)); t=os.path.join(OUT,fn+'.tmp.npz'); np.savez(t,**o); os.replace(t,os.path.join(OUT,fn)); return n
if __name__=='__main__':
    for fn in sorted(os.listdir(IN)):
        m=fn[:-4]
        if not fn.endswith('.npz') or '.tmp' in fn or m in SKIP or (only and m not in only): continue
        t=time.time()
        try: n=cut(fn); print(f'{m}: {n[0]} whole, {n[1]} taken away, {n[2]} cut, {time.time()-t:.1f} s',flush=True)
        except Exception as x: print('SKIP',m,repr(x)[:160],flush=True)
