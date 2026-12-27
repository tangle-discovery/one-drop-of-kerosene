#!/usr/bin/env python
"""Does it fit? python fit.py gasgen [other,...]    lists pieces of one module that sit inside pieces of others (volume shared, mm3) and pieces that touch nothing (floating).
Shared volume under 1 % of the smaller piece, or under 60 mm3, is let pass: a weld bead or a nut on its seat."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import numpy as np, kit; from kit import solid,move,Manifold; from scipy.spatial import cKDTree
CAP=10       # of a part placed many times, this many placements are looked at
def pieces(n,cap=0):
    o=[]
    for k,(name,v,f,mat,M) in enumerate(kit.load(n)[0]):
        s=solid(v,f)
        for j,A in enumerate(M if not cap or len(M)<=cap else M[np.linspace(0,len(M)-1,cap).astype(int)]): q=v@A[:3,:3].T+A[:3,3]; o.append((name,j,q.min(0),q.max(0),s,A,q,mat))
    return o
def main(a,others):
    A=pieces(a,CAP); B=[(m,p) for m in others for p in pieces(m)]+[(a,p) for p in A]; lo=np.array([p[2] for _,p in B]); hi=np.array([p[3] for _,p in B]); na=len(B)-len(A); hits={}; lone=[]; soft={'rubber','teflon','tape','cloth','foil','braze'}
    own=pieces(a); B+=[(a,p) for p in own] if len(own)!=len(A) else []; lo=np.array([p[2] for _,p in B]); hi=np.array([p[3] for _,p in B])
    for i,p in enumerate(A):
        if time.process_time()>70: print(f'(stopped after 70 s of work: {i} of {len(A)} placements looked at)'); break
        c=np.where(np.all(lo<p[3]+1.2,1)&np.all(hi>p[2]-1.2,1))[0]; c=c[c!=na+i]; c=c[[not(B[j][0]==a and B[j][1][0]==p[0] and np.allclose(B[j][1][5],p[5])) for j in c]] if len(c) else c; touch=False
        for j in sorted(c,key=lambda j: np.prod(np.minimum(hi[j],p[3])-np.maximum(lo[j],p[2]).clip(None))*-1)[:40]:
            m,q=B[j]; same=m==a
            if same and touch: continue
            X=move(p[4],p[5]); Y=move(q[4],q[5])
            if not touch: touch=X.min_gap(Y,1.6)<1.5
            if same: continue
            v=(X^Y).volume()
            if v>max(60,.01*min(p[4].volume(),q[4].volume())) and not (p[7] in soft and q[7] in soft): h=hits.setdefault((p[0],m,q[0]),[0,0]); h[0]+=1; h[1]=max(h[1],v)
        if not touch: lone.append(p[0])
    for (x,m,y),(n,v) in sorted(hits.items(),key=lambda k:-k[1][1])[:40]: print(f'INSIDE  {x} in {m}/{y}: {n} times, worst {v:,.0f} mm3')
    import collections; c=collections.Counter(lone); [print(f'FLOATS  {k}: {n}') for k,n in c.most_common(25)]; print(f'{a}: {len(own)} pieces ({len(A)} looked at), {len(hits)} kinds of clash, {len(lone)} floating')
if __name__=='__main__': main(sys.argv[1],sys.argv[2].split(',') if len(sys.argv)>2 else [m for m in kit.modules() if m!=sys.argv[1]])
