"""The Mach 2.5, pj/pa 4.08 jet of NASA TR R-6 has two steady answers in our solver. Are both allowed?
1. compute both (a long eased start gives the crossing, an abrupt one the disc) and keep the fields; 2. follow the incident shock towards the axis and compare its angle to the local oncoming flow with the
von Neumann and detachment limits at the local Mach number; 3. refine the grid where the 'plain crossing' meets the axis and look for a small Mach disc.
Lengths in jet diameters. Writes dual_case.json."""
import json,os,sys,time,numpy as np
import validate as V, plume_fv as P, dual_domain as D
from gasmodel import Gas
from scipy.interpolate import RegularGridInterpolator as RGI
HERE=os.path.dirname(os.path.abspath(__file__)); M,PR=2.5,4.08
def look(s):
    """disc radius on the grid (cells at the axis with subsonic flow just behind the shock) and the incident shock, row by row"""
    xc,yc,r,u,v,p,T,Ma=s.fields(); x=xc[:,0]; a,_=V.axis_shock(s); i0=int(np.argmin(abs(x/2-a))); rows=[]; y=yc[0]; sub=0
    m=(x>2*a-.3)&(x<2*a+.3)               # disc edge: first row with no subsonic flow within 0.15 diameters of the axis shock. A window of a few cells, used at first, failed on fine grids because the disc is bowed
    while Ma[m,sub].min()<1: sub+=1
    k=i0
    for j in range(sub,len(y)):
        d=np.gradient(np.log(p[:,j]),x); lo,hi=max(4,k-int(.6/(x[k]-x[k-1]))-2),min(len(x)-2,k+2)      # the incident shock lies upstream of the last row's; take the first compression met, so that the reflected shock is not followed instead
        c=[i for i in range(lo,hi+1) if d[i]>=d[i-1] and d[i]>d[i+1] and d[i]>.4]
        if y[j]>1.8 or not c: break
        k=c[0]; q=(d[k-1]-d[k+1])/(2*(d[k-1]-2*d[k]+d[k+1])+1e-30); xs=x[k]+np.clip(q,-1,1)*(x[k+1]-x[k]); m=k
        while m>1 and d[m]>.05*d[k]: m-=1
        g=s.gas.a(p[m,j],r[m,j])**2*r[m,j]/p[m,j]; rows.append((y[j],xs,Ma[m,j],np.degrees(np.arctan2(v[m,j],u[m,j])),float(g)))
    R=np.array(rows); out=[]; n=5
    for j in range(len(R)-n):
        w=R[j:j+n]; c=np.polyfit(w[:,0],w[:,1],1)[0]
        if c>=0: break
        m,g=w[:,2].mean(),w[:,4].mean(); b=np.degrees(np.arctan2(1,-c))+w[:,3].mean(); vn=D.von_neumann(m,g); out.append(dict(r=round(float(w[:,0].mean()/2),3),M1=round(float(m),2),gamma=round(float(g),3),shock_angle=round(float(b),1),von_neumann=round(float(vn),1) if vn else None,detachment=round(float(D.detachment(m,g)),1)))
    dy=float(s.Y[0,1]-s.Y[0,0])/2
    return dict(axis_shock=round(float(a),3),disc_radius=round(float(s.Y[0,sub])/2,4),axis_cell=round(dy,4),M_min_behind=round(float(Ma[i0:i0+12,0].min()),2),residual=float(s.hist[-1]),shock=out)
def settled(L):
    '''rule set before the finer runs: over 3,000 steps (records are 1,000 apart) every shock moves less than 1 % and every disc radius less than 3 %. L: list of [(shock,radius),...]'''
    if len(L)<4: return False
    return all(abs(a[0]/b[0]-1)<.01 and abs(a[1]-b[1])<=.03*max(b[1],1e-9) for a,b in zip(L[-1],L[-4]))
def refined(s,h):
    """grid with cells of h (jet radii) around the axis shock, starting from solution s"""
    xc,yc=s.fields()[:2]; a=2*V.axis_shock(s)[0]; X0,Y0=s.X[:,0],s.Y[0]
    def pack(e,hf,H=None):
        z=[e[0]]
        while z[-1]<e[-1]: z.append(z[-1]+hf(z[-1]))
        z=np.array(z); return z[0]+(z-z[0])*(e[-1]-e[0])/(z[-1]-z[0])
    dx0=lambda q:np.interp(q,.5*(X0[1:]+X0[:-1]),np.diff(X0)); dy0=lambda q:np.interp(q,.5*(Y0[1:]+Y0[:-1]),np.diff(Y0))
    x=pack(X0,lambda q:min(dx0(q),h+.12*max(0,abs(q-a)-.45))); y=pack(Y0,lambda q:min(dy0(q),h+.10*max(0,q-.18)))
    A,B=np.meshgrid(np.clip(.5*(x[1:]+x[:-1]),xc[0,0],xc[-1,0]),np.clip(.5*(y[1:]+y[:-1]),yc[0,0],yc[0,-1]),indexing='ij')
    W=np.stack([RGI((xc[:,0],yc[0]),s.W[2:-2,2:-2,k])((A,B)) for k in range(4)],-1); left=np.tile(np.array(s.top,float),(len(y)-1,1)); left[.5*(y[1:]+y[:-1])<1]=s.W[1,2]
    n=P.Solver(np.repeat(x[:,None],len(y),1),np.repeat(y[None],len(x),0),s.gas,W,left,top=s.top); n.floor=s.floor; return n
if __name__=='__main__':
    TMP=sys.argv[1]
    R=dict(case='jet Mach 2.5, pj/pa 4.08, air; measured disc at 4.28 diameters')
    def put(k,v): R[k]=v; json.dump(R,open(HERE+'/dual_case.json','w'),indent=1); print(k,{a:b for a,b in v.items() if a!='shock'},*v['shock'][:12:2],sep='\n   ',flush=True)
    S={}
    if sys.argv[2:3]==['finer']:         # one finer grid from the stored 0.012 state, until settled() or one hour
        R.update({k:v for k,v in json.load(open(HERE+'/dual_case.json')).items() if 'h0.005' not in k or sys.argv[3:]}); q=np.load(f'{TMP}/dual_ref0.012.npz'); b=V.jet(M,PR,230,88,n=1,ease=False)[2]
        o=P.Solver(q['X'],q['Y'],b.gas,q['W'][2:-2,2:-2],q['W'][1,2:-2],top=b.top); o.W[:]=q['W']; o.floor=b.floor; s=refined(o,.005); t0=time.time(); L=[]; done=0
        if sys.argv[3:]:                # resume: steps done, seconds used
            done,used=int(sys.argv[3]),int(sys.argv[4]); t0-=used; q=np.load(f'{TMP}/dual_ref0.005.npz'); W=s.left; s=P.Solver(q['X'],q['Y'],b.gas,q['W'][2:-2,2:-2],W,top=b.top); s.W[:]=q['W']; s.floor=b.floor
        while True:
            s.run(1000,cfl=.6,every=500,tol=1e-9); v=look(s); L.append([(v['axis_shock'],v['disc_radius'])]); ok=settled(L); v['settled']=ok; put(f'crossing_refined_h0.005_{s.ni}x{s.nj}_step{done+1000*len(L)}',v); np.savez_compressed(f'{TMP}/dual_ref0.005.npz',X=s.X,Y=s.Y,W=s.W,res=s.hist[-1])
            if ok or time.time()-t0>3600: print('finished','settled' if ok else 'still moving',round(time.time()-t0)); sys.exit()
    if sys.argv[2:]==['look']:          # measure the stored fields again, no flow solution
        for k in ('crossing','disc','ref0.012','ref0.005'):
            fn=f'{TMP}/dual_{k}.npz'
            if os.path.exists(fn):
                q=np.load(fn); s=P.Solver(q['X'],q['Y'],Gas(gamma=1.4,T0=300.,p0=1e6,stretch=30.,n=60000),q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=np.zeros(4)); s.W[:]=q['W']; s.hist=[float(q['res']) if 'res' in q else float('nan')]; put(k,look(s))
        sys.exit()
    for name,kw in (('crossing',dict(n=6000,n1=3000)),('disc',dict(n=12000,ease=False))):
        fn=f'{TMP}/dual_{name}.npz'; s=S[name]=V.jet(M,PR,230,88,**(kw if not os.path.exists(fn) else dict(n=1,ease=False)))[2]
        if os.path.exists(fn): s.W[:]=np.load(fn)['W']
        else: np.savez_compressed(fn,X=s.X,Y=s.Y,W=s.W,res=s.hist[-1])
        put(f'{name}_230x88',look(s))
    for h in (.012,.005):
        s=refined(S['crossing'],h)
        for t in range(4): s.run(2500,cfl=.6,every=500,tol=1e-9); put(f'crossing_refined_h{h}_{s.ni}x{s.nj}_step{2500*(t+1)}',look(s))
        S['crossing']=s; np.savez_compressed(f'{TMP}/dual_ref{h}.npz',X=s.X,Y=s.Y,W=s.W,res=s.hist[-1])
    print('finished')
