"""Does the full-pressure sea-level plume hide a small Mach disc? In the validation jet (validation/gas/dual_case.py) a plain crossing on ordinary cells turned into a
disc once the cells at the axis were made small, so the same is done here: start from the finest plume solution, cut it at 18 m, put small cells on the axis around the
crossings near 4.4 and 13.7 m, and go on. Writes axis_refine.json."""
import json,os,sys,time,numpy as np
import run_all as R, plume_fv as P
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','validation','gas')); from dual_case import settled
from scipy.interpolate import RegularGridInterpolator as RGI
HERE=os.path.dirname(os.path.abspath(__file__)); TMP=sys.argv[1]; H=[float(v) for v in sys.argv[2].split(',')]; CUT=18.
def pack(a,b,h):
    z=[a]
    while z[-1]<b: z.append(z[-1]+h(z[-1]))
    z=np.array(z); return a+(z-a)*(b-a)/(z[-1]-a)
def look(s):
    f=s.fields(); x,y=f[0][:,0],f[1][0]; p,M=f[5],f[7]; o=[]
    for a,b in ((3.9,5.4),(11.5,16.)):
        d=np.gradient(np.log(p[:,0]),x); k=np.where((x>a)&(x<b))[0]; i=int(k[np.argmax(d[k])]); w=(x>x[i]-.1)&(x<x[i]+.4); sub=0
        while M[w,sub].min()<1: sub+=1
        o.append(dict(shock_m=round(float(x[i]),3),M_before=round(float(M[(x>x[i]-.3)&(x<x[i]),0].max()),2),M_min_behind=round(float(M[w,0].min()),2),disc_radius_m=round(float(s.Y[0,sub]),4),axis_cell_m=round(float(s.Y[0,1]),4),x_cell_m=round(float(x[i+1]-x[i]),4)))
    return o
if __name__=='__main__':
    gas,prof,Re,x1=R.profile(); c=R.cases()['sea_level']; amb,g=R.solver_amb('sea_level',c,prof); X,Y=P.grid(380,144,c['L'],c['H'],Re,c['frac'],c['kx'])
    s=P.Solver(X,Y,g,np.load(R.ST+'/plume_sea_level_380x144.npy'),np.zeros((144,4)),top=np.array(amb)); out=dict(start_380x144=look(s)); print(out,flush=True)
    if sys.argv[3:]==['finer']:         # go on from the stored solution of the previous grid
        q=np.load(f'{TMP}/sl_ref0.012.npz'); s=P.Solver(q['X'],q['Y'],g,q['W'][2:-2,2:-2],q['W'][1,2:-2],top=np.array(amb)); s.W[:]=q['W']; out={k:v for k,v in json.load(open(HERE+'/axis_refine.json')).items() if 'h0.005' not in k}
    for h in H:
        xc,yc=s.fields()[:2]; X0=s.X[:,0]; Y0=s.Y[0]; dx=lambda q:np.interp(q,.5*(X0[1:]+X0[:-1]),np.diff(X0)); dy=lambda q:np.interp(q,.5*(Y0[1:]+Y0[:-1]),np.diff(Y0))
        x=pack(0.,min(CUT,X0[-1]),lambda q:min(dx(q),h+.15*max(0,min(abs(q-4.4)-.3,abs(q-13.6)-.4)))); y=pack(0.,Y0[-1],lambda q:min(dy(q),h+.12*max(0,q-.1)))
        a,b=.5*(x[1:]+x[:-1]),.5*(y[1:]+y[:-1]); A,B=np.meshgrid(np.clip(a,xc[0,0],xc[-1,0]),np.clip(b,yc[0,0],yc[0,-1]),indexing='ij'); W=np.stack([RGI((xc[:,0],yc[0]),s.W[2:-2,2:-2,k])((A,B)) for k in range(4)],-1)
        left=np.tile(np.array(amb,float),(len(b),1)); k=b<Re; left[k]=np.array(prof(b[k])).T; n=P.Solver(np.repeat(x[:,None],len(y),1),np.repeat(y[None],len(x),0),g,W,left,top=np.array(amb,float)); n.floor=(amb[0]*1e-7,amb[3]*1e-6); s=n
        t0=time.time(); L=[]; t=-1
        while True:                     # until settled() (see validation/gas/dual_case.py) or one hour
            t+=1; s.run(1000,cfl=.6,every=250,tol=1e-9); v=look(s); L.append([(q['shock_m'],q['disc_radius_m']) for q in v]); ok=settled(L); v[0]['settled']=v[1]['settled']=ok; out[f'h{h}_{s.ni}x{s.nj}_step{1000*(t+1)}']=v; json.dump(out,open(HERE+'/axis_refine.json','w'),indent=1); np.savez_compressed(f'{TMP}/sl_ref{h}.npz',X=s.X,Y=s.Y,W=s.W); print(h,s.ni,s.nj,1000*(t+1),v,f'{s.hist[-1]:.1e}',flush=True)
            if ok or time.time()-t0>3600: print('finished','settled' if ok else 'still moving',round(time.time()-t0)); break
