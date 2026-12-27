"""python view.py out.png name  : quick look at a stored plume (Mach, T, p) with the slip line"""
import sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import plume_fv as P; from gasmodel import Gas; from run_all import ST,cases,solver_amb,profile
n=sys.argv[2]; c=cases()[n]; amb,gp=solver_amb(n,c,profile()[1]); q=np.load(f'{ST}/plume_{n}.npz'); a=P.Solver(q['X'],q['Y'],gp,q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=np.array(amb))
x,y,r,u,v,p,T,M=a.fields(); bx,br=P.boundary(a); T,M=P.clean(a); o=y>br[:,None]; M=np.where(o,np.nan,M); T=np.where(o,np.nan,T); f,ax=plt.subplots(3,1,figsize=(14,12))
for s,z,cm,l in zip(ax,(M,np.log10(p/c['amb'][3]),T),('inferno','viridis','magma'),('Mach','log10 p/pa','T K')): m=s.pcolormesh(x,y,z,cmap=cm); plt.colorbar(m,ax=s,label=l); s.plot(bx,br,'c-',lw=1); s.set_ylim(0,c['R']); s.set_xlim(0,c['X'])
plt.tight_layout(); plt.savefig(sys.argv[1],dpi=70)
