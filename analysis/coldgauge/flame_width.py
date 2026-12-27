"""How wide is ONE of our computed flames in the thin air of a given height? Uses the solver of ../gas (read only). It knows nothing of five flames meeting, of mixing or of burning in the air.
Run: python -I -B flame_width.py 19000 690     (height m, flight speed m/s; about two minutes). Writes nothing. Half the distance between the centre engine and an outer one is 2.31 m:
TN D-3612 (NTRS 19660026835) fig 5 gives an engine circle of 8.09 in on a 1/45 model, so 364 in full size."""
import sys,os,json; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'..','gas')]; sys.dont_write_bytecode=True
import numpy as np, run_all as R, plume_fv as P
h,V=float(sys.argv[1]),float(sys.argv[2]); T,p,rho=R.us76(h); gas,prof,Re,_=R.profile(); ni,nj=115,43
s=P.solve(gas,prof,Re,(rho,V,0.,p),62.,24.,ni,nj,n=40*ni,frac=.4,kx=2.,tol=1e-9); x,r=P.boundary(s); half=8.09*45*.0254/4
print(json.dumps(dict(height_m=h,speed_m_s=V,pressure_kPa=round(float(p)/1e3,2),exit_radius_m=round(float(Re),2),flame_radius_m_at_metres_behind_exit={str(k):round(float(np.interp(k,x,r)),2) for k in(1,2,5,10,20)},largest_radius_m=round(float(r.max()),2),half_engine_spacing_m=round(half,2),meets_centre_flame_m_behind_exit=round(float(x[np.argmax(r>half)]),2) if (r>half).any() else None,residual=float(s.hist[-1]))))
