"""Exit-plane pressure profile: ours against NASA's own 1993 calculations (J. Ruf, NTRS 19950017010 p1448). Code against code: neither is a measurement.
Points read off a 130 dpi render; +/-15 psf, +/-0.5 in. FDNS: Navier-Stokes with turbine exhaust. RAMP: characteristics, smooth wall, no exhaust."""
import os,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); A=os.path.join(HERE,'..','..','analysis','gas','state')
FDNS=[(431,933),(450,785),(524,620),(592,519),(676,456),(820,404),(897,362),(898,327),(904,301),(911,277),(907,259),(905,245),(904,214)]
RAMP=[(371,933),(376,903),(389,873),(410,843),(437,813),(463,782),(483,752),(499,722),(514,692),(527,662),(541,632),(557,601),(573,572),(592,542),(612,512),(635,483),(661,453),(691,423),(727,393),(767,364),(812,334),(863,303),(920,274),(980,244),(1040,214)]
def cal(P): a=np.array(P,float); return (933-a[:,1])*60/621,(a[:,0]-253)/.3768/144          # in, psia
def mean(r,p,R=69.97): x=np.linspace(0,R,2000); return float(np.trapezoid(np.interp(x,r,p)*x,x)*2/R**2)
if __name__=='__main__':
    d=np.load(A+'/nozzle.npz'); Y=d['Y'][-1]; r=.5*(Y[1:]+Y[:-1])/.0254; p=d['W'][-3,2:-2,3]/6894.757; f,g=cal(FDNS),cal(RAMP); out={}
    for n,(a,b) in dict(ours=(r,p),NASA_FDNS_finite_rate=f,NASA_RAMP_finite_rate=g).items():
        out[n]=dict(axis=float(np.interp(0,a,b)),r20=float(np.interp(20,a,b)),r40=float(np.interp(40,a,b)),r60=float(np.interp(60,a,b)),wall=float(b[-1]),area_mean=mean(a,b)); print(n,{k:round(v,2) for k,v in out[n].items()},'psia')
    json.dump(out,open(HERE+'/exit_profile.json','w'),indent=1)
