"""Solvers against measurements made by others, before use on the F-1.
A. NASA TN D-3221 (Boldman, Schmidt & Fortini 1966, NTRS 19660010301), Table II: printed wall pressures in a 30-15 deg conical nozzle, air, 300 psia, 967 R.
B. NASA TR R-6 (Love, Grigsby, Lee & Woodling 1959, NTRS 19980228067) fig 8: distance from exit to Riemann wave (Mach disc) or shock crossing, digitised
   by reading marker centres off a 150 dpi render: +/-0.05 in l/d, +/-0.05 in pj/pinf (M=2.5), +/-0.03 and +/-0.1 (M=1)."""
import sys,os,json,numpy as np,time
HERE=os.path.dirname(os.path.abspath(__file__)); A=os.path.join(HERE,'..','..','analysis','gas'); sys.path.insert(0,A)
from gasmodel import Gas; import nozzle_fv as N, plume_fv as P, moc
from scipy.interpolate import CubicSpline
IN=.0254
TAB=[(1,-4.515,6.230,.9999),(2,-3.515,5.080,.9992),(3,-2.512,3.922,.9963),(4,-2.158,3.512,.9939),(5,-1.812,3.112,.9895),(6,-1.460,2.710,.9812),
 (7,-1.110,2.304,.9633),(8,-.613,1.754,.8413),('8a',-.360,1.576,.7101),(9,-.175,1.512,.5723),(10,0,1.492,.4585),(11,.130,1.502,.3731),(12,.255,1.532,.2778),
 (13,.392,1.600,.2044),(14,.634,1.724,.1822),(15,1.221,2.042,.1108),(16,2.736,2.846,.0374),(17,5.468,4.316,.0092),(18,8.201,5.780,.0038),(19,11.032,7.308,.0022)]
def cone():
    """arc radius rc/Dt=1.0 (printed) both sides, 30 deg in, 15 deg out, 6.5 in inlet"""
    rt=.746; rc=1.492; a,b=np.radians(30),np.radians(15); x=np.linspace(-6.0,11.2,8001); r=np.empty_like(x)
    xa,xb=-rc*np.sin(a),rc*np.sin(b); arc=lambda q:rt+rc-np.sqrt(rc*rc-np.minimum(np.abs(q),1.2)**2)
    r=np.where(x<xa,arc(xa)-(x-xa)*np.tan(a),np.where(x>xb,arc(xb)+(x-xb)*np.tan(b),arc(x)))
    r=np.where(x<0,np.minimum(r,3.25),r); k=np.exp(-.5*(np.arange(-60,61)/20)**2); k/=k.sum(); m=x<-4.0; rs=np.convolve(np.pad(r,60,'edge'),k,'valid'); r=np.where(m,rs,r)
    f=CubicSpline(x*IN,r*IN); return f,f.derivative()
def nozzle(grids=((80,24),(120,36),(180,54)),n=12000):
    g=Gas(gamma=1.4,T0=967/1.8,p0=300*6894.757); f,df=cone(); x=np.array([t[1] for t in TAB])*IN; e=np.array([t[3] for t in TAB]); res={}
    for ni,nj in grids:
        t=time.time(); s=N.solve(ni,nj,g,f,-6*IN,11.2*IN,n=n,tol=2e-8); w=N.wall_values(s); res[f'FV {ni}x{nj}']=np.exp(np.interp(x,w[0],np.log(w[2])))/g.p0; m=N.thrust(s); print(ni,nj,'Cd',m[1]/(g.q1d()[0]*np.pi*f(0)**2),s.hist[-1],round(time.time()-t),flush=True)
    for nj in (40,80):
        o=moc.march(g,f,df,11.2*IN,nj,Rc=2.0); q=np.exp(np.interp(x,o['x'],np.log(o['pw'])))/g.p0; q[x<0]=np.nan; res[f'MOC {nj}']=q; print('MOC Cd',o['Cd'],flush=True)
    eps=np.array([(float(f(q))/float(f(0)))**2 for q in x]); res['1-D']=np.where(x<=0,g.p_sub(np.maximum(eps,1.000001)),g.p_sup(np.maximum(eps,1.000001)))/g.p0
    return e,res
JET=[(1.0,15.96,3.68,"disc"),(1.0,5.8,2.20,"disc"),(2.5,4.08,4.28,"disc"),(2.5,1.43,2.18,"cross"),(2.5,.56,.61,"disc")]
def jet(M,pr,ni=260,nj=100,L=None,n=5000,ease=True,n1=None):
    g=Gas(gamma=1.4,T0=300.,p0=1e6,stretch=30.,n=60000); Me=M if M>1 else 1.01; pj=1e5; Tj=300/(1+.2*Me*Me); rj=pj/(287.05*Tj); u=Me*np.sqrt(1.4*287.05*Tj)
    pa=pj/pr; ra=P.LIGHT*rj*min(1,pa/pj); L=L or max(2.2*0.7*M*np.sqrt(pr)*2, 2.2*M)    # jet radius = 1
    H=max(4.,1.6*np.sqrt(pr)*2); s=P.solve(g,lambda y:[np.full_like(y,q) for q in (rj,u,0,pj)],1.0,(ra,P.COFLOW*u,0,pa),L,H,ni,nj,n=n,frac=.35,kx=1.0,tol=1e-8,ease=ease,n1=n1)
    return (*axis_shock(s),s)
def axis_shock(s):
    xc,yc,r,uu,v,p,T,Ma=s.fields(); q=np.log(p[:,0]); x=xc[:,0]; d=np.gradient(q,x); k0=np.argmax(d[2:])+2
    # first strong compression on the axis: first local max above 40 % of the strongest
    c=[i for i in range(2,len(d)-1) if d[i]>=d[i-1] and d[i]>d[i+1] and d[i]>.4*d[k0]]; i=c[0]
    return x[i]/2,Ma[:,0][min(i+4,len(x)-1)]
EASED={130:1000,230:3000}      # first-order steps of the eased start. On 230x88, 1,250 steps still end on the Mach disc answer of the Mach 2.5, pj/pa 4.08 jet; 3,000 do not
def jet_sampled(M,pr,ni,nj,ease,n=8000,every=250):
    """n steps, position sampled over the second half; mean and full range reported (rule fixed before the results were seen).
    Run from an eased (first-order) and an abrupt start, because some of these jets have two steady answers and the start picks one."""
    _,_,s=jet(M,pr,ni,nj,n=n//2,ease=ease,n1=EASED[ni] if ease else None); q=[]
    for _ in range(n//2//every): s.run(every,cfl=.7,every=every,tol=0); q.append(axis_shock(s)[0])
    return np.array(q)
if __name__=='__main__':
    out={}
    if 'jet' not in sys.argv[1:]:
        e,res=nozzle(); out['nozzle']=dict(tap=[str(t[0]) for t in TAB],x_in=[t[1] for t in TAB],measured=e.tolist(),**{k:[None if np.isnan(a) else round(float(a),5) for a in v] for k,v in res.items()})
        ks=list(res); print('tap  meas  '+'  '.join(ks))
        for i,t in enumerate(TAB): print(t[0],e[i],*[f'{(res[k][i]/e[i]-1)*100:7.1f}%' for k in ks])
        json.dump(out['nozzle'],open(HERE+'/nozzle.json','w'),indent=1)
    if 'nozzle' not in sys.argv[1:]:
        for ni,nj in ((130,50),(230,88)):
            for start in ('abrupt','eased'):
                if len(sys.argv)>2 and sys.argv[2:4]!=[str(ni),start]: continue
                J=[]
                for M,pr,ld,kind in JET:
                    q=jet_sampled(M,pr,ni,nj,start=='eased'); J.append(dict(M=M,pr=pr,measured=ld,kind=kind,grid=f'{ni}x{nj}',start=start,mean=round(float(q.mean()),3),lo=round(float(q.min()),3),hi=round(float(q.max()),3),first_half=round(float(q[:len(q)//2].mean()),3),second_half=round(float(q[len(q)//2:].mean()),3)))
                    print(J[-1],flush=True); json.dump(J,open(HERE+f'/jets_{ni}_{start}.json','w'),indent=1)
