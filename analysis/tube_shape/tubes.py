"""What tube depth at the F-1 throat do the printed fill (105 gal) and the printed jacket drop (242 psi) each allow?
Family: every station keeps the same share f of its spare stock perimeter; D = outside depth / width at the throat.
One joint random draw of all inputs. Read PREDICTION.md first. python tubes.py -> results.json   (about a minute)"""
import sys, os, json, math, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); R_=os.path.dirname(os.path.dirname(H)); sys.path[:0]=[R_,R_+'/analysis/thermal']
import spec, regen as R
from spec import v, IN, PSI, LBM
GAL=.003785412; NS=6000; NZ=121; F=np.linspace(0,1,41); K1,K2=1.09375*IN,1.0*IN
WEB=json.load(open(R_+'/analysis/thermal/web.json')); o=np.argsort(WEB['z']); ZT=np.array(WEB['z'])[o]; TWC=(np.array(WEB['Twc_down'])[o]+np.array(WEB['Twc_up'])[o])/2
_z,_r=spec.contour(1200); o=np.argsort(_z); _z,_r=_z[o],_r[o]; R10=spec.r_eps(v('eps_tubes'))
def rho(T): return np.where(T<302.6,799.3-.72*(T-302.6),np.interp(T,R._Tn,R._rho))
def mu(T): return R.MU_RATIO*1e-6*np.interp(T,R._d[:,0],R._d[:,2])
# ---- uncertain inputs: name -> sampler. Written before the first run.
N_=lambda m,s:(lambda g,n:g.normal(m,s,n)); U_=lambda a,b:(lambda g,n:g.uniform(a,b,n)); L_=lambda m,s:(lambda g,n:m*np.exp(g.normal(0,s,n)))
INP=dict(
 frac=U_(.68,.72),            # share of fuel sent down the tubes: printed "70 percent"
 T_in=U_(286,306), dT=U_(24,50),   # K, fuel at the inlet, and its rise (our two heat-load extremes give 32 and 47)
 mu_k=N_(1,.05), rho_k=N_(1,.01),
 t=N_(.018*IN,.0007*IN),      # m, printed 0.018 in
 thick=U_(0,1),               # does metal squeezed to a smaller perimeter get thicker? 0 no, 1 all of it
 sect=U_(0,1),                # section style at a given depth: 0 straight-sided, 1 ellipse
 pitch=N_(1,.01),             # braze gaps and squeeze
 wall=N_(0,.25*IN),           # m, digitised wall away from the throat, +/-0.5 in at 2 sigma
 z_top=U_(37*IN,41*IN), z_bif=N_(-24.4*IN,.5*IN), z_end=N_(-90*IN,1.5*IN),
 rough=L_(1.5e-6,.6), fric=N_(1,.05), bend=U_(1,1.10), hot=U_(0,.10),  # m; friction law; bends; exponent on wall/bulk viscosity
 Kin=L_(.7,.5), Kturn=L_(1.3,.4), Kout=L_(.8,.35), Kbif=U_(.3,1),   # loss coefficients on the tube's own speed at that place
 dp_print=lambda g,n:g.uniform(242,244,n)+g.normal(0,7,n),     # psi: what the printed nominal could mean
 ring_d=N_(5.14*IN,.3*IN), ring_R=N_(24.6*IN,.4*IN), ret_A=L_(1.05*IN**2,.5),   # inlet ring bore and radius, return channel area
 other=U_(0,3), level=U_(35*IN,41*IN),    # gal in elbows and passages; height of the liquid
 fill_print=lambda g,n:g.uniform(103,105,n)+g.normal(0,1,n))
BASE=dict(frac=.70,T_in=300.,dT=32.,mu_k=1.,rho_k=1.,t=.018*IN,thick=0.,sect=0.,pitch=1.,wall=0.,z_top=v('z_injector')*IN,z_bif=v('z_bifurcation')*IN,z_end=-90*IN,rough=1.5e-6,fric=1.,bend=1.,hot=0.,Kin=.5,Kturn=1.,Kout=1.,Kbif=1.,
 dp_print=242.,ring_d=5.14*IN,ring_R=24.6*IN,ret_A=.62*1.69*IN**2,other=0.,level=1.,fill_print=105.)
def draw(n,seed=1967): g=np.random.default_rng(seed); return {k:f(g,n) for k,f in INP.items()}
def model(p,f,nz=NZ,f2=None):
    """p: dict of arrays (n,), f: share of spare perimeter (scalar or (n,)). returns drop psi, tubes gal, D at the throat, minor share, bore area and speed at the throat"""
    q={k:np.atleast_1d(np.asarray(x,float))[:,None] for k,x in p.items()}; f=np.atleast_1d(f)[:,None]
    a=np.linspace(0,1,nz)[None]; z=q['z_top']+(q['z_end']-q['z_top'])*a
    r=np.interp(z,_z,_r); r=np.where(z>_z[-1],_r[-1],r); r=r+q['wall']*(1-np.exp(-(z/(5*IN))**2)); r=np.where(z<0,np.minimum(r,R10),r)
    pr=z>q['z_bif']; N=np.where(pr,178,356); st=np.where(pr,K1,K2)
    if f2 is not None: f=np.where(pr,f,np.atleast_1d(f2)[:,None])     # follow-up only: tubes below the 3:1 split get their own share
    w=2*math.pi*r/N/(1-math.pi/N)*q['pitch']; sp=np.maximum(st-w,0); h=w+f*math.pi*sp/2
    t=q['t']*(math.pi*st/(math.pi*np.minimum(w,st)+f*math.pi*sp))**q['thick']; wi,hi=w-2*t,h-2*t
    A=(1-q['sect'])*(math.pi/4*wi**2+wi*(hi-wi))+q['sect']*math.pi/4*wi*hi
    e=((hi-wi)/(hi+wi))**2; per=(1-q['sect'])*(math.pi*wi+2*(hi-wi))+q['sect']*math.pi/2*(wi+hi)*(1+3*e/(10+np.sqrt(4-3*e)))
    dl=np.hypot(np.diff(z,axis=1),np.diff(r,axis=1)); s=np.concatenate([0*dl[:,:1],np.cumsum(dl,1)],1); S=s[:,-1:]
    mj=q['frac']*v('mdot_fuel_tc')*LBM; md=mj/(N/2); Dh=4*A/per; dp=0; k_=0; tw=np.interp(z,ZT,TWC); tr=lambda y:((y[:,1:]+y[:,:-1])/2*dl).sum(1,keepdims=True)
    V={}
    for path in ('down','up'):
        T=q['T_in']+q['dT']*(s/S/2 if path=='down' else 1-s/S/2); ro,m=rho(T)*q['rho_k'],mu(T)*q['mu_k']; u=md/A/ro; Re=ro*u*Dh/m
        fr=(-1.8*np.log10((q['rough']/Dh/3.7)**1.11+6.9/Re))**-2*q['fric']*q['bend']*(mu(tw)*q['mu_k']/m)**q['hot']; Q=.5*ro*u*u
        dp=dp+tr(fr/Dh*Q); V[path]=u
        k_=k_+(q['Kin'] if path=='down' else q['Kout'])*Q[:,:1]+.5*q['Kturn']*Q[:,-1:]
        i=(pr.sum(1)-1)[:,None]; ua,ub=np.take_along_axis(u,i,1),np.take_along_axis(u,i+1,1); k_=k_+q['Kbif']*.5*np.take_along_axis(ro,i,1)*(ua-ub)**2*np.where((ub<ua)==(path=='down'),1.,.5)
    wet=np.clip((q['level']-z)/(.01*IN)+.5,0,1); vol=tr(N*A*wet)/GAL; j=np.abs(z).argmin(1)[:,None]; g=lambda x:np.take_along_axis(x,j,1)[:,0]
    return dict(dp=((dp+k_)/PSI)[:,0],minor=(k_/PSI)[:,0],tubes=vol[:,0],D=g(h)/g(w),A=g(A),V=g(V['down']),w=g(w),h=g(h),rout=g(r)+g(h))
def rings(p): return (2*math.pi*p['ring_R']*math.pi/4*p['ring_d']**2+2*math.pi*55.9*IN*p['ret_A'])/GAL
def solve_f(Y,y):
    """Y (nf,n) monotonic along f; f where Y=y; nan-free: -1 below the range (shallower than round), 2 above the ceiling"""
    o=np.empty(Y.shape[1])
    for i in range(len(o)):
        a=Y[:,i]; a,b=(a,F) if a[-1]>a[0] else (a[::-1],F[::-1]); o[i]=np.interp(y[i],a,b,left=(-1 if b[0]==0 else 2),right=(2 if b[-1]==1 else -1))
    return o
D0=lambda f:1+f*(DMAX-1)
DMAX=float(model(BASE,1.)['D'][0])
def band(f): q=np.quantile(f,[.05,.5,.95]); n=lambda x:'round or shallower' if x<0 else 'above the ceiling' if x>1 else round(float(D0(x)),2); return dict(p05=n(q[0]),median=n(q[1]),p95=n(q[2]),below_round=float((f<0).mean()),above_ceiling=float((f>1).mean()))
def rankcorr(x,y): a=lambda q:np.argsort(np.argsort(q)); return float(np.corrcoef(a(x),a(y))[0,1])
def main():
    out=dict(D_max=DMAX,check={})
    for f in (0.,.1165,1.):
        m=model(BASE,f,481); h=R.march(soot=2.2606,flat=f)['head']; vo=R.volume(flat=f)['total']/GAL; out['check'][str(f)]=dict(D=float(m['D'][0]),drop_here=float(m['dp'][0]),drop_march=h['dp_total']/PSI,tubes_here=float(m['tubes'][0]),tubes_march=vo)
    p=draw(NS); rg=rings(p); Y=[model(p,f) for f in F]; dp=np.array([y['dp'] for y in Y]); tb=np.array([y['tubes'] for y in Y])
    fd=solve_f(dp,p['dp_print']); cases={}; ff={}
    for n,extra in dict(rings_counted=rg+p['other'],rings_not_counted=0*rg).items():
        ff[n]=x=solve_f(tb+extra,p['fill_print']); both=(fd>=0)&(fd<=1)&(x>=0)&(x<=1)
        V=tb+extra; Ld=np.exp(-.5*((dp-243)/7.0)**2); Lv=np.exp(-.5*((V-104)/1.16)**2); pf=(Ld*Lv).mean(1); pf/=pf.sum(); c=np.cumsum(pf); g=lambda a:round(float(D0(np.interp(a,c,F))),2)
        # how often can a random engine of this family meet both prints, against meeting each alone
        a,b=np.quantile(fd,[.05,.95]),np.quantile(x,[.05,.95]); lo,hi=max(a[0],b[0],0),min(a[1],b[1],1)
        d=np.clip(x,-.2,1.2)-np.clip(fd,-.2,1.2)
        cases[n]=dict(fill_band=band(x),overlap=[round(float(D0(lo)),2),round(float(D0(hi)),2)] if hi>lo else None,fill_deeper_than_drop=float((x>fd).mean()),gap_mean_D=float(d.mean()*(DMAX-1)),gap_sd_D=float(d.std()*(DMAX-1)),joint_D=dict(p05=g(.05),median=g(.5),p95=g(.95)),effective_draws=float((Ld*Lv).sum(1).max()**2/((Ld*Lv)**2).sum(1).max()))
    out.update(drop_band=band(fd),cases=cases,minor_share_at_D=dict(zip([f'{D0(f):.2f}' for f in F[::8]],[float(np.median(Y[i]['minor']/Y[i]['dp'])) for i in range(0,41,8)])),
      drop_vs_D=[[round(D0(f),3)]+[float(q) for q in np.quantile(dp[i],[.05,.5,.95])] for i,f in enumerate(F)],fill_vs_D=[[round(D0(f),3)]+[float(q) for q in np.quantile(tb[i]+rg+p['other'],[.05,.5,.95])] for i,f in enumerate(F)],tubes_vs_D=[[round(D0(f),3)]+[float(q) for q in np.quantile(tb[i],[.05,.5,.95])] for i,f in enumerate(F)])
    out['drivers_drop']=dict(sorted(((k,round(rankcorr(p[k],fd),2)) for k in INP),key=lambda q:-abs(q[1]))[:8]); out['drivers_fill']=dict(sorted(((k,round(rankcorr(p[k],ff['rings_counted']),2)) for k in INP),key=lambda q:-abs(q[1]))[:8])
    # half the draws, other seed, twice the stations: does the band move?
    p2=draw(NS//2,7); Y2=[model(p2,f,241) for f in F[::2]]; G=F[::2]
    def s2(Y,y): return np.array([np.interp(y[i],(a:=Y[:,i]) if a_up else Y[::-1,i],G if a_up else G[::-1],left=-1 if a_up else 2,right=2 if a_up else -1) for i in range(len(y)) for a_up in (Y[-1,i]>Y[0,i],)])
    out['repeat']=dict(drop=band(s2(np.array([y['dp'] for y in Y2]),p2['dp_print'])),fill=band(s2(np.array([y['tubes'] for y in Y2])+rings(p2)+p2['other'],p2['fill_print'])))
    json.dump(out,open(H+'/results.json','w'),indent=1); return out
if __name__=='__main__':
    r=main(); print(json.dumps({k:x for k,x in r.items() if not k.endswith('_vs_D')},indent=1))
