"""Everything for the F-1: python run_all.py nozzle | sens | plumes | export | all.   Results: results.json, state/*.npz, web.json"""
import sys,os,json,time,numpy as np
import combustion, spec, geom, nozzle_fv as N, plume_fv as P, moc, export as E
from gasmodel import Gas
HERE=os.path.dirname(os.path.abspath(__file__)); ST=os.path.join(HERE,'state'); os.makedirs(ST,exist_ok=True); RF=os.path.join(HERE,'results.json')
PA=14.696*spec.PSI; LBF=spec.LBF
def save(k,v):
    d=json.load(open(RF)) if os.path.exists(RF) else {}
    d[k]=v; json.dump(d,open(RF,'w'),indent=1,default=float)
def us76(z):
    h=6356766*z/(6356766+z)
    for hb,Tb,L,pb in ((0,288.15,-6.5e-3,101325.),(11000,216.65,0,22632.1),(20000,216.65,1e-3,5474.89),(32000,228.65,2.8e-3,868.02),(47000,270.65,0,110.91),(51000,270.65,-2.8e-3,66.939),(71000,214.65,-2e-3,3.9564)):
        if h>=hb: b=(hb,Tb,L,pb)
    hb,Tb,L,pb=b; T=Tb+L*(h-hb); p=pb*np.exp(-0.0341632*(h-hb)/Tb) if L==0 else pb*(Tb/T)**(0.0341632/L); return T,p,p/(287.053*T)
class Film:
    """turbine exhaust as a one-dimensional isentropic layer between extension wall and core.
    m=167 lb/s, T0=1138 F and p0=58 psia published. cp from the published turbine power: P=m cp (Tin-Tout). gamma 1.10 assumed (fuel-rich RP-1 gas)."""
    def __init__(s,gam=1.10):
        s.m=spec.v('turb_mdot')*spec.LBM; s.cp=spec.v('turb_bhp')*spec.HP/s.m/((spec.v('turb_tin')-spec.v('turb_tout'))/1.8)
        s.T0=(spec.v('turb_tout')+459.67)/1.8; s.p0=spec.v('turb_pout')*spec.PSI; s.g=gam; s.R=s.cp*(gam-1)/gam
    def at(s,p):
        T=s.T0*(p/s.p0)**((s.g-1)/s.g); V=np.sqrt(2*s.cp*(s.T0-T)); rho=p/(s.R*T); return T,V,rho
def displaced(r,x10,x1,pw_of_x,film):
    """core boundary: extension wall minus film; film enters in three equal parts at the 10:1 step and at 117 and 140 in below the throat,
    the simplification NASA used in 1993 (NTRS 19950017010 p1440-1442; the engine has 1 large and 21 smaller slots), each spread over about 5 in"""
    from scipy.interpolate import CubicSpline
    X=np.linspace(x10,x1,140); T,V,rho=film.at(pw_of_x(X)); s=sum(np.clip((X-c)/.12,0,1)**2*(3-2*np.clip((X-c)/.12,0,1)) for c in (x10,2.97,3.55))/3; A=film.m*s/(rho*V); d=r(X)-np.sqrt(r(X)**2-A/np.pi)
    D=lambda x:np.where(x>x10,np.interp(x,X,d),0.); x=np.unique(np.concatenate([np.linspace(-1.2,x10,1500),X])); 
    f=CubicSpline(x[x<=x1],(r(x)-D(x))[x<=x1]); return f,f.derivative(),float(A[-1])
def film_nozzle(gas,run,r,x1,it=2):
    """run(rfun,drfun)->(x_wall,p_wall,F_core)"""
    x10=-spec.v('z_exit_tubes')*spec.IN; fl=Film(); f,df=r,r.derivative(); h=[]
    for k in range(it+1):
        xw,pw,F,obj=run(f,df)
        if k==0: F0=F
        if k==it: break
        f,df,Af=displaced(r,x10,x1,lambda X:np.interp(X,xw,pw),fl)
    pe=pw[-1]; T,V,rho=fl.at(pe); Ff=fl.m*V+pe*Af
    return dict(F_core=F,F_film=Ff,F_vac=F+Ff,F_vac_nofilm=F0,film_V=V,film_T=T,film_A=Af,film_thickness=float(r(x1)-f(x1)),film_cp=fl.cp,film_R=fl.R,p_wall_exit=pe),obj,(xw,pw),f
def fv_run(gas,ni,nj,x0,x1,n=14000,tol=3e-8):
    st={}
    def go(f,df):
        t=time.time()
        if 'W' in st:
            X,Y=N.grid(ni,nj,f,x0,x1); s=N.Solver(X,Y,gas,st['W'],N.inflow(gas)); s.run(n,every=250,tol=tol)
        else: s=N.solve(ni,nj,gas,f,x0,x1,n=n,tol=tol)
        st['W']=s.W[2:-2,2:-2].copy(); w=N.wall_values(s); print('   FV',ni,nj,'F',N.thrust(s)[0]/LBF,'res',s.hist[-1],round(time.time()-t),'s',flush=True); return w[0],w[2],N.thrust(s)[0],s
    return go
def summary(res,gas,s=None):
    Ae=np.pi*spec.r_eps(16)**2; o=dict(res); o.update(F_vac_lbf=res['F_vac']/LBF,F_sl_lbf=(res['F_vac']-PA*Ae)/LBF,F_vac_nofilm_lbf=res['F_vac_nofilm']/LBF,p_wall_exit_psia=res['p_wall_exit']/spec.PSI)
    return o
def exit_mean(s):
    p=s.W[-3,2:-2,3]; y=s.Y[-1]; a=np.diff(y**2); return float((p*a).sum()/a.sum()),float(p[0])
def nozzle(wall=geom.wall,key='nozzle',tag=''):
    comb=combustion.main(); gas=Gas('shifting'); r,dr,(x0,x1),_=wall(); out={}
    p=gas.p_sup(16.0); q=np.log(p); rho=np.exp(np.interp(q,gas.lpu,gas.lrt)); V=np.interp(q,gas.lpu,gas.Vt); At=np.pi*r(0)**2; F1=(rho*V*V+p)*16*At
    out['q1d']=dict(F_vac_nofilm_lbf=F1/LBF,p_exit_psia=p/spec.PSI)
    for nj in (40,80,160):
        def go(f,df):
            o=moc.march(gas,f,df,x1,nj); return o['x'],o['pw'],o['F_wall'],o
        res,o,w,f=film_nozzle(gas,go,r,x1); R=summary(res,gas); R['Cd']=o['Cd']; R['F_exit_route_lbf']=o['F_exit']/LBF; out[f'moc_{nj}']=R; print('MOC',nj,R['F_vac_lbf'],R['F_vac_nofilm_lbf'],R['p_wall_exit_psia'],flush=True)
        save(key,out)
    np.savez(ST+f'/moc{tag}.npz',x=w[0],pw=w[1])
    for mode in ('shifting','frozen'):
        gas=Gas(mode)
        for ni,nj in ((80,26),(120,39),(180,58)) if mode=='shifting' else ((120,39),):
            res,s,w,f=film_nozzle(gas,fv_run(gas,ni,nj,x0,x1),r,x1); R=summary(res,gas); m=N.thrust(s); R['Cd']=m[1]/(gas.q1d()[0]*At); R['p_exit_mean_psia'],R['p_exit_axis_psia']=[q/spec.PSI for q in exit_mean(s)]
            out[f'fv_{mode}_{ni}x{nj}']=R; print('FV',mode,ni,nj,{k:round(float(v),4) for k,v in R.items()},flush=True); save(key,out)
            if mode=='shifting': np.savez(ST+f'/nozzle{tag}.npz',X=s.X,Y=s.Y,W=s.W,FI=s.FI[-1],film_t=res['film_thickness'])
def sens():
    """thrust (no film) against the uncertain geometry: exit plane +/-3 in, wall radius +/-0.5 in over the mid nozzle (digitising error), throat arc radius"""
    gas=Gas(); out={}; base=None; W0=list(spec.WALL)
    def bump(d): return [(z,q+d*np.exp(-((z+50)/28)**2) if z<-8 else q) for z,q in W0]
    for name,k,d in (('base',None,0),('z_exit -3 in','z_exit',3),('z_exit +3 in','z_exit',-3),('wall radius +0.5 in','wall',.5),('wall radius -0.5 in','wall',-.5),('throat arc 0.6 Rt','rd',.6),('throat arc 0.25 Rt','rd',.25)):
        old=spec.P['z_exit']['value']
        if k=='z_exit': spec.P['z_exit']['value']=old+d
        if k=='wall': spec.WALL[:]=bump(d)
        r,dr,(x0,x1),_=geom.wall(rd=d if k=='rd' else geom.RD); spec.P['z_exit']['value']=old; spec.WALL[:]=W0
        o=moc.march(gas,r,dr,x1,80); s=N.solve(80,26,gas,r,x0,x1,n=8000,tol=3e-7); a,b=o['F_wall']/LBF,N.thrust(s)[0]/LBF; base=base or (a,b)
        out[name]=dict(moc_lbf=a,fv_lbf=b,d_moc=a-base[0],d_fv=b-base[1],p_wall_exit_psia_fv=N.wall_values(s)[2][-1]/spec.PSI); print(name,out[name],flush=True); save('sensitivity',out)
def cases():
    T,p,rh=us76(13700.); M=np.sqrt(3.68e4/(.7*p)); a=np.sqrt(1.4*287.053*T); T2,p2,r2=us76(68426.)
    return dict(sea_level=dict(amb=(1.225,0.,0,PA),L=45.,H=14.,frac=.5,kx=1.6,X=42.,R=3.6,meta=dict(altitude_m=0,t_s=0,flight_mach=0,event='pad, still air')),
      max_q=dict(amb=(rh,M*a,0,p),L=62.,H=24.,frac=.4,kx=2.,X=58.,R=9.,meta=dict(altitude_m=13700,t_s=82.0,flight_mach=round(float(M),2),event='maximum dynamic pressure, AS-510 (Boeing D5-15560-10 table 2-II)')),
      cutoff=dict(amb=(r2,2380.9,0,p2),L=170.,H=130.,frac=.22,kx=5.,X=120.,R=75.,meta=dict(altitude_m=68426,t_s=159.56,flight_mach=round(float(2380.9/np.sqrt(1.4*287.053*T2)),2),event='outboard engine cutoff, AS-510 (Boeing D5-15560-10 table B-III)')))
def solver_amb(name,c,prof):
    '''what the solver sees outside: real air in flight, light co-moving gas on the pad (see plume_fv)'''
    if name!='sea_level': return c['amb'],Gas()
    q=prof(np.array([1.0])); return (P.LIGHT*float(q[0][0]),P.COFLOW*float(q[1][0]),0.,c['amb'][3]),Gas(stretch=14.,n=40000)
def profile():
    d=np.load(ST+f'/nozzle.npz'); gas=Gas(); X,Y,W=d['X'],d['Y'],d['W']; y=.5*(Y[-1,1:]+Y[-1,:-1]); w=W[-3,2:-2]; yw=Y[-1,-1]; Re=spec.r_eps(16); fl=Film(); pe=float(np.exp(np.interp(yw,y,np.log(w[:,3])))); T,V,rho=fl.at(pe); th=np.arctan(geom.wall()[1](X[-1,-1]))
    def prof(q):
        o=[np.interp(q,y,w[:,k]) for k in range(4)]; k=q>yw                            # film ring: its own p, rho, V (EOS of the core gas)
        for i,v in enumerate((rho,V*np.cos(th),V*np.sin(th),pe)): o[i]=np.where(k,v,o[i])
        return o
    return gas,prof,Re,X[-1,-1]
def plumes(which=None,grids=((170,64),(255,96),(380,144)),resume=False):
    gas,prof,Re,x1=profile(); out=json.load(open(RF)).get('plumes',{}) if os.path.exists(RF) else {}
    for name,c in cases().items():
        if which and name not in which: continue
        amb,gas=solver_amb(name,c,prof)
        s=None
        for ni,nj in (grids if name=='sea_level' else ((115,43),(170,64),(255,96))):                      # each grid starts from the coarser answer
            fn=ST+f'/plume_{name}_{ni}x{nj}.npy'; t=time.time()
            if resume and os.path.exists(fn): X,Y=P.grid(ni,nj,c['L'],c['H'],Re,c['frac'],c['kx']); s=P.Solver(X,Y,gas,np.load(fn),np.zeros((nj,4)),top=np.array(amb)); continue
            W0=None if s is None else P.transfer(s,ni,nj,c['L'],c['H'],Re,c['frac'],c['kx'])
            s=P.solve(gas,prof,Re,amb,c['L'],c['H'],ni,nj,n=int((40 if W0 is None else 16)*ni),frac=c['frac'],kx=c['kx'],tol=1e-9,W0=W0); np.save(fn,s.W[2:-2,2:-2]); xs=P.axis_shocks(s); bx,br=P.boundary(s); f=s.fields(); pc=f[5][:,1]
            k=[i for i in range(3,len(bx)-3) if br[i]==br[i-3:i+4].min() and br[i]<.98*br[max(0,i-ni//4):i+1].max() and bx[i]>2]
            R=dict(axis_shocks_m=[round(float(x),2) for x in xs],boundary_max_m=float(br.max()),boundary_max_at_m=float(bx[br.argmax()]),boundary_necks_m=[round(float(bx[i]),2) for i in k],M_max=float(f[7][:,0].max()),T_max_axis_K=float(f[6][:,0].max()),M_axis_max=float(f[7][:,0].max()),residual=s.hist[-1],amb=list(map(float,c['amb'])),slipline_min_m=float(br[1:].min()))
            out[f'{name}_{ni}x{nj}']=R; save('plumes',out); print(name,ni,nj,round(time.time()-t),'s',R,flush=True); (None if name=='max_q' and ni>170 else np.savez_compressed(ST+f'/plume_{name}.npz',X=s.X,Y=s.Y,W=s.W))      # max_q: on the fine grid the plume edge rolls up beyond 25 m and never settles, so the page gets the medium one
        export()
def separation(pw,Mw,xw,frac):
    '''NASA SP-8120 (NTRS 19770009165) p17: separation when pwall/pa = 0.583 (pa/pc)^0.195, a fit to short contoured nozzles. Returns x of separation or None'''
    k=(xw>0.05)&(frac*pw<=PA*.583*(PA/(frac*spec.v('pc_stag')*spec.PSI))**.195); return float(xw[k][0]) if k.any() else None
WINDOW=dict(start_15=6.,start_40=11.,start_75=36.)      # metres below the exit that are exported; behind the Mach disc of the two low-pressure cases the wake is unsteady and the computed picture loses meaning further down
START=dict(start_15=.15,start_40=.40,start_75=.75)
def start(ni=230,nj=88):
    '''sea-level plumes while chamber pressure rises, each as a steady state. The nozzle field is the full-pressure one with p and rho scaled (inviscid flow is
    pressure-independent; the shift of the chemistry is ignored). Where the wall pressure falls below the separation limit the inviscid nozzle flow is wrong,
    so the jet is taken to leave the wall there and to issue as a free jet from that station into air at ambient pressure. No turbine exhaust film.'''
    d=np.load(ST+f'/nozzle.npz'); g0=Gas(); s=N.Solver(d['X'],d['Y'],g0,d['W'][2:-2,2:-2],N.inflow(g0)); s.W[:]=d['W']; xw,yw,pw,Tw,Mw=N.wall_values(s); out={}
    for name,fr in START.items():
        t=time.time(); xs=separation(pw,Mw,xw,fr); xs_=xs if xs else xw[-1]; i=int(np.argmin(np.abs(xw-xs_))); w=s.W[2+i,2:-2].copy(); w[:,0]*=fr; w[:,3]*=fr; y=.5*(s.Y[i,1:]+s.Y[i,:-1]); Re=float(yw[i])
        prof=lambda q:[np.interp(q,y,w[:,k]) for k in range(4)]; q=prof(np.array([.5*Re])); amb=(P.LIGHT*float(q[0][0]),P.COFLOW*float(q[1][0]),0.,PA); st=14./min(1,fr*2); gas=Gas(stretch=st,n=60000)
        L=20.+25*fr; a=P.solve(gas,prof,Re,amb,L,9.,ni,nj,n=40*ni,frac=.5,kx=1.8,tol=1e-9); bx,br=P.boundary(a); f=a.fields()
        out[name]=dict(fraction=fr,separated=bool(xs),x_start=float(xw[i]),r_start=Re,area_ratio_start=float((Re/spec.r_eps(1))**2),M_wall=float(Mw[i]),p_wall_over_pa=float(fr*pw[i]/PA),p_wall_min_over_pa=float(fr*pw[xw>.05].min()/PA),axis_shocks_from_exit_m=[float(v+xw[i]-xw[-1]) for v in P.axis_shocks(a)],M_axis_min=float(f[7][:,0].min()),residual=a.hist[-1])
        print(name,round(time.time()-t),out[name],flush=True); save('start_plumes',out); np.savez_compressed(ST+f'/plume_{name}.npz',X=a.X,Y=a.Y,W=a.W,amb=amb,stretch=st,x0=float(xw[i]),L=L)
def wander(n=6000,every=250):
    '''the start plumes with a Mach disc never settle. Continue each from its stored state and record the strongest compression on the axis, metres below the exit.'''
    R=json.load(open(HERE+'/results.json'))['start_plumes']; xe=float(np.load(ST+'/nozzle.npz')['X'][-1,0])
    for name in START:
        q=np.load(ST+f'/plume_{name}.npz'); W=q['W']; s=P.Solver(q['X'],q['Y'],Gas(stretch=float(q['stretch']),n=60000),W[2:-2,2:-2],W[1,2:-2],top=np.array(q['amb'])); s.W[:]=W; s.floor=(q['amb'][0]*1e-7,q['amb'][3]*1e-6); o=[]
        for _ in range(n//every):
            s.run(every,cfl=.7,every=every,tol=0); f=s.fields(); x=f[0][:,0]; m=x+float(q['x0'])-xe<WINDOW[name]; d=np.gradient(np.log(f[5][:,0]),x); d[:3]=0; d[~m]=0; o.append(float(x[np.argmax(d)]+float(q['x0'])-xe))
        o=np.array(o); R[name]['strongest_axis_shock_from_exit_m']=dict(mean=round(float(o.mean()),2),lo=round(float(o.min()),2),hi=round(float(o.max()),2),first_half=round(float(o[:len(o)//2].mean()),2),second_half=round(float(o[len(o)//2:].mean()),2)); print(name,R[name]['strongest_axis_shock_from_exit_m'],np.round(o,2).tolist(),flush=True)
    save('start_plumes',R)
def edges():
    '''edge radius of each stored plume at five stations and axis pressure at 24, kept in results.json as the reference for check_web.py'''
    R=json.load(open(RF)); gas,prof,Re,x1=profile(); C=cases()
    for name in list(C)+list(START):
        q=np.load(ST+f'/plume_{name}.npz'); st=name in START
        if st: g,amb,X,off=Gas(stretch=float(q['stretch']),n=60000),q['amb'],WINDOW[name],float(q['x0'])-x1
        else: amb,g=solver_amb(name,C[name],prof); X,off=C[name]['X'],0.
        s=P.Solver(q['X'],q['Y'],g,q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=np.array(amb)); bx,br=P.boundary(s); v=off+(X-off)*np.array([.1,.3,.5,.7,.9])
        e=dict(x_from_exit_m=[round(float(a),3) for a in v],r_m=[round(float(a),4) for a in np.interp(v-off,bx,br)]); f=s.fields(); u=off+(X-off)*np.linspace(.04,.96,24); e['axis']=dict(x_from_exit_m=[round(float(a),3) for a in u],p_Pa=[float(f'{a:.5g}') for a in np.exp(np.interp(u-off,f[0][:,0],np.log(f[5][:,0])))]); R.setdefault('plume_edges',{})[name]=e
    json.dump(R,open(RF,'w'),indent=1,default=float)
def twostarts(name):
    '''one plume from an eased and from an abrupt start: is the shock pattern the same? Written to twostarts_<name>.json; nothing else is changed'''
    gas,prof,Re,x1=profile(); out={}
    for start in ('eased','abrupt'):
        if name=='sea_level':
            c=cases()[name]; amb,g=solver_amb(name,c,prof); X0=0.; s=P.solve(g,prof,Re,amb,c['L'],c['H'],170,64,n=6800,frac=c['frac'],kx=c['kx'],tol=1e-9,ease=start=='eased'); W=c['X']
        else:
            q=np.load(ST+f'/plume_{name}.npz'); w=q['W'][1,2:-2]; y=.5*(q['Y'][0,1:]+q['Y'][0,:-1]); m=json.load(open(HERE+'/results.json'))['start_plumes'][name]; Re_=m['r_start']; j=y<Re_; amb=tuple(q['amb']); X0=float(q['x0'])-x1
            s=P.solve(Gas(stretch=float(q['stretch']),n=60000),lambda z:[np.interp(z,y[j],w[j,k]) for k in range(4)],Re_,amb,float(q['L']),9.,230,88,n=9200,frac=.5,kx=1.8,tol=1e-9,ease=start=='eased'); W=WINDOW[name]
        f=s.fields(); x=f[0][:,0]+X0; m=x<W; o=[float(v+X0) for v in P.axis_shocks(s) if v+X0<W]; d=np.gradient(np.log(f[5][:,0]),x); d[:3]=0; d[~m]=0
        out[start]=dict(axis_shocks_from_exit_m=[round(v,2) for v in o],strongest_m=round(float(x[np.argmax(d)]),2),M_axis_min=round(float(f[7][m,0].min()),2),residual=float(s.hist[-1])); print(name,start,out[start],flush=True)
    json.dump(out,open(HERE+f'/twostarts_{name}.json','w'),indent=1)
def streamline(s,plume,x1,r0=None,n=400):
    '''path of a gas particle from the injector face at mid radius to the end of the plume window.
    The path and p are from the ideal gas solution. The real engine passes 5,569 lb/s at the same pressures where the ideal gas passes 7.9 % less, so at equal momentum flux
    its gas is slower by the c* efficiency: V and t below carry that factor (V_factor). T is the ideal value, not corrected.'''
    c=json.load(open(HERE+'/combustion.json')); vf=c['eta_cstar_shifting']
    from scipy.interpolate import RegularGridInterpolator as RGI
    xc,yc,rh,u,v,p,T,M=s.fields(); T2,_=P.clean(plume); a=plume.fields(); r0=r0 or .25*spec.v('d_injector_face')*spec.IN
    eta=np.linspace(0,1,200); rw=s.Y[:-1,-1]*.5+s.Y[1:,-1]*.5; A=[np.array([np.interp(eta*rw[i],yc[i],q[i]) for i in range(len(rw))]) for q in (u,v,p,T)]
    fi=[RGI((xc[:,0],eta),q,bounds_error=False,fill_value=None) for q in A]; fp=[RGI((a[0][:,0],a[1][0]),q,bounds_error=False,fill_value=None) for q in (a[3],a[4],a[5],T2)]
    def at(x,y):
        if x<=x1: return [float(f((x,y/np.interp(x,xc[:,0],rw)))) for f in fi]
        return [float(f((x-x1,abs(y)))) for f in fp]
    x,y,t=float(s.X[0,0]),r0,0.; out=[]; xe=x1+cases()['sea_level']['X']
    while x<xe:
        q=at(x,y); V=np.hypot(q[0],q[1]); out.append((x,y,t,V,q[3],q[2])); h=(.01 if x<x1 else .06)/V
        k=at(x+h/2*q[0],y+h/2*q[1]); x+=h*k[0]; y+=h*k[1]; t+=h
    o=np.array(out); g=np.linspace(0,1,n)*(len(o)-1); o=np.array([np.interp(g,np.arange(len(o)),c) for c in o.T])
    return dict(z=E.rl(-o[0],3),r=E.rl(o[1],4),t=E.rl(o[2]/vf,6),V=E.rl(o[3]*vf,0),V_factor=round(vf,4),T=E.rl(o[4],0),p=E.rl(o[5],0))
def light():
    '''bias of the light-gas stand-in for still air: first two shock positions and first neck, half and double density'''
    out={}
    for L in (.015,.03,.06):
        P.LIGHT=L; gas0,prof,Re,x1=profile(); c=cases()['sea_level']; amb,gas=solver_amb('sea_level',c,prof); s=P.solve(gas,prof,Re,amb,30.,c['H'],160,64,n=6000,frac=c['frac'],kx=1.2,tol=1e-9)
        bx,br=P.boundary(s); k=np.argmin(np.where((bx>3)&(bx<11),br,9)); out[str(L)]=dict(shocks=P.axis_shocks(s).tolist(),neck_x=float(bx[k]),neck_r=float(br[k]),res=s.hist[-1]); print(L,out[str(L)],flush=True); save('light_gas_bias',out)
def export():
    d=np.load(ST+f'/nozzle.npz'); gas=Gas(); s=N.Solver(d['X'],d['Y'],gas,d['W'][2:-2,2:-2],N.inflow(gas)); s.W[:]=d['W']; xw,yw,pw,Tw,Mw=N.wall_values(s); z,rr=spec.contour(200); x1=d['X'][-1,-1]; pl={}
    for name,c in cases().items():
        fn=ST+f'/plume_{name}.npz'
        if not os.path.exists(fn):
            old=json.load(open(HERE+'/web.json'))['plumes'].get(name) if os.path.exists(HERE+'/web.json') else None     # keep the last exported one until it is rerun
            if old: old['stale']=True; pl[name]=old
            continue
        amb,gp=solver_amb(name,c,profile()[1]); q=np.load(fn); a=P.Solver(q['X'],q['Y'],gp,q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=np.array(amb)); bx,br=P.boundary(a)
        pl[name]=E.plume_block(a,bx,br,x1,c['X'],c['R'],T_air=c['amb'][3]/c['amb'][0]/287.053,M_air=c['meta']['flight_mach'],p_ambient=round(float(c['amb'][3]),2),**c['meta'])
    q=np.load(ST+'/plume_sea_level.npz'); amb,gp=solver_amb('sea_level',cases()['sea_level'],profile()[1]); a=P.Solver(q['X'],q['Y'],gp,q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=np.array(amb)); sl=streamline(s,a,x1)
    R=json.load(open(RF))
    for name in START:
        fn=ST+f'/plume_{name}.npz'
        if not os.path.exists(fn): continue
        q=np.load(fn); m=R['start_plumes'][name]; a=P.Solver(q['X'],q['Y'],Gas(stretch=float(q['stretch']),n=60000),q['W'][2:-2,2:-2],np.zeros((q['X'].shape[1]-1,4)),top=q['amb']); bx,br=P.boundary(a)
        pl[name]=E.plume_block(a,bx,br,float(q['x0']),min(float(q['L'])*.93,x1-float(q['x0'])+WINDOW[name]),3.,nz=90,nr=26,T_air=288.15,M_air=0.,p_ambient=round(PA),altitude_m=0,pc_fraction=m['fraction'],separated=m['separated'],z_leaves_wall=round(-m['x_start'],3))
    E.write(HERE+'/web.json',dict(z=E.rl(z,4),r=E.rl(rr,4)),dict(z=E.rl(-xw,4),r=E.rl(yw,4),p=E.rl(pw,0),T=E.rl(Tw,0),M=E.rl(Mw,3)),E.nozzle_block(s),pl,
      dict(contour_used='spec.contour(), digitised from the NASA 1993 mesh, NTRS 19950017010',kind='computed: analysis/gas/run_all.py',gas='LOX/RP-1 shifting equilibrium, O/F 2.40, 982 psia (NASA CEA data)',model='inviscid axisymmetric Euler; single engine; no mixing or afterburning',wall='gas state at the core/film boundary; between the 10:1 plane and the exit this lies inside the metal wall by the turbine exhaust film'),streamline=sl)
    print('web.json',os.path.getsize(HERE+'/web.json'),list(pl),flush=True)
if __name__=='__main__':
    a=sys.argv[1:] or ['all']
    if a[0] in('nozzle','all'): nozzle()
    if a[0] in('sens','all'): sens()
    if a[0] in('plumes','all'): plumes(a[1:] or None)
    if a[0]=='export': export()
    if a[0]=='start': start()
    if a[0]=='light': light()
    if a[0]=='wander': wander()
    if a[0]=='twostarts': [twostarts(k) for k in a[1:]]
    if a[0]=='edges': edges()
