"""Works out the journey of whoever page/ride.config.json names as "traveller", and writes analysis/drop/drop.json for the page.
Kerosene is worked out by analysis/drop/drop.py. This file does liquid oxygen and turbine gas, along any CAD path of cad/out/paths.json.
Speed is computed flow over passage area at that place and moment. Simplifications are listed in remix/README.md."""
import json, math, os, pathlib, subprocess, sys
import numpy as np
from scipy.optimize import brentq
R=pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0,str(R)); from spec import v, PSI, LBM, HP
J=lambda p: json.loads((R/p).read_text())
cfg=J('page/ride.config.json'); who=cfg['traveller']; OUT=R/'analysis/drop/drop.json'
def stop(m): sys.exit('ride.config.json: '+m)
if who not in cfg['travellers']: stop(f'traveller "{who}" is not one of {", ".join(cfg["travellers"])}')
W=cfg['travellers'][who]; P={p['id']:p for p in J('cad/out/paths.json')}
for p in W['paths']:
    if p not in P: stop(f'there is no path "{p}". Paths: {", ".join(P)}')
whatif=R/'remix/out/whatif.json'
if W['fluid']=='kerosene': sys.exit(subprocess.call([sys.executable,str(R/'analysis/drop/drop.py')],env=dict(os.environ,**({'F1_START':'remix/out/start.json'} if whatif.exists() else {}))))
if W['fluid'] not in('oxygen','gas'): stop('fluid must be kerosene, oxygen or gas')
wrong=[p for p in W['paths'] if P[p]['fluid']!={'oxygen':'lox','gas':'exhaust'}[W['fluid']]]
if wrong: stop(f'{wrong[0]} carries {P[wrong[0]]["fluid"]}, not {W["fluid"]}')
st=json.loads(whatif.read_text())['start'] if whatif.exists() else J('analysis/balance/start.json')
TB=np.array(st['rows'],float); C=st['cols']; at=lambda k,t:np.interp(t,TB[:,0],TB[:,C.index(k)]); F={k:float(at(k,8.8)) for k in C}; ev=st['events']
gas=J('analysis/gas/web.json'); zc,rc=(np.array(gas['contour'][k]) for k in 'zr'); o=np.argsort(zc); wall=lambda z:np.interp(z,zc[o],rc[o]); zi,ze=zc.max(),zc.min(); LOX=W['fluid']=='oxygen'; RHO=1140.
def field(b):
    z=np.array(b['z']); r=np.array(b.get('eta',b.get('r'))); k_=np.argsort(z)
    def g(q): a=np.array(q['data'],float)*q['scale']+q['offset']; return (np.exp(a) if q.get('log') else a).reshape(len(z),len(r))
    G={k:g(b[k]) for k in 'MTp'}; return lambda k,zz,rr: np.array([np.interp(y,r,[np.interp(x,z[k_],G[k][k_,j]) for j in range(len(r))]) for x,y in zip(zz,rr)])
X=[];RA=[];V=[];S=[];PR=[];TK=[]          # place, passage radius, full-thrust speed, stage, full-thrust pressure in bar, temperature
def add(x,r,u,s,p,t):
    n=len(x); X.extend(np.asarray(x,float)); RA.extend(np.broadcast_to(r,n)); V.extend(np.broadcast_to(u,n)); S.extend([s]*n if isinstance(s,str) else s); PR.extend(np.broadcast_to(p,n)); TK.extend(np.broadcast_to(t,n))
fold=lambda x,n: np.column_stack([np.interp(np.linspace(0,1,n),np.linspace(0,1,len(x)),x[:,i]) for i in range(3)])
b=PSI/1e5; cp=v('turb_bhp')*HP/(v('turb_mdot')*LBM)/((v('turb_tin')-v('turb_tout'))/1.8); RG=cp*.1/1.1; T1,T2=(v('turb_tin')+459.67)/1.8,(v('turb_tout')+459.67)/1.8   # gas: gamma 1.10 assumed, as in analysis/gas
if LOX:
    for name in W['paths']:
        x=np.array(P[name]['points'],float); A=np.array(P[name]['area_m2'],float); d=np.hypot(x[:,0]-1.27,x[:,1]); m=(F['lox_kg_s']+F['gg_lox'])/2; n=len(x); i0=int(np.argmax(A<2e-3)); i1=int(np.argmax(d>.4))
        s=['inlet' if i<i0-3 else 'impeller' if i<=i0 else 'volute' if i<i1 else 'duct' for i in range(n)]; s[-7:]=['valve']*4+['dome']*3
        pin,po=v('lox_pin')*b,F['po_bar']; pr=[pin if q=='inlet' else pin+(po-pin)*.6 if q=='impeller' else po if q in('volute','duct') else po-v('dp_valve_lox')*b if q=='valve' else F['pc_bar']+v('dp_inj_lox')*b for q in s]
        scroll=np.array([i>=i0 and i<i1 for i in range(n)]); Q=np.where(scroll,A[i1-1],np.maximum(A,2e-3))     # the snail shell gathers flow as it widens, so its speed stays about even: exit area for all of it
        add(x,np.sqrt(np.maximum(A,2e-3)/math.pi),m/(RHO*Q),s,pr,90.)
    e=X[-1]; r0,a=np.hypot(e[0],e[1]),math.atan2(e[1],e[0]); vj=.8*math.sqrt(2*v('dp_inj_lox')*PSI/RHO); h=np.linspace(e[2],zi,8)[1:]; add(np.c_[np.full(7,e[0]),np.full(7,e[1]),h],.004,vj,'injector',F['pc_bar']+5,90.)
else:
    for name in W['paths']:
        x=np.array(P[name]['points'],float); A=np.array(P[name]['area_m2'],float); n=len(x); m=v('turb_mdot')*LBM; hot='hot' in name
        s=['gas generator' if i<8 else 'turbine' if i<17 else 'exhaust duct' for i in range(n)] if hot else ['collar']*n
        p=np.array([F['pgg_bar'] if i<8 else np.interp(i,[8,11,16],[F['pgg_bar']*.6,F['pgg_bar']*.09,v('turb_pout')*b]) if i<17 else v('turb_pout')*b for i in range(n)]) if hot else np.linspace(v('turb_pout')*b,v('turb_pout')*b*.8,n)
        t=np.array([T1 if i<8 else np.interp(i,[8,16],[T1,T2]) for i in range(n)]) if hot else np.full(n,T2); share=1. if hot else .5*np.linspace(1,.12,n)     # half goes each way round, and leaks out through the slots as it goes
        add(x,np.sqrt(A/math.pi/(1. if not hot else 2.5)).clip(.03,.3),np.minimum(m*share*RG*t/(p*1e5*A),np.sqrt(1.1*RG*t)),s,p,t)     # never above the local speed of sound: the jets between the blades are faster and are not followed
    e=X[-1]; a=math.atan2(e[1],e[0]); r0=np.hypot(e[0],e[1])
L1=len(X); ca,sa=math.cos(a),math.sin(a)
if W.get('then')=='film':
    zf=np.linspace(e[2]-.05,ze,40); pw=np.interp(zf,np.array(gas['wall']['z'])[::-1],np.array(gas['wall']['p'])[::-1]); t=T2*(pw/(v('turb_pout')*PSI))**(.1/1.1); rr=wall(zf)-.02; add(np.c_[rr*ca,rr*sa,zf],.3,np.sqrt(2*cp*np.maximum(T2-t,1.)),['fire']*12+['nozzle']*28,pw/1e5,t); eta=.97; re=wall(ze)
else:
    eta=min(.9,r0/wall(zi)); N=field(gas['nozzle_field']); zg=np.r_[np.linspace(zi-.004,0,26),np.linspace(0,ze,50)[1:]]; q=np.full(len(zg),eta); t,m=N('T',zg,q),N('M',zg,q); u=m*np.sqrt(1.15*8314/22.5*t); k=np.clip((zi-zg)/.35,0,1)**1.5     # burning over about 0.35 m: assumed
    add(np.c_[eta*wall(zg)*ca,eta*wall(zg)*sa,zg],wall(zg),vj+(u-vj)*k,['fire' if z>.05 else 'throat' if z>-.15 else 'nozzle' for z in zg],N('p',zg,q)/1e5,90+(t-90)*np.clip((zi-zg)/.2,0,1)); re=eta*wall(ze)
B=field(gas['plumes']['sea_level']); zp=np.linspace(ze-.15,-26,60); q=np.full(60,re); t=B('T',zp,q); u=np.maximum(B('M',zp,q)*np.sqrt(1.15*8314/22.5*t),300.) if LOX else np.full(60,V[-1]); add(np.c_[np.full(60,re*ca),np.full(60,re*sa),zp],2.,u,'plume',B('p',zp,q)/1e5,t)
X=np.array(X); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]; keep=np.r_[True,np.diff(L)>1e-6]; X,L=X[keep],L[keep]; RA,V,PR,TK=(np.array(q,float)[keep] for q in (RA,V,PR,TK)); S=[s for s,k in zip(S,keep) if k]; LI=L[S.index('fire')]
def march(t0,dt=2e-4):
    s,t,out=0.,t0,[(t0,0.)]
    while s<L[-1] and t<12:
        h=dt if s<LI and LOX else 2e-5; f=lambda s,t: np.interp(s,L,V)*(max(at('lox_kg_s',t)/F['lox_kg_s'],1e-3) if LOX and s<LI else 1.)     # gas keeps its speed when pressure is low
        k=f(s,t); s+=h*f(s+h*k/2,t+h/2); t+=h; out.append((t,s))
    return np.array(out)
arrive=lambda t0:(lambda m:m[np.argmax(m[:,1]>=LI),0])(march(t0,1e-3))
if LOX: goal=ev['Chamber lights']+.4; t0=brentq(lambda x:arrive(x)-goal,ev['LOX valves open']+.05,goal-.02,xtol=.003)
else: t0=ev['90 % thrust']
m=march(t0); half=march(t0,1e-4); tA=[q[np.argmax(q[:,1]>=LI),0] for q in (m,half)]
s=np.unique(np.r_[np.linspace(0,LI,420),np.linspace(LI,L[-1],150)]); t=np.interp(s,m[:,1],m[:,0]); I=lambda a:np.interp(s,L,a); sg=[S[min(np.searchsorted(L,x),len(S)-1)] for x in s]; sg[-1]='plume'
g=at('po_bar',t)/F['po_bar'] if LOX else at('pgg_bar',t)/F['pgg_bar']; pc=at('pc_bar',t)/F['pc_bar']; pr=np.where(s<LI,I(PR)*g,I(PR)*np.where(np.array(sg)=='plume',1,pc)); vel=np.gradient(s,t); names=list(dict.fromkeys(sg)); r=lambda a,n:[float(f'%.{n}g'%x) for x in a]
sm={k:dict(t_in=float(t[sg.index(k)]),true_s=float(sum(np.diff(t)[i] for i in range(len(t)-1) if sg[i]==k)),vmax=float(max(vel[i] for i in range(len(t)) if sg[i]==k))) for k in names}
json.dump(dict(traveller=who,all_swept=True,enter_t=float(t0+(.02 if LOX else .0004)),launch_t=float(t0),fire_t=float(tA[0]),fire_t_half_step=float(tA[1]),end_t=float(t[-1]),length_m=float(s[-1]),liquid_m=float(LI),angle=a,stages=sm,t=[round(float(q),7) for q in t],xyz=[r(q,5) for q in np.c_[I(X[:,0]),I(X[:,1]),I(X[:,2])]],R=r(I(RA),4),v=r(vel,4),p_bar=r(pr,4),T=r(I(TK),4),stage=[names.index(q) for q in sg],stage_names=names),open(OUT,'w'))
print(f'{W["name"]}: sets out at {t0:.3f} s, {L[-1]:.1f} m, leaves the passages at {tA[0]:.4f} s (half step {tA[1]:.4f})')
for k,q in sm.items(): print(f'  {k:14s} in at {q["t_in"]:.4f} s, takes {q["true_s"]*1e3:7.2f} ms, up to {q["vmax"]:.0f} m/s')
