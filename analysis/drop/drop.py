"""One drop of kerosene, followed through the F-1 while it starts.
Path: CAD centre-lines (cad/out/paths.json). Speed: computed flow / passage area at each place and instant.
Flow: analysis/balance/start.json. Tubes: analysis/thermal/web.json. Fire: analysis/gas/web.json.
Launch time is solved so the drop reaches the injector just after the glycol prefill has gone: among the first kerosene to burn."""
import json, math, os, pathlib, sys
import numpy as np
from scipy.optimize import brentq
R_=pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0,str(R_)); from spec import v, LBM, PSI
J=lambda p: json.loads((R_/p).read_text())
RHO=808.; st=J(os.environ.get('F1_START','analysis/balance/start.json')); C={k:i for i,k in enumerate(st['cols'])}; TB=np.array(st['rows']); tt=TB[:,0]
col=lambda k:TB[:,C[k]]; at=lambda k,t:np.interp(t,tt,col(k)); iF=np.argmin(abs(tt-8.8)); FULL={k:TB[iF,C[k]] for k in C}
th=J('analysis/thermal/web.json'); gas=J('analysis/gas/web.json'); P={p['id']:p for p in J('cad/out/paths.json')}
N0=FULL['rpm']; FT=FULL['fuel_kg_s']; GF=FULL['gg_fuel']
def arr(p): return np.array(p['points'],float),np.array(p['area_m2'],float)
def rot(X,a): c,s=math.cos(a),math.sin(a); return np.c_[X[:,0]*c-X[:,1]*s,X[:,0]*s+X[:,1]*c,X[:,2]]
def fld(b):
    z=np.array(b['z']); r=np.array(b.get('eta',b.get('r'))); 
    def g(k):
        q=b[k]; a=np.array(q['data'],float)*q['scale']+q['offset']; a=np.exp(a) if q.get('log') else a; return a.reshape(len(z),len(r))
    F={k:g(k) for k in 'MTp'}; o=np.argsort(z)
    return lambda k,zz,rr: np.array([np.interp(y,r,[np.interp(x,z[o],F[k][o,j]) for j in range(len(r))]) for x,y in zip(np.atleast_1d(zz),np.atleast_1d(rr))])
zc,rc=np.array(gas['contour']['z']),np.array(gas['contour']['r']); oc=np.argsort(zc); wall=lambda z:np.interp(z,zc[oc],rc[oc])
def build():
    """-> nodes from inlet to plume: xyz, clear radius, speed at full power, stage; plus the wheel's own frame"""
    q=P['drop']; X=np.array(q['points']); RA=np.array(q['radius_m']); V=np.array(q['v_full_m_s']); st_=list(q.get('detail',q['stage']))
    dz=np.array(th['z']); o=np.argsort(dz)          # in the tubes the cooling march gives the speed
    for s,k in(('tube down','v_down'),('tube up','v_up')):
        m=np.array([x==s for x in st_]); V[m]=np.interp(X[m,2],dz[o],np.array(th[k])[o])
    e=X[-1]; ang=math.atan2(e[1],e[0]); c,s_=math.cos(ang),math.sin(ang); zi=e[2]; eta=math.hypot(e[0],e[1])/wall(zi); vj=.8*math.sqrt(2*v('dp_inj_fuel')*PSI/RHO)
    Sl=gas['streamline']; zs=np.array(Sl['z']); os_=np.argsort(zs); G=lambda k,z:np.interp(z,zs[os_],np.array(Sl[k])[os_])   # our computed gas streamline, c* loss included in V
    zg=np.r_[np.linspace(zi-.003,0,40),np.linspace(0,min(zc),60)[1:]]; vg=G('V',zg); mix=np.clip((zi-zg)/.35,0,1); vg=vj+(vg-vj)*mix**1.5     # evaporation and burning over about 0.35 m: assumed
    Xg=np.c_[eta*wall(zg)*c,eta*wall(zg)*s_,zg]; re=eta*wall(min(zc)); zp=np.linspace(min(zc)-.15,-26,60); rp=np.minimum(G('r',zp)*re/G('r',min(zc)),re*1.6)
    Xp=np.c_[rp*c,rp*s_,zp]; T=None
    global GAS; GAS=G
    return np.r_[X,Xg,Xp],np.r_[RA,wall(zg),np.full(60,2.)],np.r_[V,vg,G('V',zp)],st_+['fire' if z>.05 else 'throat' if z>-.15 else 'nozzle' for z in zg]+['plume']*60,ang,eta
X,RA,V,ST,ANG,ETA=build(); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]
keep=np.r_[True,np.diff(L)>1e-6]; X,RA,V,L=X[keep],RA[keep],V[keep],L[keep]; ST=[s for s,k in zip(ST,keep) if k]
gasy=np.array([s in('fire','throat','nozzle','plume') for s in ST]); LI=L[np.argmax(gasy)]; TI=L[ST.index('slot')]; S0=L[ST.index('inducer')]; S1=L[ST.index('volute')]
def march(t0,dt=2e-4):
    """integrate ds/dt = V(s) x flow(t)/full; liquid before the pump discharge splits also feeds the gas generator"""
    s=0.;t=t0;out=[(t,s)]
    while s<L[-1] and t<12:
        liquid=s<LI; h=dt if liquid else 2e-5
        def f(s,t):
            wheel=S0<=s<S1
            fr=at('rpm',t)/N0 if wheel else ((at('fuel_kg_s',t)+at('gg_fuel',t))/(FT+GF) if s<TI else at('fuel_kg_s',t)/FT) if s<LI else 1.0  # gas speed barely depends on pressure level
            return np.interp(s,L,V)*max(fr,1e-4)
        k=f(s,t); s+=h*f(s+h*k/2,t+h/2); t+=h; out.append((t,s))
    return np.array(out)
def arrive(t0): m=march(t0,1e-3); return m[np.argmax(m[:,1]>=LI),0]
if __name__=='__main__':
    tg=st['events']['Glycol gone, RP-1 burning']+.12; t0=brentq(lambda x:arrive(x)-tg,.5,tg-.2,xtol=.005) if arrive(.5)<tg else .5
    m=march(t0); half=march(t0,1e-4); tA=[q[np.argmax(q[:,1]>=LI),0] for q in(m,half)]
    # thin to nodes evenly spaced on the path
    sN=[0.]
    while sN[-1]<LI: sN.append(sN[-1]+(.012 if S0-.1<sN[-1]<S1+.1 else min(.04,max(.004,.9*float(np.interp(sN[-1],L,RA))))))
    sN=np.unique(np.r_[[x for x in sN if x<LI-.002],LI,np.linspace(LI,L[-1],150)]); tN=np.interp(sN,m[:,1],m[:,0]); I=lambda a:np.interp(sN,L,a)
    f=at('fuel_kg_s',tN)/FT; n=at('rpm',tN)/N0; pf,pc=at('pf_bar',tN),at('pc_bar',tN); b=PSI/1e5
    stN=[ST[min(np.searchsorted(L,x),len(ST)-1)] for x in sN]; p=[];T=[]
    dz=np.array(th['z']); o=np.argsort(dz); xyz=np.c_[I(X[:,0]),I(X[:,1]),I(X[:,2])]
    pd,pu,Td,Tu=[np.array(th[k])[o] for k in('p_coolant_down','p_coolant_up','Tcoolant_down','Tcoolant_up')]; pin=pd[-1]
    i0=stN.index('inducer'); i1=max(i for i,s in enumerate(stN) if s=='volute')
    for i,s in enumerate(stN):
        z=xyz[i,2]; P0,T0=v('fuel_pin')*b,300.
        if s in('inducer','impeller','volute'): P0+= (pf[i]-P0)*min(1,(i-i0+1)/(i1-i0+1)); T0+=6*min(1,(i-i0)/(i1-i0))
        elif s in('duct',): P0,T0=pf[i],306.
        elif s in('valve','manifold','slot'): P0,T0=pf[i]-(v('dp_valve_fuel')+194)*b*f[i]**2,306.
        elif s in('tube down','turn','tube up'):
            q=(pu if s=='tube up' else pd); P0=pc[i]+(v('dp_inj_fuel')*b+(np.interp(z,dz[o],q)-pu[-1])/1e5)*f[i]**2; T0=np.interp(z,dz[o],Tu if s=='tube up' else Td)+6
        elif s in('injector','groove','doublet'): P0,T0=pc[i]+v('dp_inj_fuel')*b*f[i]**2,Tu[-1]+6
        elif s=='plume': P0,T0=GAS('p',z)/1e5,GAS('T',z)
        else: k=pc[i]/FULL['pc_bar']; P0=GAS('p',z)/1e5*k; T0=GAS('T',z); T0=333+(T0-333)*min(1,max(0,(max(zc)-z)/.2))
        p.append(P0);T.append(T0)
    vel=np.gradient(sN,tN); r=lambda a,n:[float(f'%.{n}g'%x) for x in a]
    names=dict.fromkeys(stN); sm={s:dict(t_in=float(tN[stN.index(s)]),true_s=float(sum(np.diff(tN)[i] for i in range(len(tN)-1) if stN[i]==s)),vmax=float(max(vel[i] for i in range(len(vel)) if stN[i]==s))) for s in names}
    # the wheel's own frame: where the drop is between the blades, and how far the shaft has turned, node by node
    Q=P['drop']['rotating']; tq,ti=np.array(Q['theta_rel']),np.array(Q['t_s']); w0=5481*2*math.pi/60
    rr,zz=np.array(Q['r']),np.array(Q['z']); lab=tq+Q['shaft_angle_at_t0']-w0*ti
    ax=np.array(Q['axis_xy']); mr=np.r_[0,np.cumsum(np.hypot(np.diff(rr),np.diff(zz)))]; mr/=mr[-1]     # match by distance along the meridian, then the shaft angle is lab angle minus blade-frame angle
    iw=[i for i,x in enumerate(stN) if x in('inducer','impeller')]; W=xyz[iw[0]:iw[-1]+1]; rl=np.hypot(W[:,0]-ax[0],W[:,1]-ax[1]); ml=np.r_[0,np.cumsum(np.hypot(np.diff(rl),np.diff(W[:,2])))]; ml/=ml[-1]
    al=np.unwrap(np.arctan2(W[:,1]-ax[1],W[:,0]-ax[0])); sh=al-np.interp(ml,mr,tq); sh+=2*math.pi*round((Q['shaft_angle_at_t0']-sh[0])/(2*math.pi)); rel=dict(first=iw[0],last=iw[-1],axis=Q['axis_xy'],shaft=[round(float(x),4) for x in sh])
    print('shaft turns %.2f rad while the drop is in the wheel, start %.3f (CAD says %.3f); steps back: %d'%(sh[0]-sh[-1],sh[0],Q['shaft_angle_at_t0'],int((np.diff(sh)>1e-3).sum())))
    inl=stN.index(next(q for q in stN if q!='inlet')); out=dict(rel=rel,enter_t=float(max(t0,tN[inl]-.12)),launch_t=float(t0),fire_t=float(tA[0]),fire_t_half_step=float(tA[1]),end_t=float(tN[-1]),length_m=float(sN[-1]),liquid_m=float(LI),angle=ANG,stages=sm,
      t=[round(float(x),7) for x in tN],xyz=[r(q,5) for q in xyz],R=r(I(RA),4),v=r(vel,4),p_bar=r(p,4),T=r(T,4),stage=[list(names).index(s) for s in stN],stage_names=list(names))
    (pathlib.Path(__file__).parent/'drop.json').write_text(json.dumps(out)); print('launch %.3f s, fire %.4f (half step %.4f), leaves view %.4f; path %.1f m, %.1f liquid'%(t0,*tA,tN[-1],sN[-1],LI))
    for k,q in sm.items(): print('%-10s in at %.4f s, takes %.2f ms, up to %.0f m/s'%(k,q['t_in'],q['true_s']*1e3,q['vmax']))
