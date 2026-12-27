"""Does web.json, the file the page draws, say what the physics says? Every number array in it is compared with something it was not copied from:
spec.py (geometry, engine data), a new small-grid nozzle solution and a new characteristics solution made on the spot, the CEA isentrope, the energy equation,
the standard atmosphere, and the shock positions kept in results.json. check_gas.py runs this. Each line states its tolerance.
prove(): raises every number array by 3 % in memory, one at a time and then all together, and lists any that would pass."""
import copy,json,os,numpy as np
import geom, spec          # geom puts spec.py on the path
from run_all import us76,cases,WINDOW,START
HERE=os.path.dirname(os.path.abspath(__file__)); A=lambda q:np.asarray(q,float)
def field(q,n):
    v=q['offset']+q['scale']*A(q['data']).reshape(n,-1); return np.exp(v) if q.get('log') else v
class Ref:
    """the independent side, computed once"""
    def __init__(s,gas,fv,mo,line,x0,x1,r):
        s.gas,s.x0,s.x1,s.r=gas,x0,x1,r; xc,yc,_,u,v,p,T,M=fv.fields(); s.x=xc[:,0]; s.eta=np.linspace(0,1,20); w=yc[:,-1]+(yc[:,-1]-yc[:,-2])/2
        s.F={k:np.array([np.interp(s.eta,yc[i]/w[i],q[i]) for i in range(len(s.x))]) for k,q in (('p',p),('M',M),('T',T))}; s.moc=mo; s.line=line
        s.Tp=gas.T(gas.p,gas.rho); s.Mp=gas.V/gas.a(gas.p,gas.rho); k=np.argsort(s.Mp); s.MM,s.TM=s.Mp[k],s.Tp[k]
        s.res=json.load(open(HERE+'/results.json')); s.vf=json.load(open(HERE+'/combustion.json'))['eta_cstar_shifting']
    def core(s,k,x,r):
        '''M or p from the characteristics solution (with exhaust film) at x and radii r; up to a few cm past the exit by straight extrapolation'''
        L=s.line['fld']; n=len(L[0][0]); q=[np.log(l[3]) if k=='p' else l[2] for l in L]; o=[]; X=np.array([l[0] for l in L]); Q=np.array(q); Rr=np.array([l[1] for l in L]); xi=min(x,X[-1,-1])
        a=np.array([np.interp(xi,X[:,j],Q[:,j]) for j in range(n)]); rr=np.array([np.interp(xi,X[:,j],Rr[:,j]) for j in range(n)])
        if x>xi: b=np.array([np.interp(xi-.1,X[:,j],Q[:,j]) for j in range(n)]); a=a+(a-b)*(x-xi)/.1
        v=np.interp(r,rr,a); return np.exp(v) if k=='p' else v
    def at(s,k,x): return np.array([np.interp(x,s.x,s.F[k][:,j]) for j in range(20)]).T
def check(w,R,say=None):
    """returns the list of failures"""
    bad=[]
    def t(name,err,tol):
        ok=bool(np.isfinite(err)) and abs(err)<=tol
        if not ok: bad.append(name)
        if say: say(f'{"ok" if ok else "WRONG":5s} web {name:58s} {100*err:+7.2f} %  allowed {100*tol:.1f} %')
    rel=lambda a,b:float(np.max(np.abs(A(a)/A(b)-1))); mean=lambda a,b:float(np.mean(A(a)/A(b))-1); g=R.gas; lp=g.lp
    # geometry
    z,r=spec.contour(600); z,r=A(z),A(r); c=w['contour']; o=np.argsort(z)
    t('contour z, ends against spec',rel([c['z'][0],c['z'][-1]],[z[0],z[-1]]),.005); t('contour r against spec',rel(c['r'],np.interp(c['z'],z[o],r[o])),.01)
    W=w['wall']; x=-A(W['z']); k=x<2.2; t('wall z, exit end against spec',x[-1]/R.x1-1,.012); t('wall r against spec wall',rel(A(W['r'])[k],R.r(x[k])),.01)
    # nozzle
    p=A(W['p']); k=(x>.3)&(x<R.moc[0][-1]); t('wall p, mean, against characteristics with exhaust film',mean(p[k],np.interp(x[k],R.moc[0],R.moc[1])),.02)
    k=x<-.1; t('wall p, chamber, against small grid',mean(p[k],np.interp(x[k],R.x,R.F['p'][:,-1])),.01)
    t('wall T at its p against CEA isentrope',rel(W['T'],np.interp(np.log(p),lp,R.Tp)),.012); k=x>.1; t('wall M at its p against CEA isentrope',rel(A(W['M'])[k],np.interp(np.log(p[k]),lp,R.Mp)),.012)
    N=w['nozzle_field']; xn=-A(N['z']); n=len(xn); F={q:field(N[q],n) for q in 'pTM'}; k=(xn<2.2)&(xn>R.x[0]); e=A(N['eta']); t('nozzle eta runs 0 to 1',max(abs(e[0]),abs(e[-1]-1)),.005)
    t('nozzle z, ends against spec',max(abs(xn[0]/R.x0-1),abs(xn[-1]/R.x1-1)),.022)
    for q in 'MTp': t(f'nozzle field {q}, mean, against small grid',mean(F[q][k],R.at(q,xn[k])),.012 if q!='p' else .015)
    m=F['M']>1.1; t('nozzle field T at its M against CEA isentrope',float(np.max(np.abs(F['T'][m]/np.interp(F['M'][m],R.MM,R.TM)-1))),.015)
    t('axis M at the exit against characteristics',F['M'][-1,0]/float(R.core('M',xn[-1],0.))-1,.025)
    # plumes
    C=cases()
    for name,P in w['plumes'].items():
        zz,rr=A(P['z']),A(P['r']); n=len(zz); F={q:field(P[q],n) for q in 'pTM'}; b=A(P['boundary']['r']); xe=-zz-R.x1; st=name in START; L=lambda q:f'{name} {q}'
        if st: c=dict(R=3.,X=WINDOW[name],amb=(0,0,0,101325.)); q=R.res['start_plumes'][name]; x_s,r_s=q['x_start'],q['r_start']; pa=101325.; alt,mach=0.,0.; fr=START[name]
        else: c=C[name]; x_s,r_s=R.x1,spec.r_eps(16); alt=c['meta']['altitude_m']; pa=us76(alt)[1]; mach=c['meta']['flight_mach']; fr=1.; shocks=R.res['plumes'][{'sea_level':'sea_level_380x144','max_q':'max_q_170x64','cutoff':'cutoff_255x96'}[name]]
        t(L('ambient p against standard atmosphere'),P['p_ambient']/pa-1,.005); t(L('p outside the first station against atmosphere'),float(np.median(F['p'][0,-3:]))/pa-1,.02)
        t(L('altitude'),(P['altitude_m']-alt)/max(alt,1),.001)
        if not st: t(L('flight Mach'),(P['flight_mach']-mach)/max(mach,1),.001); t(L('time'),(P['t_s']-c['meta']['t_s'])/max(c['meta']['t_s'],1),.001)
        else: t(L('pressure fraction'),P['pc_fraction']/fr-1,.001); t(L('where the jet leaves the wall'),-P['z_leaves_wall']/x_s-1,.002)
        t(L('z of first station against nozzle exit, m/10'),(-zz[0]-x_s)/10,.012); t(L('z of last station against window'),-zz[-1]/(R.x1+c['X'])-1,.012 if st else .02)
        t(L('r of last ray against window'),rr[-1]/c['R']-1,.005); t(L('edge z is the field z'),rel(P['boundary']['z'],zz),.001)
        # edge: starts at the nozzle lip and has the stored largest radius; the ambient mask in the Mach field sits on it
        c2=np.polyfit(xe[:3]+R.x1-x_s,b[:3],2)[-1]
        if name not in('max_q','cutoff'): t(L('edge r carried back to the lip'),c2/r_s-1,.03)      # at altitude the edge turns outward within the first station
        if name=='sea_level' or name=='max_q': t(L('largest edge radius against results.json'),b.max()/shocks['boundary_max_m']-1,.02)
        air=(np.abs(F['M']-mach)<=1.01*abs(P['M']['scale']))&(np.abs(F['T']-F['T'][0,-1])<=1.01*abs(P['T']['scale'])); j=np.array([len(rr)-int(np.argmin(q[::-1])) if not q.all() else 0 for q in air]); u=(j<len(rr))&(j>0); j=np.minimum(j,len(rr)-1)
        t(L('stations whose edge misses the last hot ray'),float(np.mean((b[u]>rr[j[u]]*1.012)|(b[u]<rr[np.maximum(j[u]-2,0)]*.988))),.05)
        E=R.res['plume_edges'][name]; t(L('edge r at five stations, mean, against results.json'),mean(np.interp(E['x_from_exit_m'],xe,b),E['r_m']),.01)
        # jet state: adiabatic steady flow ties T to M; the first station is the nozzle exit
        inj=np.array([rr<.93*q for q in b]); inj&=F['M']>1.05; q=F['T'][inj]/np.interp(F['M'][inj],R.MM,R.TM); t(L('T at its M against energy equation, median'),float(np.median(q))-1,.01)
        # ring between the two internal waves of the nozzle exit (jumps near 0.2 r and 0.75 r, which the two methods place up to 0.1 m apart). The tolerances are the size of the
        # honest difference between finite volume and characteristics here; a uniform error in p is caught more tightly by the atmosphere line above
        u=(rr>.3*r_s)&(rr<.66*r_s); x=float(xe[0])+R.x1; m,q=R.core('M',x,rr[u]),fr*R.core('p',x,rr[u])
        t(L('M in the ring at the first station against characteristics'),mean(F['M'][0,u],m),.02); t(L('p in the ring at the first station against characteristics'),mean(F['p'][0,u],q),.08)
        q=E['axis']; t(L('axis p at 24 stations, median, against results.json'),float(np.median(np.exp(np.interp(q['x_from_exit_m'],xe,np.log(F['p'][:,0])))/A(q['p_Pa'])))-1,.015)
        # shocks: steepest pressure rises on the axis, compared with the positions stored when the plume was solved
        s=[v for v in (R.res['start_plumes'][name]['axis_shocks_from_exit_m'] if st else shocks['axis_shocks_m']) if v>xe[0]+.5*(xe[1]-xe[0]) and v<xe[-1]-1]; d=np.gradient(np.log(F['p'][:,0]),xe)
        if name=='cutoff': s=[]
        for v in ([s[0],s[-1]] if len(s)>1 else s):
            h=np.interp(v,xe[:-1],np.diff(xe)); i=[i for i in range(1,n-1) if d[i]>=d[i-1] and d[i]>=d[i+1] and d[i]>.08*d.max()] or [int(np.argmax(d))]; near=min((xe[i_] for i_ in i),key=lambda y:abs(y-v)); t(L(f'shock stored at {v:.1f} m, distance / station spacing /100'),(near-v)/h/100,.013)
    # the path the ride follows
    Q={k:A(v) for k,v in w['streamline'].items() if k!='V_factor'}; vf=w['streamline']['V_factor']; x=-Q['z']; t('ride V_factor against combustion',vf/R.vf-1,.001); k=x<R.x1; h=np.interp(np.log(Q['p']),lp,g.h)
    t('ride z, ends',max(abs(x[0]/R.x0-1),abs(x[-1]/(R.x1+C['sea_level']['X'])-1)),.012); t('ride r at the injector',Q['r'][0]/(.25*spec.v('d_injector_face')*spec.IN)-1,.005)
    t('ride V at its p against energy equation, nozzle',float(np.median(Q['V'][k]/R.vf/np.sqrt(2*(g.h0-h[k]))))-1,.01); t('ride T at its p against CEA isentrope, nozzle',float(np.median(Q['T'][k]/np.interp(np.log(Q['p'][k]),lp,R.Tp)))-1,.01)
    t('ride t against path length / speed',float(Q['t'][-1]/np.sum(np.hypot(np.diff(x),np.diff(Q['r']))*2/(Q['V'][1:]+Q['V'][:-1])))-1,.01)
    k=(x<2.2)&(x>R.x[0]); q=np.array([np.interp(y/float(R.r(a)),R.eta,R.at('p',np.array([a]))[0]) for a,y in zip(x[k],Q['r'][k])]); t('ride p, mean, against small grid',mean(Q['p'][k],q),.02)
    return bad
def leaves(d,path=()):
    for k,v in d.items():
        if isinstance(v,dict) and 'data' in v: yield path+(k,)                       # a packed field counts as one array
        elif isinstance(v,dict): yield from leaves(v,path+(k,))
        elif isinstance(v,(list,float,int)) and not isinstance(v,bool): yield path+(k,)
def raise_(d,path,f):
    for k in path[:-1]: d=d[k]
    v=d[path[-1]]
    if isinstance(v,dict): 
        if v.get('log'): v['offset']+=float(np.log(f))
        else: v['offset']*=f; v['scale']*=f
    elif isinstance(v,list): d[path[-1]]=[x*f for x in v]
    else: d[path[-1]]=v*f
def prove(w,R,f=1.03):
    assert not check(w,R), 'the unchanged file must pass first'
    L=[q for q in leaves(w)]; missed=[]
    for q in L:
        c=copy.deepcopy(w); v=c
        for k in q: v=v[k]
        if v==0: continue                                                            # nothing to raise
        raise_(c,q,f)
        if not check(c,R): missed.append('.'.join(q))
    c=copy.deepcopy(w); [raise_(c,q,f) for q in L]; return len(L),missed,check(c,R)
