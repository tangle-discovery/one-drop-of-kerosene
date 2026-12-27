"""Looms, connectors, junction boxes, sensors. Routes and boxes are assumed: laid to fill the lanes of layout.py the way the photographs look."""
import sys,os; os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; import kit
import time; T00=time.time(); m=Mod('wiring'); rng=np.random.default_rng(7); S={}; G={}; BOOT='boot' if 'boot' in MATS else 'red'
def put(name,mat,key,s,M):
    k=(name,mat,key)
    if k not in S: S[k]=[name,s() if callable(s) else s,mat,[]]
    S[k][3].append(np.asarray(M,float))
def putg(key,fn,M,re={},skip=()):
    if key not in G: G[key]=fn()
    for i,(n,s,mt) in enumerate(G[key]):
        if n not in skip: put(n,re.get(n,mt),(key,i),s,M)
def one(name,s,mat): put(name,mat,len(S),s,np.eye(4))
unit=lambda v: np.asarray(v,float)/max(np.linalg.norm(v),1e-9)
def frames(P,up=None,closed=False):
    """same as the kit's, in plain floats: many times quicker"""
    P=np.asarray(P,float); d=np.diff(P,axis=0); d/=np.linalg.norm(d,axis=1)[:,None]; t=np.vstack([d[:1],d[1:]+d[:-1],d[-1:]]); t/=np.linalg.norm(t,axis=1)[:,None]; x=at((0,0,0),t[0],up)[:3,0]; a,b,c=map(float,x); X=[(a,b,c)]; L=t.tolist(); u=L[0]
    for w in L[1:]:
        vx,vy,vz=u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]; q=1+u[0]*w[0]+u[1]*w[1]+u[2]*w[2]
        if q>.001: e,f,g=vy*c-vz*b,vz*a-vx*c,vx*b-vy*a; h,i,j=vy*g-vz*f,vz*e-vx*g,vx*f-vy*e; a,b,c=a+e+h/q,b+f+i/q,c+g+j/q
        k=a*w[0]+b*w[1]+c*w[2]; a-=w[0]*k; b-=w[1]*k; c-=w[2]*k; k=math.sqrt(a*a+b*b+c*c); a/=k; b/=k; c/=k; X.append((a,b,c)); u=w
    X=np.array(X); t0,t1,t2=t.T; x0,x1,x2=X.T; return P,t,X,np.stack([t1*x2-t2*x1,t2*x0-t0*x2,t0*x1-t1*x0],1)
def rope(P,r,k,F=None,tw=0,sec=None):
    """round closed sweep; F = frames to share between the wires of one bundle"""
    F=F or frames(P); n=len(P); a=np.arange(k)*2*PI/k; r=np.broadcast_to(r,(n,)); th=a[None]+np.radians(tw)*np.linspace(0,1,n)[:,None]; g=np.ones(k) if sec is None else np.asarray(sec); D=np.cos(th)[...,None]*F[2][:,None]+np.sin(th)[...,None]*F[3][:,None]
    W=np.vstack([(np.asarray(P)[:,None]+(r[:,None]*g[None])[...,None]*D).reshape(-1,3)]); i=np.arange(n-1)[:,None]*k; j=i+k; q=np.arange(k)[None]; l=(q+1)%k; h=np.arange(1,k-1); z=0*h; e=(n-1)*k
    return solid(W,np.concatenate([np.stack([i+q,i+l,j+l],-1).reshape(-1,3),np.stack([i+q,j+l,j+q],-1).reshape(-1,3),np.stack([z,h+1,h],1),np.stack([z+e,h+e,h+1+e],1)]))
# ---------------------------------------------------------------- what is there to stand on: neighbours' meshes when saved, plain shapes before that
HAVE={}; TRI=[]
def _load():
    skip=('bolt','nut','washer','wire','screw','rivet','gasket','stud','clamp')
    for n in 'chamber dome pump turbine gasgen hx exhaust ducts panel mounts'.split():
        if n not in kit.modules(): continue
        try: P=kit.load(n)[0]
        except Exception: continue
        HAVE[n]=1
        for name,v,f,mat,M in P:
            if any(q in name for q in skip) or mat in('foil','cloth') or np.sort(np.ptp(v,0))[1]<45: continue
            for A in M: TRI.append((v@A[:3,:3].T+A[:3,3])[f].astype('f4'))
_load(); BLO=np.array([t.min((0,1)) for t in TRI]).reshape(-1,3); BHI=np.array([t.max((0,1)) for t in TRI]).reshape(-1,3)
DUCTS=[(np.array(L[k],float),rr) for L,rr in((LOX_DUCT,96),(FUEL_DUCT,73)) for k in '12']
def toduct(p):
    """nearest point on a big duct's centre line, and the distance"""
    b=(1e9,None)
    for P,rr in DUCTS:
        a=P[:-1]; d=P[1:]-a; t=np.clip(((p-a)*d).sum(1)/(d*d).sum(1),0,1); q=a+d*t[:,None]; n=np.linalg.norm(q-p,axis=1); i=n.argmin()
        if n[i]-rr<b[0]: b=(n[i]-rr,q[i])
    return b
MISSING=[n for n in ('chamber','pump','turbine','hx','dome','panel','gasgen','ducts') if n not in HAVE]; print('not there yet:',MISSING)
def inside(p):
    x,y,z=p; r=math.hypot(x,y); rp=math.hypot(x-PX,y)
    if 'chamber' not in HAVE:
        if -2286<z<829 and r<(527 if z>-193 else float(tubes_out(z))+5): return 1
        if math.hypot(r-624.8,z-885)<75: return 1
    if 'pump' not in HAVE and ((1163<z<1459 and rp<480) or (456<z<1162 and rp<500)): return 1
    if 'turbine' not in HAVE and -68<z<=456 and rp<505: return 1
    if 'hx' not in HAVE and -1435<z<-68:
        h=np.array(HX)[::-1]; return math.hypot(x-np.interp(z,h[:,0],h[:,1]),y)<np.interp(z,h[:,0],h[:,2])
    if 'dome' not in HAVE and 1028<z<1214 and r<540: return 1
    if 'panel' not in HAVE and 1501.4<z<1705 and math.hypot(x-PX,max(0,abs(y)-657))<391: return 1
    if 'gasgen' not in HAVE and 300<z<849 and math.hypot(x-GG['x'],y-GG['y'])<118: return 1
    if 'ducts' not in HAVE:
        if abs(x)<250 and math.hypot(abs(y)-1054.1,z-Z_LOX)<190: return 1
        if abs(x)<140 and math.hypot(abs(y)-998.2,z-Z_FUEL)<140: return 1
        if toduct(np.array(p))[0]<0: return 1
    return 0
RAYF=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','out','wiring_rays.json'); RAY=json.load(open(RAYF)) if os.path.exists(RAYF) and '--fresh' not in sys.argv else {}
def cast(p,d,far=260):
    k=','.join('%.0f'%(x*2) for x in p)+'|'+','.join('%.2f'%x for x in unit(d))+'|%d'%far
    if k not in RAY: c=_cast(p,d,far); RAY[k]=None if c is None else [c[0],list(map(float,c[1]))]
    c=RAY[k]; return None if c is None else (c[0],np.array(c[1]))
def _cast(p,d,far=260):
    """first surface from p along d: (distance, outward normal) or None"""
    p=np.array(p,float); d=unit(d); best=None
    if len(TRI):
        q=p+d*far; lo=np.minimum(p,q)-.5; hi=np.maximum(p,q)+.5; c=np.where((BLO<hi).all(1)&(BHI>lo).all(1))[0]; W3=[]
        for i in c: t=TRI[i]; q=(t.min(1)<hi).all(1)&(t.max(1)>lo).all(1); W3.append(t[q])
        W3=np.concatenate(W3).astype(float) if W3 else np.zeros((0,3,3))
        if len(W3):
            a,b,e=W3[:,0],W3[:,1],W3[:,2]; u,v=b-a,e-a; h=np.cross(d,v); det=(u*h).sum(1); det=np.where(abs(det)<1e-9,1e-9,det); s=p-a; U=(s*h).sum(1)/det; k=np.cross(s,u); W=(k@d)/det; t=(v*k).sum(1)/det; ok=(U>=-1e-6)&(W>=-1e-6)&(U+W<=1+1e-6)&(t>0)&(t<far)
            if ok.any(): i=np.where(ok)[0][np.argmin(t[ok])]; n=unit(np.cross(u[i],v[i])); best=(float(t[i]),n if n@d<0 else -n)
    for t in np.arange(0,far if best is None else best[0],6.) if MISSING else ():
        if inside(p+d*t):
            if t==0: return best
            t0,t1=t-6,t
            for _ in range(7): tm=(t0+t1)/2; t0,t1=(t0,tm) if inside(p+d*tm) else (tm,t1)
            q=p+d*t1; n=-d; td=toduct(q); c=td[1] if td[0]<12 else np.array([PX,0,q[2]]) if math.hypot(q[0]-PX,q[1])<620 else np.array([0,0,q[2]]); w=unit(q-c)
            if w@d<-.6: n=w
            return (t1,n)
    return best
# ---------------------------------------------------------------- small parts
def rad(n,r): return r*1.3 if n==1 else 3.06*r if n<=7 else 4.92*r if n<=19 else 6.85*r
def tie(R): return [('lacing-tie',ring(R*1.11,R*1.0,-2.3,2.3,14)+box(R*.42,R*.34,5,.4).translate((R*1.13,0,0))+box(1.2,R*.2,9,.2).rotate((0,25,0)).translate((R*1.2,0,3)),'tape')]
def band_tie(R): return [('white-tie-band',ring(R*1.12,R*1.0,-5,5,16)+box(R*.4,R*.5,8,.6).translate((R*1.13,0,0)),'painted_white')]
def clampset(R):
    """loop clip, ears on +x, long screw that also holds the bracket strap on the -y side; orange-red cushion as in the photographs"""
    w=13; t=1.3; c=2.2; d=5; ro=R+c+t; g=t+.4; e=15
    band=ring(ro,R+c,-w/2,w/2,20)-box(ro*2,2*g-2*t+.01,w*2).translate((ro,0,0)); lug=lambda s: box(e+ro*.3,t,w,.3).translate((ro*.72+(e+ro*.3)/2,s*(g-t/2),0)); xe=ro+e*.5
    band=band+lug(1)+lug(-1)-move(cyl(d/2+.2,40,seg=10,z=-20),at((xe,0,0),(0,1,0))); lip=lambda a,b: ring(R+c+t+1.8,R+.05,a,b,20)
    return [('clamp-band',band,'stainless'),('clamp-cushion',ring(R+c,R+.05,-w/2-.05,w/2+.05,20)+lip(-w/2-3,-w/2-.05)+lip(w/2+.05,w/2+3)-box(ro*2,2*g,w*3).translate((ro,0,0)),BOOT),('clamp-screw',move(bolt(d,2*g+9,'hex',8),at((xe,g+.8,0),(0,1,0))),'bolt'),('clamp-washer',move(washer(d),at((xe,g+.02,0),(0,1,0))),'bolt'),('clamp-nut',move(nut(d),at((xe,-g-2.65,0),(0,-1,0))),'bolt')]
def bracket(R,h):
    """sheet strap from the clamp screw to a turned foot at x=h, lightening holes in the long ones"""
    ro=R+3.5; g=1.7; xe=ro+7.5; b=2.5; W=24; x0=xe-9; y0,y1=-g-b,-g; q=h-xe; H=[(xe,0,2.8)]+[(xe+17+22*i,0,6.5) for i in range(int(max(0,(q-22)/22)))][:6]
    arm=move(extr([(x0,-W/2+3),(x0+3,-W/2),(h,-W/2),(h,W/2),(x0+3,W/2),(x0,W/2-3)],b,H),at((0,y1,0),(0,-1,0),(1,0,0))); foot=move(extr([(y0-24,-W/2+3),(y0-21,-W/2),(y0+1,-W/2),(y0+1,W/2),(y0-21,W/2),(y0-24,W/2-3)],b,[(y0-14,-7,2.3),(y0-14,7,2.3)]),at((h-b,0,0),(1,0,0),(0,1,0)))
    s=arm+foot
    return s if q<84 else s+union(*[move(extr([(xe+12,y0+.5),(h-b-2,y0+.5),(h-b-2,y0-12),(xe+20,y0-4)],1.6),T(0,0,z)) for z in(-W/2,W/2-1.6)])
def footscrews(): return [('bracket-screw',move(bolt(4,5,'pan',8),at((-3.1,-18.2,zz),(-1,0,0))),'bolt') for zz in(-7,7)]+[('bracket-washer',move(washer(4),at((-2.5,-18.2,zz),(-1,0,0))),'bolt') for zz in(-7,7)]
NC=[0,0]
def clamp(p,t,ups,R,far=230):
    best=None
    for u in ups:
        M=at(p,t,u); x=M[:3,0]
        if unit(u)@x<.5: continue
        c=cast(p+x*(R+6),x,far)
        if c and (best is None or c[0]<best[0]) and c[0]>20: best=(c[0],M,c[1])
    R=round(R*2)/2
    if best is None: NC[1]+=1; return None
    h=best[0]+R+6; M=best[1]; putg(('cl',R),lambda: clampset(R),M); hq=round(h,1); one('standoff-bracket',move(bracket(R,hq),M),'aluminium' if rng.random()<.7 else 'painted_grey'); putg(('fs',),footscrews,M@T(hq,0,0)); NC[0]+=1; return M
# ---------------------------------------------------------------- a run of cable
class Run:
    def __init__(s,Q,R): s.Q=Q; s.R=R; s.L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))])
    def pt(s,a): a=np.clip(a,0,s.L[-1]); return np.array([np.interp(a,s.L,s.Q[:,k]) for k in range(3)])
    def tan(s,a): return unit(s.pt(a+6)-s.pt(a-6))
    def near(s,p): return float(s.L[np.argmin(np.linalg.norm(s.Q-np.asarray(p,float),axis=1))])
    def cutpts(s,a,b,ds): n=max(3,int((b-a)/ds)+1); q=np.linspace(a,b,n); return np.stack([np.interp(q,s.L,s.Q[:,k]) for k in range(3)],1)
def hexsec(r,k=6): return [(r*math.cos(2*PI*q/k),r*math.sin(2*PI*q/k)) for q in range(k)]
RUNS=[]
def lay(pts,n,r,style='wires',ups=None,step=190,sag=9,rb=0,tie_mm=60,sleeves=(),seed=0,mats=('cable','cable','cable_tan','cable'),ds=24,free=70,labels=True,far=230):
    """one loom through pts. style: wires (laced), wrap (white tape), black, brown (jackets), braid (woven steel). ups = directions tried for the clamp feet"""
    g=np.random.default_rng(seed or len(S)); R=rad(n,r); P=bend(pts,rb or max(45,4.2*R),12); L=length(P); base=Run(P,R); k=max(5,int(L/ds)); a=np.linspace(0,L,k+1); Q=base.cutpts(0,L,ds) if 0 else np.stack([np.interp(a,base.L,P[:,q]) for q in range(3)],1); nc=max(0,int(round((L-2*free)/step)))+1 if L>2*free else 0
    ca=[free+(L-2*free)*(i/(nc-1) if nc>1 else .5) for i in range(nc)]; kn=[0]+ca+[L]; off=np.zeros_like(Q)
    for u,v in zip(kn[:-1],kn[1:]):
        if v-u<30: continue
        t=base.tan((u+v)/2); f=np.where((a>=u)&(a<=v),np.sin(PI*(a-u)/(v-u))**2,0); amp=sag*min(1.4,(v-u)/150); e=g.normal(size=3)*amp*.38-np.array([0,0,1])*amp*(1-abs(t[2])); e-=t*(e@t); off+=f[:,None]*e
    Q=Q+off; run=Run(Q,R); up=ups or ([-1,0,0],[0,-1,0],[0,1,0],[1,0,0],[0,0,1],[0,0,-1])
    for c in ca: p=run.pt(c); clamp(p,run.tan(c),up(p) if callable(up) else up,R*1.03 if style=='wires' else R*1.09,far)
    L=run.L[-1]; free_=lambda c: all(abs(c-q)>16 for q in ca)
    if style=='wires':
        F=frames(Q); a=run.L
        for i in range(n):
            rr=0 if i==0 and n>3 else (1.02 if i<7 else 1.95 if i<19 else 2.92)*2*r
            if n<=3: rr=1.2*r
            th=(i/n if n<=3 else 0 if i==0 else (i-1)/6 if i<7 else (i-7)/12 if i<19 else (i-19)/min(18,n-19))*2*PI+a/300+.10*np.sin(a/90+g.uniform(0,6)); w=Q+rr*(np.cos(th)[:,None]*F[2]+np.sin(th)[:,None]*F[3]); one('loom-wire',rope(w,r*.99,5 if 0<i<7 and n>19 else 6,F),mats[i%len(mats)])
        sl=[(u*L if u<=1 else u,v*L if v<=1 else v) for u,v in sleeves]
        for c in np.arange(tie_mm*.6,L-tie_mm*.4,tie_mm):
            if free_(c) and not any(u-4<c<v+4 for u,v in sl): putg(('tie',round(R,1)),lambda: tie(R),at(run.pt(c),run.tan(c),g.normal(size=3)))
        for u,v in sl: jacket(run,u,v,R*1.03,'braid')
    else:
        jacket(run,0,L,R,style); Q2=None if style=='wrap' else run.cutpts(3,L-3,55); F=Q2 is not None and frames(Q2)
        for i in range(3 if F else 0): one('jacket-core-wire',rope(Q2+R*.52*(math.cos(i*2.094)*F[2]+math.sin(i*2.094)*F[3]),R*.42,5,F),('cable','painted_white','cable_tan')[i])
        if style!='wrap':
            for c in np.arange(75,L-40,150):
                if free_(c): putg(('band',round(R,1)),lambda: band_tie(R*1.06),at(run.pt(c),run.tan(c),g.normal(size=3)))
    if labels and L>260:
        for c in(110,L-120):
            if free_(c): labelsleeve(run,c,R*(1.06 if style=='wires' else 1.12),g)
    RUNS.append(run); return run
def tube(Q,ro,ri,k=10):
    """hollow jacket along Q, closed at both ends by flat rims"""
    P,t,X,Y=frames(Q); n=len(P); a=np.arange(k)*2*PI/k; ro=np.broadcast_to(ro,(n,)); ri=np.broadcast_to(ri,(n,)); D=np.cos(a)[None,:,None]*X[:,None]+np.sin(a)[None,:,None]*Y[:,None]; W=np.concatenate([(P[:,None]+ro[:,None,None]*D).reshape(-1,3),(P[:,None]+ri[:,None,None]*D).reshape(-1,3)]); N=n*k; i=np.arange(n-1)[:,None]*k; j=i+k; q=np.arange(k)[None]; l=(q+1)%k
    f=np.concatenate([np.stack([i+q,i+l,j+l],-1).reshape(-1,3),np.stack([i+q,j+l,j+q],-1).reshape(-1,3)]); q=q[0]; l=l[0]; e=(n-1)*k; F=[f,f[:,::-1]+N,np.stack([q,N+l,l],1),np.stack([q,N+q,N+l],1),np.stack([e+q,e+l,N+e+l],1),np.stack([e+q,N+e+l,N+e+q],1)]; return solid(W,np.concatenate(F))
def jacket(run,u,v,R,style):
    if style=='braid':
        Q=run.cutpts(u,v,R*.8); one('braided-sleeve',tube(Q,R*(1.17+.05*(-1.)**np.arange(len(Q))),R*1.02,14),'braid')
        for c,sg in((u+2,1),(v-2,-1)): put('sleeve-collar','stainless',('col',round(R,1)),lambda: ring(R*1.36,R*1.0,0,R*1.1,18)+ring(R*1.46,R*1.0,R*.3,R*.6,18),at(run.pt(c),run.tan(c)*sg))
    elif style=='wrap': Q=run.cutpts(u,v,10); k=10; one('tape-wrap',rope(Q,R,k,None,length(Q)/52*360,1+.11*np.arange(k)/k),'tape')
    else: one('rubber-jacket',tube(run.cutpts(u,v,24),R*1.06,R*.965),'cable_tan' if style=='brown' else 'cable')
def labelsleeve(run,c,R,g):
    M=at(run.pt(c),run.tan(c)); R=round(R*2)/2
    if g.random()<.45: put('label-sleeve','painted_white',R,lambda: ring(R*1.10,R,-13,13,16)+box(1,R*.9,20,.2).translate((R*1.09,0,0)),M)
    else:
        for i in range(5): put('stripe-sleeve',(BOOT,'painted_white')[i%2],R,lambda: ring(R*1.10,R,-3.4,3.4,16),M@T(0,0,(i-2)*7))
def boot(run,c,b,Rb):
    """moulded breakout: body round the trunk, one tapered horn along the branch"""
    M=at(run.pt(c),run.tan(c),b); R=run.R; A=at((0,0,0),np.linalg.inv(M[:3,:3])@unit(b)); s=rev([(0,-R*1.9),(R*1.12,-R*1.9),(R*1.4,-R*1.2),(R*1.45,R*1.0),(R*1.12,R*1.9),(0,R*1.9)],16)+move(cyl(Rb*1.75,R*2.9,Rb*1.18,14),A)
    one('breakout-boot',move(s-cyl(R*1.01,R*6,seg=16,z=-R*3)-move(cyl(Rb*1.01,R*4,seg=12),A),M),BOOT if rng.random()<.35 else 'rubber')
    for z in(-R*1.6,R*1.6): put('boot-band','stainless',round(R,1),lambda: ring(R*1.36,R*1.1,-2.5,2.5,16),M@T(0,0,z))
# ---------------------------------------------------------------- connectors
def recept(r):
    f=extr(slab(r*2.9,r*2.9,r*.35),3,[(sx*r*1.12,sy*r*1.12,r*.17) for sx in(-1,1) for sy in(-1,1)],z=-r*1.1-3); d=max(2.5,r*.26)
    return [('receptacle-shell',ring(r*.98,r*.80,-r*1.1,-.1,20)+ring(r*1.05,r*.8,-r*.75,-r*.6,20)+ring(r*1.05,r*.8,-r*.4,-r*.25,20)+cyl(r*.9,r*.35,seg=16,z=-r*1.1),'connector'),('receptacle-flange',f+cyl(r*.85,8,seg=16,z=-r*1.1-9),'connector')]+[('receptacle-screw',bolt(d,6,'pan',8).translate((sx*r*1.12,sy*r*1.12,-r*1.1)),'bolt') for sx in(-1,1) for sy in(-1,1)]+[('receptacle-pin',cyl(r*.07,r*.55,seg=6,z=-r*.7).translate((r*.45*math.cos(q),r*.45*math.sin(q),0)),'gold') for q in np.arange(5)*2*PI/5]+[('plug-lockwire',lockwire((r*1.2,0,r*.3),(r*1.15,r*1.1,-r*1.0),.4),'stainless')]
def plugat(M,r,rec=True):
    r=round(r,1); putg(('plug',r),lambda: plug(r),M)
    if rec: putg(('rec',r),lambda: recept(r),M)
def capped(M,r,hang=(0,0,-1)):
    """spare receptacle under a dust cap on a bead chain"""
    r=round(r,1); putg(('rec',r),lambda: recept(r),M,skip=('plug-lockwire','receptacle-pin')); putg(('cap',r),lambda: [('dust-cap',extr([(r*(1.16+.04*(-1)**i)*math.cos(2*PI*i/32),r*(1.16+.04*(-1)**i)*math.sin(2*PI*i/32)) for i in range(32)],r*.8)+cyl(r*1.02,r*1.05,r*.9,20)+box(r*.3,r*.5,r*.5,.4).translate((0,0,r*1.2)),'connector' if r>12 else 'red'),('cap-ring',torus(r*.22,r*.06,10,6).rotate((90,0,0)).translate((0,0,r*1.42)),'stainless')],M)
    a=(M@np.array([0,0,r*1.6,1]))[:3]; b=(M@np.array([r*1.12,r*1.12,-r*1.0,1]))[:3]; h=np.array(hang,float); n=max(9,int((np.linalg.norm(a-b)+r*2.4)/3.2)); t=np.linspace(0,1,n); C=a+t[:,None]*(b-a)+(4*t*(1-t))[:,None]*(h*r*1.5+M[:3,2]*r*.5)
    for c in C: put('cap-chain-bead','stainless',1,lambda: ball(1.45,6),T(*c))
# ---------------------------------------------------------------- sensors: origin on the surface, +z out. returns (parts, frame of the plug face, plug size)
def boss(r,h): return ('sensor-boss',rev([(0,-2),(r*1.35,-2),(r*1.35,1),(r*1.08,h*.45),(r,h-1.2),(r-1.2,h),(0,h)],24),'machined')
def s_press(): return [boss(17,14),('seal-ring',ring(14,9,14,15.6,20),'copper'),('transducer-hex',extr(poly(6,17),13,z=15.6)^rev([(0,0),(15.5,15),(17.2,17.5),(17.2,27),(15.5,28.6),(0,28.6)],24),'stainless'),('transducer-body',rev([(0,28.6),(12.5,28.6),(12.5,33),(15.5,35),(15.5,62),(14.6,62),(14.6,64),(15.5,64),(15.5,78),(13.5,80),(0,80)],24),'stainless'),('transducer-neck',cyl(8.5,10,seg=16,z=80),'stainless'),('transducer-label',ring(16.1,15.5,40,58,24),'plate')],T(0,0,101),12
def s_temp(): return [boss(13,12),('probe-hex',extr(poly(6,13),10,z=12),'stainless'),('probe-stem',cyl(6,24,seg=14,z=22),'stainless'),('probe-jam-nut',extr(poly(6,11),6,z=30)-cyl(5,40,seg=10),'stainless'),('thermocouple-head',rev([(0,46),(20,46),(23,49),(23,72),(0,72)],24)+move(cyl(11,30,seg=16),at((10,0,59),(1,0,0))),'aluminium'),('head-cap',extr([(24.5+.8*(-1)**i)*V(math.cos(i*PI/18),math.sin(i*PI/18)) for i in range(36)],11,z=72.2)+cyl(22,3.5,17,24,z=83.2),'aluminium'),('head-screw',bolt(4,3,'pan',8).translate((0,0,86.7)),'bolt')],at((52,0,59),(1,0,0)),10
def s_speed(): return [boss(15,10),('pickup-locknut',extr(poly(6,16),8,z=10)^rev([(0,0),(14.5,8),(16.2,11),(16.2,16),(14.5,19),(0,19)],24),'stainless'),('pickup-body',rev([(0,18)]+[(9.5+.7*(i%2),18+i*1.6) for i in range(20)]+[(0,49)],18),'stainless'),('pickup-hex',extr(poly(6,12),9,z=49),'stainless')],T(0,0,70),11
def s_flow(): return [('pickup-saddle',box(64,40,13,2,True)-union(*[cyl(3.4,40,seg=10,z=-5).translate((x,0,0)) for x in(-24,24)]),'machined'),('saddle-gasket',box(62,38,1.6).translate((0,0,-.8)),'teflon')]+[('saddle-bolt',bolt(6,15,'hex',10).translate((x,0,14.1)),'bolt') for x in(-24,24)]+[('saddle-washer',washer(6).translate((x,0,13.05)),'bolt') for x in(-24,24)]+[('pickup-can',rev([(0,13),(16,13),(16,17),(14,19),(14,54),(12,57),(0,57)],24)+cyl(9,6,seg=16,z=57),'painted_grey'),('pickup-label',ring(14.6,14,26,44,24),'plate')],T(0,0,77),12
def s_accel(): return [('accelerometer-pad',box(46,46,9,1.5,True),'machined'),('accelerometer-bracket',extr([(-23,0),(23,0),(23,4),(-18,4),(-18,40),(-23,40)],44).rotate((90,0,0)).translate((0,22,9)),'aluminium'),('accelerometer-block',box(27,27,24,1.2,True).translate((0,0,13)),'stainless')]+[('accelerometer-screw',bolt(4,22,'cap',8).translate((x,y,37)),'bolt') for x in(-9,9) for y in(-9,9)]+[('accelerometer-screw',bolt(4,10,'cap',8).translate((19,y,13)),'bolt') for y in(-17,17)],at((30,0,25),(1,0,0)),8
SENS=dict(press=s_press,temp=s_temp,speed=s_speed,flow=s_flow,accel=s_accel); MISS=[]
def sensor(kind,p,d,roll=0,far=400,up=(0,0,1)):
    """look from p along d, stand the sensor on what is there"""
    c=cast(p,d,far)
    if c is None: MISS.append((kind,tuple(np.round(p)))); return None
    q=np.array(p,float)+unit(d)*c[0]; n=c[1] if c[1]@unit(d)<-.5 else -unit(d); M=at(q,n,up,roll); k=('sens',kind)
    if k not in G: G[k]=SENS[kind]()
    L,F,r=G[k]
    for i,(nm,s,mt) in enumerate(L): put(nm,mt,(kind,i),s,M)
    C=M@F; plugat(C,r); return C[:3,3],C[:3,2],r
def bootplug(run,r,end=1):
    """red moulded boot over the last stretch behind a plug: 90 mm, follows the bend"""
    L=run.L[-1]; Q=run.cutpts(L-92,L,9)[::-1] if end else run.cutpts(0,92,9); Q=np.vstack([Q[0]+unit(Q[0]-Q[1])*10,Q]); Rb=max(run.R*1.42,r*.95); one('plug-boot',tube(Q,np.linspace(Rb*1.12,run.R*1.3,len(Q))+np.where(np.arange(len(Q))%4==1,.8,0),run.R*1.08,14),BOOT)
def plugrun(A,via,C,n,r,style,red=True,**k):
    """cable from plug A to plug C, each (face, direction, size); A or C may be a bare point"""
    P=[]; 
    def end(E): f,d,pr=E; e=f+d*(pr*3.2-2); return [e,e+d*max(70,pr*4)]
    a=end(A) if isinstance(A,tuple) else [np.array(A,float)]; c=end(C)[::-1] if isinstance(C,tuple) else [np.array(C,float)]
    run=lay([*a,*via,*c],n,r,style,free=k.pop('free',115),**k)
    if red and isinstance(A,tuple): bootplug(run,A[2],0)
    if red and isinstance(C,tuple): bootplug(run,C[2],1)
    return run
def branch(src,near,via,C,n=4,r=2.6,style='black',red=True,**k):
    """leave the run src near a point, pass via, end in the plug C"""
    if C is None: return None
    a=src.near(near); p=src.pt(a); t=src.tan(a); f,d,pr=C; e=f+d*(pr*3.2-2); nxt=np.array(via[0] if len(via) else e+d*60,float); b=unit(nxt-p); t=t if t@b>0 else -t; b=unit(b+t*.55); run=lay([p,p+b*max(38,src.R*3.2),*via,e+d*max(60,pr*4),e],n,r,style,free=100,**k); boot(src,a,b,run.R)
    if red: bootplug(run,pr)
    return run
def skin(p,d,r,far=300):
    """receptacle standing on a neighbour's surface: returns a plug end"""
    c=cast(p,d,far); q=np.array(p,float)+unit(d)*(c[0] if c else far*.4); M=at(q-unit(d)*(r*1.1+3),-unit(d)); plugat(M,r); return M[:3,3],M[:3,2],r
# ---------------------------------------------------------------- junction box: origin at the mounting face, +z out of the lid
def jbox(w,h,d,seed=1):
    o=[]; t=3; b=extr(slab(w,h,9),d)-extr(slab(w-2*t,h-2*t,7),d,z=t); lip=extr(slab(w+16,h+16,10),3,z=d-3)-extr(slab(w-2*t,h-2*t,7),9,z=d-6); xs=[(-w/2-2,-h/2+16),(-w/2-2,h/2-16),(w/2+2,-h/2+16),(w/2+2,h/2-16),(-w*.2,-h/2-2),(w*.2,-h/2-2),(-w*.2,h/2+2),(w*.2,h/2+2)]
    pads=union(*[cyl(8,4,seg=16,z=-4).translate((sx*(w/2-16),sy*(h/2-16),0)) for sx in(-1,1) for sy in(-1,1)])
    H=union(*[cyl(2.6,40,seg=8,z=d-14).translate((x,y,0)) for x,y in xs]); o+=[('box-body',b+lip-H,'painted_grey'),('box-foot-pad',pads,'rubber'),('lid-gasket',extr(slab(w+15,h+15,10),1.6,z=d)-extr(slab(w-10,h-10,7),9,z=d-3)-H,'rubber')]
    lid=extr(slab(w+16,h+16,10),2.6,z=d+1.6)+extr(slab(w-26,h-26,8),3,z=d+4.2,top=.955)-H; o.append(('box-lid',lid,'painted_grey'))
    for x,y in xs: o+=[('lid-screw',bolt(4.6,8,'pan',8).translate((x,y,d+5.0)),'bolt'),('lid-washer',washer(4.6).translate((x,y,d+4.25)),'bolt')]
    for x in(-w*.32,w*.32): o+=[('hinge-leaf',box(34,14,2,.4).translate((x,h/2+9,d+5.4))+box(34,2,18,.4).translate((x,h/2+9.6,d-6)),'stainless'),('hinge-knuckle',move(cyl(3.6,34,seg=12,z=-17),at((x,h/2+14,d+3.2),(1,0,0))),'stainless')]
    for y in(-h*.2,h*.12): 
        o.append(('terminal-strip',box(w*.72,20,14,1).translate((0,y,12)),'ceramic')); n=int(w*.72/14)
        for i in range(n): o.append(('terminal-screw',bolt(3.4,6,'pan',8).translate(((i-(n-1)/2)*13.6,y,19)),'bronze'))
    o+=[(a,s.translate((-w*.12,-h*.05,d+7.2)),mt) for a,s,mt in dataplate(74,42,1.1,seed)]
    o+=[('box-latch',box(12,22,4,.8).translate((s*w*.36,-h/2-3,d+6)),'stainless') for s in(-1,1)]
    return o
def gland(r): return [('gland-body',extr(poly(6,r*1.7),r*.7)+cyl(r*1.25,r*1.5,seg=18),'aluminium'),('gland-nut',(extr(poly(6,r*1.6),r*.9,z=r*1.3)^rev([(0,r*1.3),(r*1.45,r*1.3),(r*1.62,r*1.6),(r*1.45,r*2.2),(0,r*2.2)],24))-cyl(r*1.02,r*9,seg=14),'aluminium'),('gland-seal',ring(r*1.3,r*1.0,r*2.2,r*2.6,16),'rubber')]
class Box:
    def __init__(s,M,w,h,d,seed,far=330):
        s.M=M; s.w,s.h,s.d=w,h,d; putg(('box',w,h,d),lambda: jbox(w,h,d,seed),M)
        for sx in(-1,1):
            for sy in(-1,1):
                q=(M@np.array([sx*(w/2-16),sy*(h/2-16),-4,1]))[:3]; c=cast(q,-M[:3,2],far)
                if c: L=round(c[0],1); one('box-post',move((extr(poly(6,9),L)-ring(20,7.4,L*.3,L*.7,12) if L>30 else cyl(8,L,seg=12))+cyl(15,min(4,L*.4),seg=16,z=L-min(4,L*.4)),M@at((sx*(w/2-16),sy*(h/2-16),-4),(0,0,-1))),'stainless')
                put('box-mount-screw','bolt','x',lambda: bolt(6,8,'cap',8),M@T(sx*(w/2-16),sy*(h/2-16),4))
    def port(s,side,u): z=s.d*.45; k={'x+':((s.w/2,u,z),(1,0,0)),'x-':((-s.w/2,u,z),(-1,0,0)),'y+':((u,s.h/2,z),(0,1,0)),'y-':((u,-s.h/2,z),(0,-1,0))}[side]; return s.M@at(*k)
    def gl(s,side,u,r): F=s.port(side,u); r=round(r,1); putg(('gl',r),lambda: gland(r),F); return F[:3,3]+F[:3,2]*2,F[:3,2]
    def pl(s,side,u,r): F=s.port(side,u)@T(0,0,r*1.1+3); plugat(F,r); return F[:3,3],F[:3,2],r
    def cap(s,side,u,r): capped(s.port(side,u)@T(0,0,r*1.1+3),r)
def onring(deg,z,rr): return at(polar(rr,deg,z),polar(1,deg,0),(-math.sin(math.radians(deg)),math.cos(math.radians(deg)),0))
def pp(r,deg,z): return polar(r,deg,z)+np.array([PX,0,0])         # a point round the pump axis
def strap(p,q,bow,w=15,nrm=None):
    """flat woven bonding strap with crimped lugs and bolts"""
    p,q,bow=np.array(p,float),np.array(q,float),np.array(bow,float); t=np.linspace(0,1,26)[:,None]; P=p+(q-p)*t+bow*4*t*(1-t); n=nrm if nrm is not None else bow; one('bonding-strap',sweep(P,[(1.3,-w/2),(1.3,w/2),(-1.3,w/2),(-1.3,-w/2)],up=n,scale=1+.03*(-1.)**np.arange(26)),'braid')
    for a,b in((p,P[1]-p),(q,P[-2]-q)):
        M=at(a,n,b); put('strap-lug','copper',w,lambda: extr(slab(34,w+2,5),3.4,[(-9,0,3.4)],z=-1.7),M@T(-6,0,0)); put('strap-bolt','bolt',1,lambda: bolt(6,7),M@T(-15,0,2.6)); put('strap-washer','bolt',1,lambda: washer(6),M@T(-15,0,1.7))
# ================================================================ the routes
IN=lambda p: ([-p[0],-p[1],0],)                                  # clamp feet look for the chamber
PU=lambda p: ([PX-p[0],-p[1],0],)                                # clamp feet look for the pump
DU=lambda p: (toduct(p)[1]-p,)                                   # clamp feet look for the duct
ANY=lambda p: ([-p[0],-p[1],0],[PX-p[0],-p[1],0],[0,0,1],[0,0,-1],[0,1,0],[0,-1,0])
RUN={}
print("1",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # two trunks, 37 wires each, from the panel floor down behind the pump
for s,nm in((-1,'A'),(1,'B')):
    M=at((1470,s*360,1501.4-24.5),(0,0,-1)); plugat(M,19)
    t=lay([(1470,s*360,1501-24-58),(1470,s*436,1412),(1250,s*455,1440),(930,s*440,1452),(800,s*330,1400),(772,s*292,1240),(772,s*292,1000),(778,s*312,640),(770,s*330,470),(560,s*430,330),polar(655,s*46,300)],37,2.45,sleeves=[(.80,.95)],ups=ANY,step=150,tie_mm=50,sag=6,seed=11+s,rb=110); RUN[nm]=t
print("2",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # rings round the chamber
def ringrun(z,r,a0,a1,n,wr,src,seed,style='wires',**k):
    d=np.sign(a1-a0)*np.array([-math.sin(math.radians(a1)),math.cos(math.radians(a1)),0]); q=lay([*src,*[polar(r,a,z) for a in np.linspace(a0,a1,max(3,int(abs(a1-a0)/9)+1))]],n,wr,style,ups=IN,seed=seed,rb=90,**k)
    f=q.pt(q.L[-1]); M=at(f+d*14*3.2,-d); putg(('splice',a1>0),lambda: plug(14)+([] if a1<0 else [x for x in recept(14) if x[0] in('receptacle-shell','receptacle-pin')]),M); return q
for s,nm in((-1,'A'),(1,'B')):
    t=RUN[nm]; e=t.pt(t.L[-1]); RUN['mid'+nm]=ringrun(300,645,s*50,s*172.6,19,2.45,[e],20+s,step=170)
    p=t.pt(t.near((775,s*300,800))); q=ringrun(746,632,s*52,s*172.4,12,2.5,[p,(745,s*330,760),(560,s*440,748)],30+s,step=170); RUN['top'+nm]=q; boot(t,t.near((775,s*300,800)),(-.6,s*.2,-.7),q.R)
print("3",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # uprights
for i,(a,n,st,kd,ze) in enumerate(((68,12,'wires','press',-40),(96,7,'wrap','temp',-110),(118,7,'black','accel',60),(160,12,'wires','press',-120),(196,7,'black','flow',-60),(213,7,'wrap','accel',90),(238,7,'wrap','press',-110),(258,7,'black','temp',-140),(306,7,'wrap','accel',-60))):
    src=RUN['topB' if a<180 else 'topA']; q0=src.near(polar(632,a,746)); C=sensor(kd,polar(900,a+4,ze),-polar(1,a+4,0),far=420)
    if C: f,d,pr=C; end=[polar(712,a,ze+230)]+([f+d*130+V(0,0,60)] if kd in('press','flow') else [polar(655,a+4,ze+170)]); u=lay([src.pt(q0),polar(668,a,722),polar(705,a,640),*end,f+d*pr*7,f+d*(pr*3.2-2)],n,2.5,st,ups=IN,step=185,seed=50+i,rb=60,sag=8,free=110,sleeves=((.5,.72),) if st=='wires' else ()); RUN[a]=u; boot(src,q0,(polar(.75,a,0)-V(0,0,.66)),u.R*.8); bootplug(u,pr)
print("4",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # the fan: eight black looms side by side into one olive bracket at the foot of the power head
FA=-77; FR=716; FZ=196; W0=8*36
B0=onring(FA,FZ,FR)@R('z',0); Fx=polar(1,FA,0); Fy=np.cross((0,0,1),Fx); FM=np.eye(4); FM[:3,0]=Fy; FM[:3,1]=-Fx; FM[:3,2]=(0,0,1); FM[:3,3]=polar(FR,FA,FZ)
c=cast(polar(FR-40,FA,FZ-30),-Fx,300); dep=c[0]+40 if c else FR-527
hol=[((i-3.5)*36,0,14) for i in range(8)]; one('fan-bracket',move(extr(slab(W0+40,64,8),5,hol,z=-5)+box(W0+40,4,46,.8).translate((0,-30,-26))+union(*[extr([(-30,0),(30,0),(30,-10),(-22,-44)],4).rotate((90,0,90)).translate((x-2,0,-4.5)) for x in(-W0/2-15,-W0/6,W0/6,W0/2+15)]),FM),'connector')
for x in(-W0/2+10,0,W0/2-10):
    one('fan-bracket-arm',move(box(34,5,dep-28,1).rotate((90,0,0)).translate((x,30+(dep-28)/2,-30))+box(34,44,5,1).rotate((90,0,0)).translate((x,dep-2.6,-30)),FM),'connector')
    for zz in(-14,14): put('fan-bracket-bolt','bolt',1,lambda: bolt(7,6),FM@at((x,dep-5.2,-30+zz),(0,-1,0)))
for i in range(8):
    x=(i-3.5)*36; u=(i-3.5)/3.5; F=FM@T(x,0,14.6); plugat(F,11.5); E=(F[:3,3],F[:3,2],11.5); a1=FA+u*17
    q=plugrun((polar(662,a1,738)),[polar(742+8*(i%2),FA+u*15,660),polar(742,FA+u*13,470),polar(728,FA+u*11.8,330)],E,4,(2.7,3.3,2.7,3.6)[i%4],'black',ups=IN,seed=80+i,step=200,sag=12,rb=80,free=125)
    F2=FM@at((x,0,-19.6),(0,0,-1)); plugat(F2,11.5)
    if i%2:
        kd=('press','accel','temp','press')[i//2]; a2=FA+u*17; C=sensor(kd,polar(900,a2,(-60,20,-100,-10)[i//2]),-polar(1,a2,0),far=420)
        if C: plugrun((F2[:3,3],F2[:3,2],11.5),[C[0]+C[1]*120+V(0,0,50)] if kd=='press' else [],C,4,2.6,'black' if i%4==1 else 'brown',ups=IN,seed=90+i,step=170,free=110)
    else: S[('plug-shell','connector',(('plug',11.5),1))][3].pop(); 
print("5",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # pump front: thick black and brown cables from the panel floor down the pump, to sensors on pump, turbine and heat exchanger
def panelplug(x,y,r): M=at((x,y,1501.4-r*1.1-3.1),(0,0,-1)); plugat(M,r); return M[:3,3],M[:3,2],r
PF=((-33,'press',1330,'black',3.3),(-27,'speed',700,'brown',2.9),(-20,'temp',310,'black',3.7),(-13,'press',820,'black',2.7),(-6,'flow',-300,'brown',3.5),(1,'accel',1010,'black',3.0),(8,'temp',180,'black',3.9),(15,'press',620,'brown',2.6),(23,'press',-420,'black',3.4),(31,'speed',1290,'black',2.8),(39,'accel',540,'brown',3.0))
for i,(a,kd,z,st,wr) in enumerate(PF):
    a=a*.93+2.5
    rr=556+10*(i%2); C=sensor(kd,pp(900,a+(4 if z<1200 else 3),z),pp(1,a,0)*0-polar(1,a,0),far=700,roll=(180 if kd in('temp','accel') else 0)); ph=math.radians(a); py=max(-330,min(330,560*math.sin(ph)*1.0)); px=PX+math.sqrt(max(0,352**2-0*py**2)); A=panelplug(px,py,14)
    if C is None: continue
    f,d,pr=C; hang=[pp(rr,a,1400)] + ([pp(rr,a,z+260)] if z<1100 else []) + ([pp(rr+30,a+1,z+100)] if z<1100 else [])
    if kd in('press','speed','flow'): hang+=[f+d*105+V(0,0,55)]
    plugrun(A,hang,C,4,wr,st,ups=PU,seed=120+i,step=210,sag=10,rb=70,free=120)
print("6",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # along the big ducts
for s in(-1,1):
    k='1' if s<0 else '2'; X1=LOX_DUCT[k][0][0]
    for i,(ang,st,wr,x1) in enumerate(((-24,'black',3.6,330),(6,'brown',3.0,250),(36,'black',3.3,410))):
        rr=96+42; y=s*(1054.1+rr*math.cos(math.radians(ang))); z=1264.9+rr*math.sin(math.radians(ang)); xp=min(1480,X1+0) if s<0 else 1180; A=panelplug(1290+i*60 if s<0 else 1250+i*60,s*(935-i*22),14); C=sensor(('press','temp','press')[i],(x1-280,s*1400,1264.9+(0,-60,70)[i]),(0,-s,0),far=300)
        if C: plugrun(A,[(1290+i*60 if s<0 else 1250+i*60,s*(905-i*8),1425-i*6),*[(1255+i*50-j*25 if s<0 else 1200+i*50-j*45,s*(1054.1+(rr+6)*math.cos(math.radians(q))),1264.9+(rr+6)*math.sin(math.radians(q))) for j,q in enumerate(np.linspace(118,ang+18,4))],(1090 if s<0 else 900,y,z),(x1+120,y,z)],C,4,wr,st,ups=DU,seed=150+i+10*s,step=200,rb=80,far=120,free=125)
    X=FUEL_DUCT[k][1][0]
    for i,(ang,st,wr) in enumerate(((-15,'black',3.5),(25,'brown',3.1),)):
        rr=73+38; c_,s_=math.cos(math.radians(ang)),math.sin(math.radians(ang)); y=s*(1054+rr*c_); C=sensor(('speed','temp')[i],(60-i*120,s*1350,890+i*50),(0,-s,0),far=300); tail=[(X-230,y,335.3+rr*s_),(250,s*(998+rr*c_),335.3+rr*s_),(20+i*50,s*(998+rr*c_),480),(20+i*30,s*(1000+rr),700)]
        if C and s<0: vp=lambda q,z: (X+(rr+4)*math.cos(math.radians(q)),-1054+(rr+4)*math.sin(math.radians(q)),z); plugrun(panelplug(1560+i*42,-318+i*34,14),[pp(566,-39+i*3,1380),pp(585,-37+i*3,1130),(1800,-520+i*30,1040),(1800+i*20,-800,930),vp(-62+i*25,810),vp(-75+i*25,470),(X-60+i*30,y,380+rr*s_)]+tail,C,4,wr,st,ups=ANY,seed=170+i,step=210,rb=80,far=200,free=120)
        elif C: branch(RUN['B'],(772,300,900-i*120),[(815,480,800-i*110),(840,800,740-i*60),(X-30+i*50,y,650),(X-60+i*50,y,450)]+tail,C,4,wr,st,ups=ANY,seed=180+i,step=210,rb=80,far=200)
print("7",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # gas generator, valves, turbine: branches off trunks and rings
gx,gy=GG['x'],GG['y']; gd=lambda a: polar(1,a,0)
for i,(a,z,kd,st,wr,src,near) in enumerate(((-120,700,'press','black',3.2,'topA',(330,-540,746)),(-85,600,'temp','brown',2.8,'topA',(420,-480,746)),(-60,480,'temp','black',3.4,'midA',(430,-480,300)),(-150,560,'press','black',2.7,'midA',(400,-505,300)),(-100,900,'speed','brown',2.6,'topA',(260,-575,746)),(-30,780,'press','black',3.0,'A',(775,-300,760)))):
    C=sensor(kd,np.array([gx,gy,z])+gd(a)*330,-gd(a),far=330); 
    if C: f,d,pr=C; branch(RUN[src],near,[],C,4,wr,st,ups=ANY,seed=200+i,sag=16,step=220)
for s in(-1,1):
    n='A' if s<0 else 'B'
    for i,(a,kd,p,d,via) in enumerate(((100,'press',(-420,s*1054,1310),(1,0,0),[(-170,s*735,800),(-215,s*735,1000),(-330,s*900,1240)]),(112,'accel',(-420,s*1090,1215),(1,0,0),[(-290,s*690,800),(-320,s*700,1000),(-360,s*930,1130)]),(106,'speed',(-330,s*998,930),(1,0,0),[(-225,s*700,790),(-270,s*800,850)]))):
        C=sensor(kd,p,d,far=400); near=polar(632,s*a,746)
        if C: branch(RUN['top'+n],near,via,C,4,(3.2,2.7,2.9)[i],('black','brown','black')[i],ups=ANY,seed=220+i+5*s,step=200)
print("8",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # junction boxes
BX=dict(J1=(Box(onring(249,625,724),230,150,62,1),'topA','midA',249),J2=(Box(onring(77,480,724),210,140,58,2),'topB','midB',77),J3=(Box(onring(182,560,724),230,150,62,3),'topB','midB',176))
for nm,(B,ta,tb,dg) in BX.items():
    up='y+'
    for side,u,rn,z,da in(('x+',-45,ta,746,16),('x+',0,ta,746,12),('x+',40,tb,300,14),('x-',-45,tb,300,-14),('x-',0,ta,746,-12)):
        f,d=B.gl(side,u,8); run=RUN[rn]; ps=B.M[:3,0]*(1 if side=='x+' else -1); near=f+d*170; near=np.array([near[0],near[1],z]); a=run.near(near); p=run.pt(a); nx=f+d*80; b=unit(nx-p); t=run.tan(a); t=t if t@b>0 else -t; b=unit(b+.5*t); q=lay([p,p+b*50,nx,f],4,2.5,'black' if u else 'wrap',ups=IN,free=80,labels=False); boot(run,a,b,q.R)
    B.cap('y+',-60,13); B.cap('y+',40,11); B.cap('y-',-50,13)
print("9",round(time.time()-T00,1),round(time.process_time(),1),flush=True) # bonding straps
for a,z in((40,790),(-62,600),(215,-60),(120,420)): strap(polar(531,a,z),polar(531,a+13,z-20),polar(55,a+6,0),nrm=polar(1,a+6,0))
def flush():
    m.parts=[]
    for (name,s,mat,A) in S.values():
        if A: m.add(name,s,mat,A)
    json.dump(RAY,open(RAYF,'w')); m.save(); print('clamps',NC[0],'without a foot',NC[1],'sensors that found nothing',MISS)
if __name__=='__main__': flush()
