import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('blankets')
# Insulation blankets, half fitted, far side and back only. That a flight engine wore foil-faced batting is published; sizes, seams, hardware and where the edges stop are assumed.
# Heights h are measured from the inner face of a blanket along the outward normal of the surface it lies on.
E0=5.0; RIM=32; G=12.0                                                    # thickness of the flat hem, its width, grid of the foil
class Surf:
    """(u,v) in mm on a surface -> point and outward normal"""
    def __init__(s,f,ref): s.f=f; s.ref=ref                                # ref(p) = any vector pointing roughly outward
    def pn(s,u,v):
        u,v=np.broadcast_arrays(np.asarray(u,float),np.asarray(v,float)); p=s.f(u,v); a=s.f(u+.5,v)-s.f(u-.5,v); b=s.f(u,v+.5)-s.f(u,v-.5); n=np.cross(a,b); n/=np.linalg.norm(n,axis=-1)[...,None]; w=np.sign((n*s.ref(p)).sum(-1)); return p,n*w[...,None]
    def at(s,u,v,h=0,roll=0):
        p,n=s.pn(u,v); t=s.f(np.float64(u)+1,np.float64(v))-p; return at(p+n*h,n,t,roll)
def turned(rz,a0,rm,cx=None,cy=0.):
    """surface of revolution: rz = list of (r,z) down the wall, angle grows with u"""
    Q=np.array(rz,float); L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]); X=np.zeros(len(Q)) if cx is None else np.broadcast_to(np.asarray(cx,float),(len(Q),))
    def f(u,v):
        t=np.radians(a0)+u/rm; r=np.interp(v,L,Q[:,0])+np.where(v<0,v*(Q[1,0]-Q[0,0])/L[1],0); z=np.interp(v,L,Q[:,1])+np.where(v<0,v*(Q[1,1]-Q[0,1])/L[1],0)+np.where(v>L[-1],(v-L[-1])*(Q[-1,1]-Q[-2,1])/(L[-1]-L[-2]),0); x=np.interp(v,L,X); return np.stack([x+r*np.cos(t),cy+r*np.sin(t),z],-1)
    def ref(p): return np.stack([p[...,0]-np.interp(-p[...,2],-Q[:,1],X),p[...,1]-cy,0*p[...,2]],-1)
    s=Surf(f,ref); s.L=L[-1]; return s
def folded(S,uf,Rr,deg):
    """the same surface, turned back on itself beyond u=uf"""
    def pn(u,v):
        u,v=np.broadcast_arrays(np.asarray(u,float),np.asarray(v,float)); p,n=S.pn(np.minimum(u,uf),v); t=S.f(np.minimum(u,uf)+.5,v)-S.f(np.minimum(u,uf)-.5,v); t/=np.linalg.norm(t,axis=-1)[...,None]; e=np.maximum(u-uf,0); ph=np.minimum(e/Rr,math.radians(deg)); q=e-ph*Rr; c,s=np.cos(ph)[...,None],np.sin(ph)[...,None]
        return p+Rr*s*t+Rr*(1-c)*n+q[...,None]*(c*t+s*n), c*n-s*t
    F=Surf(None,None); F.pn=pn; F.f=lambda u,v: pn(u,v)[0]; return F
def noise(seed,lo=34,hi=120,n=11):
    g=np.random.default_rng(seed); K=[(2*PI/w*np.array([math.cos(a),math.sin(a)]),f,w/hi) for w,a,f in zip(np.geomspace(lo,hi,n),g.uniform(0,PI,n),g.uniform(0,6.28,n))]; q=sum(k[2] for k in K)
    return lambda u,v: sum(w*np.sin(k[0]*u+k[1]*v+f) for k,f,w in K)/q*2.2      # about -1..1
def shell(P,N,hi,lo,flip=None):
    """closed sheet between two heights over a grid of points"""
    a,b=hi.shape; W=np.concatenate([(P+N*hi[...,None]).reshape(-1,3),(P+N*lo[...,None]).reshape(-1,3)]); i,j=np.meshgrid(np.arange(a-1),np.arange(b-1),indexing='ij'); q=lambda i,j: i*b+j; A,B,C,D=q(i,j),q(i+1,j),q(i+1,j+1),q(i,j+1); odd=((i+j)%2==0)[...,None]
    t1=np.where(odd,np.stack([A,B,D],-1),np.stack([A,B,C],-1)); t2=np.where(odd,np.stack([B,C,D],-1),np.stack([A,C,D],-1)); top=np.concatenate([t1.reshape(-1,3),t2.reshape(-1,3)]); e=a*b
    rim=np.concatenate([q(np.arange(a-1),0),q(a-1,np.arange(b-1)),q(np.arange(a-1,0,-1),b-1),q(0,np.arange(b-1,0,-1))]); nx=np.roll(rim,-1); side=np.concatenate([np.stack([nx,rim,rim+e],-1),np.stack([nx,rim+e,nx+e],-1)]); F=np.concatenate([top,top[:,::-1]+e,side]); s=solid(W,F); return s if s.volume()>0 else solid(W,F[:,::-1])
def rail(P,N,sec,closed=True,wave=0):
    """section (x sideways, y along the normal) carried along a path with known normals"""
    P=np.asarray(P,float); t=(np.roll(P,-1,0)-np.roll(P,1,0)) if closed else np.gradient(P,axis=0); t/=np.linalg.norm(t,axis=1)[:,None]; X=np.cross(N,t); X/=np.linalg.norm(X,axis=1)[:,None]; sec=np.array(sec,float); n,k=len(P),len(sec); sc=(1+wave*(-1.)**np.arange(n))[:,None,None]
    W=(P[:,None]+sc*sec[None,:,:1]*X[:,None]+sc*sec[None,:,1:]*N[:,None]).reshape(-1,3); M=n if closed else n-1; i=np.arange(M)[:,None]*k; j=((np.arange(M)+1)%n)[:,None]*k; a=np.arange(k)[None]; b=(a+1)%k; F=np.concatenate([np.stack([i+a,i+b,j+b],-1).reshape(-1,3),np.stack([i+a,j+b,j+a],-1).reshape(-1,3)])
    if not closed:
        from kit import _caps
        q=np.sum(sec[:,0]*np.roll(sec[:,1],-1)-np.roll(sec[:,0],-1)*sec[:,1]); c=_caps(sec if q>0 else sec[::-1]); c=c if q>0 else (k-1-c)[:,::-1]; F=np.concatenate([F,c[:,::-1],c+(n-1)*k])
    s=solid(W,F); return s if s.volume()>0 else solid(W,F[:,::-1])
BIND=[(4,.4),(2.6,-1.6),(-13,-1.6),(-13,-.25),(0,-.25),(0,6.6),(-13,6.6),(-13,8.2),(2.4,8.2),(4,6.2)]                 # folded woven tape, 13 lap; +x is off the edge
def rounded(U,V,r=16,d=11):
    o=[]
    for x,y,a in ((U-r,V-r,0),(r,V-r,90),(r,r,180),(U-r,r,270)): o+=[(x+r*math.cos(q),y+r*math.sin(q)) for q in np.radians(np.linspace(a,a+90,4))]
    o=np.array(o+[o[0]]); s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(o,axis=0),axis=1))]); n=int(s[-1]/d)//2*2; t=np.linspace(0,s[-1],n+1)[:-1]; return np.interp(t,s,o[:,0]),np.interp(t,s,o[:,1])
class Panel:
    """one quilted blanket: outer foil, felt, inner foil, bound edge, quilting thread. holes=[(u,v,ru,rv)], tufts=[(u,v)] where a stud pulls it down, cut=(u0,u1,v0,v1) window in the outer foil"""
    def __init__(s,S,U,V,seed,th=15,emboss=2.0,cr=3.0,q=(88,88),holes=(),tufts=(),cut=None,at=None,fine=False,grom=False,inner=False):
        g=np.random.default_rng(seed); s.S,s.U,s.V,s.th,s.seed,s.holes=S,U,V,th,seed,holes; s.flats=list(tufts)+[(a,b) for a in(44,U-44) for b in(44,V-44)]*bool(grom)
        def lines(L,p): n=max(1,round((L-2*RIM)/p)); x=np.linspace(RIM,L-RIM,n+1); x[1:-1]+=g.uniform(-.07,.07,n-1)*p; k=max(4,round(L/G)); x[1:-1]=np.round(x[1:-1]/L*k)*L/k; return x
        qu,qv=lines(U,q[0]),lines(V,q[1]); s.qu,s.qv=qu,qv; cn=noise(seed); fn=noise(seed+500,26,60,7)
        def pil(x,Q): k=np.clip(np.searchsorted(Q,x)-1,0,len(Q)-2); f=np.clip((x-Q[k])/(Q[k+1]-Q[k]),0,1); return np.sin(PI*f)**.5
        def H(u,v,smooth=False):
            u,v=np.broadcast_arrays(np.asarray(u,float),np.asarray(v,float)); d=np.minimum(np.minimum(u,U-u),np.minimum(v,V-v)); w=np.clip((d-30)/16,0,1); w=w*w*(3-2*w); k=.16+.84*np.minimum(pil(u,qu),pil(v,qv))**.9
            for a,b,ra,rb in holes: w=np.minimum(w,np.clip((np.hypot((u-a)/ra,(v-b)/rb)-1)*min(ra,rb)/14-1,0,1))
            fl=np.zeros(u.shape)
            for a,b in s.flats: fl=np.maximum(fl,np.exp(-(np.hypot(u-a,v-b)/23)**6))
            h=E0+(th-E0)*w*k; h=h if smooth else np.maximum(h+w*(cr*(1-1.6*np.abs(cn(u,v)))*(.2+.8*k)*.9+.8*fn(u,v)),4.2); return h*(1-fl)+(E0+2.6*w)*fl
        s.H=H; nu,nv=max(4,round(U/G)),max(4,round(V/G)); u,v=np.meshgrid(np.linspace(0,U,nu+1),np.linspace(0,V,nv+1),indexing='ij'); P,N=S.pn(u,v); h=H(u,v); i,j=np.indices(u.shape); edge=(i==0)|(j==0)|(i==nu)|(j==nv); cu,cv=(i==0)|(i==nu),(j==0)|(j==nv); u=np.where(cu&cv,np.where(i==0,6,U-6),u); v=np.where(cu&cv,np.where(j==0,6,V-6),v); P,N=S.pn(u,v); h=H(u,v); on=np.zeros(u.shape,bool)
        for x in qu[1:-1]: on|=np.abs(u-x)<1
        for x in qv[1:-1]: on|=np.abs(v-x)<1
        for a,b in s.flats: on|=np.hypot(u-a,v-b)<24
        edge=edge|on; dm=emboss*((i+j)%2==1)*(~edge); top=np.minimum(h+dm,np.where(np.minimum(np.minimum(u,U-u),np.minimum(v,V-v))<14,6.2,99)); s.emb=emboss
        fo=shell(P,N,top,h-1.5); mu,mv=(nu,nv) if fine else (max(3,nu//2),max(3,nv//2)); a,b=np.meshgrid(np.linspace(0,U,mu+1),np.linspace(0,V,mv+1),indexing='ij'); ii,jj=np.indices(a.shape); cc=((ii==0)|(ii==mu))&((jj==0)|(jj==mv)); a=np.where(cc,np.where(ii==0,7,U-7),np.clip(a,1,U-1)); b=np.where(cc,np.where(jj==0,7,V-7),np.clip(b,1,V-1)); p2,n2=S.pn(a,b); hm=np.minimum.reduce([H(a+x,b+y) for x in(-12,-6,0,6,12) for y in(-12,-6,0,6,12)]) if not fine else H(a,b); low=.05+(3.2*(1-np.minimum(pil(a,qu),pil(b,qv)))*np.clip((np.minimum(np.minimum(a,U-a),np.minimum(b,V-b))-30)/12,0,1)+1.2*(1+cn(b,a))*.5 if inner else 0*a); fe=shell(p2,n2,np.maximum(hm-1.7,low+2.0),low+1.4); fi=shell(p2,n2,low+1.3,low)
        if holes:
            K=[move(cyl(1,80,seg=28,z=-30).scale((ra,rb,1)),S.at(x,y)) for x,y,ra,rb in holes]; K=union(K); fo,fe,fi=fo-K,fe-K,fi-K
        if cut: 
            c=S.at((cut[0]+cut[1])/2,(cut[2]+cut[3])/2,th); fo=fo-move(box(cut[1]-cut[0],cut[3]-cut[2],th*1.7),c)
        m.add('blanket-outer-foil',fo,'foil',at,'bright embossed face of the blanket'); m.add('blanket-felt',fe,'cloth',at,'batting that does the insulating'); m.add('blanket-inner-foil',fi,'foil',at,'face towards the engine')
        x,y=rounded(U,V); s.bind(x,y,at); 
        for a,b,ra,rb in holes:
            n=max(16,int(PI*(ra+rb)/9)//2*2); t=np.arange(n)*2*PI/n; s.bind(a+ra*np.cos(t),b+rb*np.sin(t),at,'cut-out-binding')
        for L,ax in ((qu[1:-1],0),(qv[1:-1],1)):
            for c in L:
                e=(V if ax==0 else U)-2*RIM; w=np.linspace(RIM,RIM+e,int(e/9)); a,b=(np.full(len(w),c),w) if ax==0 else (w,np.full(len(w),c)); ok=np.ones(len(w),bool)
                for x0,y0,ra,rb in holes: ok&=np.hypot((a-x0)/(ra+13),(b-y0)/(rb+13))>1
                if cut: ok&=~((a>cut[0]-4)&(a<cut[1]+4)&(b>cut[2]-4)&(b<cut[3]+4))
                for r in np.split(np.arange(len(w)),np.where(np.diff(ok.astype(int))!=0)[0]+1):
                    if ok[r[0]] and len(r)>4:
                        if inner: pp,nn=S.pn(a[r],b[r]); m.add('quilting-thread',sweep(pp+nn*(2.0-.9*(np.arange(len(r))%2))[:,None],[(1.0*math.cos(t),1.0*math.sin(t)) for t in np.arange(4)*PI/2],1+.25*(-1.)**np.arange(len(r))),'tape',at)
                        pp,nn=S.pn(a[r],b[r]); hh=H(a[r],b[r])+.5; m.add('quilting-thread',sweep(pp+nn*(hh+.9*(np.arange(len(r))%2))[:,None],[(1.0*math.cos(t),1.0*math.sin(t)) for t in np.arange(4)*PI/2],1+.25*(-1.)**np.arange(len(r))),'tape',at,'holds the batting in place')
    def bind(s,x,y,at=None,name='edge-binding'):
        p,n=s.S.pn(x,y); b=rail(p,n,BIND if name=='edge-binding' else [(-a,q) for a,q in BIND],True,.035)
        # the open side of the section must face the cloth: test one section
        m.add(name,b,'cloth',at,'woven tape folded over the raw edge')
    def spot(s,u,v,h=0,roll=0): return s.S.at(u,v,float(s.H(u,v))+h,roll)
def flap(S,u0,u1,v0,v1,seed,curl=0,axis='u'):
    """strip of plain foil over a seam, snapped along one side, the other side free and a little lifted"""
    a,b=np.meshgrid(np.linspace(u0,u1,max(4,round((u1-u0)/9))+1),np.linspace(v0,v1,max(4,round((v1-v0)/9))+1),indexing='ij'); p,n=S.pn(a,b); f=(a-u0)/(u1-u0) if axis=='u' else (b-v0)/(v1-v0); w=(b-v0)/(v1-v0) if axis=='u' else (a-u0)/(u1-u0); c=noise(seed,24,80); h=14.6+2.4*(1-1.4*np.abs(c(a,b)))*np.clip((f-.2)*5,0,1)-1.5*np.clip(1-f*4,0,1)+curl*np.clip((f-.45)/.55,0,1)**2*(.35+.65*w**2); h=np.maximum(h,12.8)
    m.add('overlap-flap',shell(p,n,h+1.2,h),'foil',job='covers the gap and lacing between two blankets')
    L=(v1-v0) if axis=='u' else (u1-u0); k=max(3,round(L/75))
    for t in np.linspace(16,L-16,k): u,v=(u0+11,v0+t) if axis=='u' else (u0+t,v0+11); put('flap-post',S.at(u,v,4.6)); put('snap-cap',S.at(u,v,14.6))
# ---------------------------------------------------------------- small hardware, one shape each, placed at the end
PL={}
def put(k,M): PL.setdefault(k,[]).append(M)
def button(M): put('lacing-button',M); put('button-washer',M)
def stud_at(P,u,v,stand):
    """stud from the metal through the blanket: foot, post, big washer, snap cap"""
    h=float(P.H(u,v))+.6; put(('stud',round(stand),round(h)),P.S.at(u,v)); put('retaining-washer',P.S.at(u,v,h)); put('snap-cap',P.S.at(u,v,h+2.2))
def lace(A,B,wire=1.0):
    """criss-cross wire between two rows of buttons (4x4 placements)"""
    n=min(len(A),len(B)); A,B=A[:n],B[:n]
    for k in(0,1):
        pts=[]
        for i in range(n):
            M=(A if (i+k)%2==0 else B)[i]; O=(B if (i+k)%2==0 else A)[i]; c=M[:3,3]+M[:3,2]*(4.6+1.9*k); o=c-O[:3,3]-O[:3,2]*(4.6+1.9*k); o/=np.linalg.norm(o); t=(A[-1][:3,3]-A[0][:3,3]); t/=np.linalg.norm(t); pts+=[c-t*5.2+o*1.5,c+o*5.4,c+t*5.2+o*1.5]
        m.add('lacing-wire',sweep(np.array(pts),[(wire*math.cos(q),wire*math.sin(q)) for q in np.arange(5)*2*PI/5]),'stainless',job='pulls neighbouring blankets together')
def edge(P,side,n=0,inset=21,pitch=62,kind='button',skip=()):
    """row of buttons along one side of a blanket: u0 u1 v0 v1"""
    L=P.V if side[0]=='u' else P.U; n=n or max(3,round((L-50)/pitch)); o=[]
    for i,t in enumerate(np.linspace(34,L-34,n)):
        u,v={'u0':(inset,t),'u1':(P.U-inset,t),'v0':(t,inset),'v1':(t,P.V-inset)}[side]; M=P.spot(u,v,P.emb*.5+.2)
        if kind=='button': button(M)
        else: put('lacing-hook',M); put('hook-rivet',M)
        o.append(M)
    return o
def drape(P,u0,u1,v0,v1,name,mat,th=1.0,lift=.4,cr=0,job='',g=10,smooth=False,seed=0):
    """thin sheet lying on a blanket"""
    a,b=np.meshgrid(np.linspace(u0,u1,max(3,round((u1-u0)/g))+1),np.linspace(v0,v1,max(3,round((v1-v0)/g))+1),indexing='ij'); p,n=P.S.pn(a,b); h=np.maximum.reduce([P.H(a+x,b+y) for x in(-6,0,6) for y in(-6,0,6)])+P.emb+lift
    if cr: h=h+cr*(1+noise(seed+77,22,70)(a,b))*.5
    m.add(name,shell(p,n,h+th,h),mat,job=job); return float(h.max())+th
def strap(P,axis,c,w=24,loose=None,buckle=True,a0=None,a1=None,seed=0):
    """webbing strap across a blanket with a buckle; loose = length of the tail that curls away"""
    L=P.V if axis=='v' else P.U; a0=-4 if a0 is None else a0; a1=L+4 if a1 is None else a1; t=np.linspace(a0,a1,int((a1-a0)/14)+2); u,v=(np.full(len(t),c),t) if axis=='v' else (t,np.full(len(t),c)); p,n=P.S.pn(u,v); D=np.maximum.reduce([P.H(np.clip(u+x,2,P.U-2),np.clip(v+y,2,P.V-2)) for x in(-12,0,12) for y in(-12,0,12)])+P.emb+.6; D=np.convolve(np.pad(D,2,'edge'),np.ones(5)/5,'valid'); D=np.maximum(D,8.8); sec=[(-w/2,0),(w/2,0),(w/2,1.9),(-w/2,1.9)]
    m.add('strap',rail(p+n*D[:,None],n,sec,False,.02),'cloth',job='holds the blanket down')
    for i in(1,-2): put('strap-rivet',at(p[i]+n[i]*(D[i]+1.8),n[i]))
    if buckle:
        k=int(len(t)*.42); T1=p[k+1]-p[k]; M=at(p[k]+n[k]*(D[k]+2.0),n[k],T1); put('buckle-frame',M); put('buckle-bar',M); put('buckle-tongue',M)
        if loose:
            q=t[1]-t[0]; s=np.linspace(0,1,12); T1/=np.linalg.norm(T1); g=np.random.default_rng(seed); W=p[k]+n[k]*(D[k]+3.5)+np.outer(s*loose,T1)+np.outer(6+(loose*.42)*s**2*(1.1-.5*s)+5*np.sin(s*7+g.uniform(0,3))*s,n[k]); tt=np.gradient(W,axis=0); tt/=np.linalg.norm(tt,axis=1)[:,None]; X=np.cross(n[k],T1); NN=np.cross(tt,X); m.add('loose-strap-tail',rail(W,NN,[(-w/2+1,0),(w/2-1,0),(w/2-1,1.9),(-w/2+1,1.9)],False,.02),'cloth',job='free end of the strap')
def tag(P,u,v,w=62,h=36,seed=1,roll=0): M=P.spot(u,v,P.th*.10+P.emb+1.5,roll); m.add('tag-pad',box(w+8,h+8,5,.8).translate((0,0,-2.6)),'cloth',M,'backs the plate'); m.group(dataplate(w,h,1.2,seed),M)
def patch(P,u,v,w,h,seed):
    c=[(abs(x-u)+abs(y-v),x,y) for x in np.arange(w/2+34,P.U-w/2-33,8) for y in np.arange(h/2+34,P.V-h/2-33,8) if all(abs(x-a)>w/2+20 or abs(y-b)>h/2+20 for a,b in P.flats) and all(abs(x-a)>w/2+ra+16 or abs(y-b)>h/2+rb+16 for a,b,ra,rb in P.holes)]
    if not c: return
    _,u,v=min(c); drape(P,u-w/2,u+w/2,v-h/2,v+h/2,'tape-repair','tape',.7,.2,.8,'covers a tear in the foil',10,seed=seed)
def corner_grommets(P,ins=44):
    for u in(ins,P.U-ins):
        for v in(ins,P.V-ins): put('corner-grommet',P.spot(u,v,.4))
# ================================================================ 1. chamber below the throat, far side: 110 to 190 degrees, open lane for the pipes at 150
STAND=12.; ZB=[z for z,_ in BANDS]
rows=[(-626,-962,(-803,)),(-974,-1308,(-1054,-1186)),(-1320,-1646,(-1420,-1532))]; cols=[(110,127.6),(128.3,146),(154,171.6),(172.3,190)]; CH={}
FOLD=(0,2)
for r,(z0,z1,bs) in enumerate(rows):
    zz=np.linspace(z0,z1,24); rr=outside(zz)+STAND; rm=float(rr.mean())
    for c,(a0,a1) in enumerate(cols):
        S=turned(np.stack([rr,zz],1),a0,rm); U=math.radians(a1-a0)*rm; V=S.L; k=r*4+c; vb=[float(np.interp(-b,-zz,np.linspace(0,V,24))) for b in bs]; tuf=[(U*f,v) for v in vb for f in((.435,.80) if c==3 else (.27,.73) if (r+c)%2 else (.24,.5,.76))]
        if (r,c)==FOLD: S0=S; S=folded(S,U*.40,46,158); tuf=[(U*.17,vb[0])]
        ho=[(U*.5,V*.47,30,30)] if (r,c)==(1,1) else [(U*.62,V*.80,34,22)] if (r,c)==(2,2) else [(U*.30,V*.72,24,24)] if (r,c)==(0,3) else []
        P=Panel(S,U,V,100+k*7,[15,17,13,16,18,14][k%6],2.0 if k not in(5,) else .3,[2.6,3.6,3.0,4.2][k%4],[(88,88),(96,80),(80,96)][k%3],holes=ho,tufts=tuf,cut=(U*.52,U*.80,V*.14,V*.38) if (r,c)==(1,3) else None,fine=c==3 or (r,c)==FOLD,grom=k%2==0,inner=(r,c)==FOLD); CH[r,c]=P
        for u,v in tuf: stud_at(P,u,v,STAND)
        P.tuf=tuf
def seam(A,sa,B,sb,kind=('button','button'),pitch=62): 
    L=min(A.V,B.V) if sa[0]=='u' else min(A.U,B.U); n=max(3,round((L-50)/pitch)); a=edge(A,sa,n,kind=kind[0]); b=edge(B,sb,n,kind=kind[1]); lace(a,b)
for r in range(3):
    seam(CH[r,0],'u1',CH[r,1],'u0')
    if r!=FOLD[0]: seam(CH[r,2],'u1',CH[r,3],'u0',('button','hook'))
    else: edge(CH[r,2],'u1'); edge(CH[r,3],'u0',kind='hook')
for c in range(4):
    for r in(0,1): 
        if (r,c)!=FOLD: seam(CH[r,c],'v1',CH[r+1,c],'v0',('hook','button') if c%2 else ('button','button'))
P=CH[1,0]; flap(P.S,P.U-36,P.U+42,18,P.V-14,71,26); P=CH[2,3]; flap(P.S,20,P.U-60,-40,40,72,18,'v'); P=CH[2,0]; flap(P.S,14,P.U-14,-42,38,73,0,'v')
P=CH[1,3]; a,b=np.meshgrid(np.linspace(P.U*.52+3,P.U*.80-3,11),np.linspace(0,P.V*.24,11),indexing='ij'); p,n=P.S.pn(a,np.full(a.shape,P.V*.38)); t=P.S.f(a,np.full(a.shape,P.V*.38+.5))-P.S.f(a,np.full(a.shape,P.V*.38-.5)); q=b/24; ph=np.minimum(q,2.5); ex=np.maximum(q-2.5,0)*24; wv=1.6*noise(74,22,60)(a,b)
W=p+n*(P.H(a,np.full(a.shape,P.V*.38+4))+3+24*(1-np.cos(ph))+ex*np.sin(ph)+wv)[...,None]+t*(ex*np.cos(ph)*-1+24*np.sin(ph)-30+0*ex)[...,None]*1.0; du=np.gradient(W,axis=0); dv=np.gradient(W,axis=1); nn=np.cross(du,dv); nn/=np.linalg.norm(nn,axis=-1)[...,None]; m.add('peeled-foil',shell(W,nn,0*a+.7,0*a-.7),'foil',job='outer foil cut and turned back so that the batting shows')
# neat laced free edges: a wire run back and forth between the hem and hooks on the chamber
def hem(P,side,seed=0):
    b=edge(P,side); L=P.V if side[0]=='u' else P.U; o=[]
    for t in np.linspace(34+31,L-34-31,len(b)-1):
        u,v={'u0':(-20,t),'u1':(P.U+20,t),'v0':(t,-20),'v1':(t,P.V+20)}[side]; M=P.S.at(u,v,-2.); put('anchor-eye',M); o.append(M)
    pts=[]
    for i,M in enumerate(b): 
        pts.append(M[:3,3]+M[:3,2]*4.6); 
        if i<len(o): pts.append(o[i][:3,3]+o[i][:3,2]*7)
    m.add('hem-lacing',sweep(np.array(pts),[(1.0*math.cos(q),1.0*math.sin(q)) for q in np.arange(5)*2*PI/5]),'stainless',job='draws the free edge down to the chamber')
for r in range(3): hem(CH[r,0],'u0'); hem(CH[r,3],'u1'); 
for r in range(3):
    if (r,1)!=FOLD: edge(CH[r,1],'u1')
    if (r,2)!=FOLD: edge(CH[r,2],'u0')
for c in range(4):
    if (0,c)!=FOLD: hem(CH[0,c],'v0')
    hem(CH[2,c],'v1')
strap(CH[1,0],'v',CH[1,0].U*.62,loose=130,seed=1); strap(CH[2,1],'v',CH[2,1].U*.36,loose=90,seed=2); strap(CH[2,3],'u',CH[2,3].V*.86,loose=150,seed=3); strap(CH[0,1],'u',CH[0,1].V*.24,seed=4)
tag(CH[0,0],CH[0,0].U*.5,CH[0,0].V*.22,seed=3); tag(CH[1,2],CH[1,2].U*.5,CH[1,2].V*.2,seed=4,roll=2); tag(CH[2,0],CH[2,0].U*.6,CH[2,0].V*.75,70,30,5,-3)
patch(CH[1,2],210,235,110,46,1); patch(CH[1,2],232,250,46,96,2); patch(CH[2,2],110,95,120,50,3); patch(CH[0,1],220,235,60,110,4); patch(CH[2,0],120,120,90,44,5)
# ================================================================ 2. exhaust manifold, outer face, a blanket pair in each bay between its raised joints
# the D section below repeats the exhaust module's own surface, so that the cloth lies on it
from scipy.interpolate import CubicSpline, PchipInterpolator as PCH
from scipy.ndimage import map_coordinates
_kd=np.array(sorted(MAN)+[360-q for q in sorted(MAN)[-2::-1]],float); _sp=[CubicSpline(_kd,[MAN[int(min(q,360-q))][j] for q in _kd],bc_type='periodic') for j in range(3)]
def MA(v,j): return _sp[j](np.abs((np.asarray(v,float)+180)%360-180))
def m_out(v,u,off):
    a=MA(v,0); t=np.radians(u); d2=np.where(np.sin(t)<-.05,(MA(v,1)+2296.)/np.maximum(-np.sin(t),1e-6),1e6); d=(a**-26.+d2**-26.)**(-1/26.)+off; r=MA(v,2)+d*np.cos(t); q=np.radians(v); return np.stack([r*np.cos(q),r*np.sin(q),MA(v,1)+d*np.sin(t)],-1)
JTS=[24+k*312/14 for k in range(15)]; MP=[]; MOFF=9.
for b in range(5):
    j0,j1=JTS[4+b]+2.9,JTS[5+b]-2.9; am=(j0+j1)/2; top=62. if b in(2,3) else 31.
    for h,(b0,b1) in enumerate(((j0,am-.22),(am+.22,j1))):
        if (b,h)==(4,0): continue      # the inspection port is here
        A_=float(MA((b0+b1)/2,0)); Rm=float(MA((b0+b1)/2,2))+A_*.9; V=math.radians(top+42)*(A_+MOFF)
        def fs(u,v,b0=b0,Rm=Rm,V=V,top=top): return m_out(b0+np.degrees(u/Rm),top-(top+42)*v/V,MOFF)
        def rf(p): t=np.degrees(np.arctan2(p[...,1],p[...,0])); return p-m_out(t,0*t,-MA(t,0)*.95)
        S=Surf(fs,rf); U=math.radians(b1-b0)*Rm; k=b*2+h; P=Panel(S,U,V,300+k*11,[13,15,12,14][k%4],2.0 if k%5!=3 else .3,[3,4,2.6][k%3],[(84,80),(92,88)][k%2],tufts=[(U*.3,V*.5),(U*.7,V*.5)],holes=[(U*.5,V*.76,24,16)] if k==5 else [],grom=k%3==0); MP.append(P)
        for u in(.3,.7): stud_at(P,U*u,V*.5,MOFF)
    if b<4: seam(MP[-2],'u1',MP[-1],'u0',pitch=56); edge(MP[-2],'u0')
    else: edge(MP[-1],'u0')
    edge(MP[-1],'u1',kind='hook')
for k in(0,4,8): strap(MP[k],'u',MP[k].V*.30,loose=[80,0,120][k%3],seed=k)
for k in(2,6): strap(MP[k],'v',MP[k].U*.5,loose=100,seed=k)
P=MP[5]; flap(P.S,-30,34,16,P.V-16,75,14); P=MP[1]; flap(P.S,-34,34,12,P.V-12,76,0)
tag(MP[1],MP[1].U*.6,MP[1].V*.28,seed=7); tag(MP[6],MP[6].U*.2,MP[6].V*.28,50,28,seed=8); patch(MP[5],120,110,90,46,6); patch(MP[8],170,150,60,70,7)
# ================================================================ 3. heat exchanger shell, +y half; the surface repeats the hx module's own, blankets stand clear of its stiffener bands
_Q=np.array(HX)[::-1]; _x=PCH(_Q[:,0],_Q[:,1]); _r=PCH(_Q[:,0],_Q[:,2]); _t=PCH([-1435,-1405,-1300,-1036,-861,-740,-500,-260,-68],[0,0]+[math.degrees(math.atan2(float(_x(-1300.))-float(_x(-1036.)),264))]*2+[18,17,6,0,0])
def hxS(a,q,off): t=np.radians(_t(q)); c=(_r(q)+off)*np.cos(np.radians(a)); return np.stack([_x(q)+c*np.cos(t),(_r(q)+off)*np.sin(np.radians(a)),q+c*np.sin(t)],-1)
HOFF=17.5; HP={}
SPEC={ # key: (angles, stations, cut-outs [angle, station, half width, half height]) : sensor bosses, the strut lug, a tapping
 (0,0):((16,52.5),(-168,-405),[(22.6,-286,27,48)]),(0,1):((53.5,89.5),(-168,-405),[(70,-243,25,38)]),(1,0):((16,52.5),(-417,-625),[]),(1,1):((53.5,89.5),(-417,-625),[]),(2,0):((26,68),(-637,-935),[(48,-692,27,27)]),(2,1):((69,100),(-637,-935),[]),
 (0,2):((102.5,130.5),(-168,-405),[]),(0,3):((131.5,160),(-168,-405),[(140,-248,24,30),(152,-335,24,26)]),(1,2):((102.5,130.5),(-417,-660),[(118,-600,38,34)]),(1,3):((131.5,160),(-417,-660),[]),(2,2):((102.5,130.5),(-672,-935),[])}
for k,((r,c),((a0,a1),(z0,z1),ho)) in enumerate(SPEC.items()):
    rm=float(_r((z0+z1)/2))+HOFF
    def f(u,v,a0=a0,rm=rm,z0=z0): return hxS(a0+np.degrees(np.asarray(u,float)/rm),z0-np.asarray(v,float),HOFF)
    def rf(p): return np.stack([p[...,0]-_x(np.clip(p[...,2],-1435,-69)),p[...,1],0*p[...,2]],-1)
    S=Surf(f,rf); U=math.radians(a1-a0)*rm; V=float(z0-z1); H_=[(math.radians(a-a0)*rm,z0-q,x,y) for a,q,x,y in ho]; tuf=[(u,v) for u,v in((U*.25,V*.55),(U*.75,V*.55)) if all(np.hypot((u-a)/(x+40),(v-b)/(y+40))>1 for a,b,x,y in H_)]
    P=Panel(S,U,V,600+k*13,[14,16,13,17,15][k%5],2.0 if k!=6 else .3,[3,2.6,3.8][k%3],[(90,84),(80,92)][k%2],tufts=tuf,holes=H_,grom=k%3==1); HP[r,c]=P
    for u,v in tuf: stud_at(P,u,v,HOFF)
for r in range(3):
    seam(HP[r,0],'u1',HP[r,1],'u0',('button','hook') if r%2 else ('button','button'),pitch=58)
    if r<2: seam(HP[r,2],'u1',HP[r,3],'u0',pitch=58)
for c in(0,1,2,3): seam(HP[0,c],'v1',HP[1,c],'v0',pitch=66)
for c in(2,): seam(HP[1,c],'v1',HP[2,c],'v0',('hook','button'),pitch=66)
for c in(0,1): edge(HP[1,c],'v1'); edge(HP[2,c],'v0')
P=HP[2,0]; flap(P.S,8,P.U-6,-44,34,78,0,'v'); P=HP[2,1]; flap(P.S,8,P.U-30,-44,34,79,16,'v')
for c in range(4): hem(HP[0,c],'v0'); hem(HP[2 if c<3 else 1,c],'v1')
for r in range(3): hem(HP[r,3 if r<2 else 2],'u1'); edge(HP[r,1],'u1',kind='hook'); edge(HP[r,2],'u0'); hem(HP[r,0],'u0')
strap(HP[0,2],'v',HP[0,2].U*.5,loose=90,seed=61); strap(HP[1,1],'v',HP[1,1].U*.5,loose=140,seed=62); strap(HP[2,0],'u',HP[2,0].V*.62,loose=0,seed=63); strap(HP[2,2],'u',HP[2,2].V*.4,loose=110,seed=64); strap(HP[1,3],'v',HP[1,3].U*.35,loose=120,seed=65)
tag(HP[0,1],HP[0,1].U*.5,HP[0,1].V*.72,seed=11); tag(HP[2,2],HP[2,2].U*.5,HP[2,2].V*.22,58,30,12,3); patch(HP[1,0],130,120,96,42,9); patch(HP[0,3],150,160,50,90,10); patch(HP[2,1],110,190,90,40,11)
# ================================================================ 4. back of the turbine casing
TZ=(262,-28); TP=[]
for c,(a0,a1) in enumerate(((60,96),(97,133),(147,175))):
    TZ=(262 if c!=1 else 126,-28); S=turned([(575,TZ[0]),(575,(TZ[0]+TZ[1])/2),(575,TZ[1])],a0,575,[PX]*3); U=math.radians(a1-a0)*575; V=S.L; P=Panel(S,U,V,800+c*17,[16,14,17][c],2.0,[2.8,3.6,3.0][c],[(88,90),(80,80)][c%2],tufts=[(U*.25,TZ[0]-(10 if c==1 else 108)),(U*.75,TZ[0]-(10 if c==1 else 108))]); TP.append(P)
    for u in(.25,.75): stud_at(P,U*u,TZ[0]-(10 if c==1 else 108),19 if c==1 else 35.6)
edge(TP[0],'u1'); edge(TP[2],'u0',kind='hook'); edge(TP[1],'u0'); edge(TP[1],'u1'); hem(TP[0],'u0'); hem(TP[2],'u1'); [edge(P,s) for P in TP for s in('v0','v1')]; strap(TP[0],'u',TP[0].V*.2,loose=110,seed=31); strap(TP[2],'u',TP[2].V*.8,loose=0,seed=32); tag(TP[2],TP[2].U*.5,TP[2].V*.25,seed=14); patch(TP[0],200,200,80,44,13)
# ================================================================ 5. plain crinkled foil round the last inches of chamber above the exhaust manifold, all the way round
def ring_low(d):
    a,zc,rc=man(d); z=np.linspace(-1500,-2085,240); g=np.hypot(tubes_out(z)+24-rc,z-zc)-a; ok=np.where(g<20)[0]; return float(z[ok[0]]) if len(ok) else -2085.
LOW=np.array([ring_low(d) for d in range(0,361,3)])
def ringf(u,v):                                                              # u in degrees*10, v down 0..100
    d=(u/10)%360; lo=np.interp(d,np.arange(0,361,3),LOW); z=lo+97-v; r=tubes_out(z)+16; t=np.radians(d); return np.stack([r*np.cos(t),r*np.sin(t),z],-1)
for k in range(12):
    a0,a1=k*30+.0,k*30+30.6; w=np.linspace(a0*10,a1*10,60); u,v=np.meshgrid(w,np.linspace(0,88,8),indexing='ij'); p=ringf(u,v); a=ringf(u+1,v)-ringf(u-1,v); b=ringf(u,v+.5)-ringf(u,v-.5); n=np.cross(a,b); n/=np.linalg.norm(n,axis=-1)[...,None]; n*=np.sign((n*p*[1,1,0]).sum(-1))[...,None]; c=noise(900+k,60,120,8); x=u*2.38; h=1+8*np.clip(1.05-1.25*np.abs(c(x,v)),0,1)+(1.4 if k%2 else 0)
    fr_=shell(p,n,h+1.2,h); HK=[]
    for g_ in [35.1429+22.2857*j for j in range(14)]+[0.]:
        for v_ in(g_-5.2,g_+5.2):
            w_=abs((v_+180)%360-180)
            if g_ and abs((v_-(a0+a1)/2+180)%360-180)<20: zt=man(w_)[1]+man(w_)[0]-2; bz=min(z for z,_ in BANDS if z>zt+48); HK.append(R('z',v_)@T(float(tubes_out(bz))+20,0,bz)@at((0,0,0),(1,0,0),(0,0,1)))
    if HK: fr_=fr_-union([move(box(46,90,90,6),q) for q in HK])
    m.add('crinkled-foil-ring',fr_,'foil',job='closes the gap above the exhaust manifold')
    for q in(8,80):
        i=np.linspace(a0*10+1,a1*10-8,80); pp=ringf(i,np.full(80,float(q))); nn=np.stack([np.cos(np.radians(i/10)),np.sin(np.radians(i/10)),0*i+.25],1); nn/=np.linalg.norm(nn,axis=1)[:,None]; hh=1+8*np.clip(1.05-1.25*np.abs(c(i*2.38,np.full(80,q))),0,1)+3.0; m.add('foil-ring-band',rail(pp+nn*hh[:,None],nn,[(-5,0),(5,0),(5,1.2),(-5,1.2)],False),'stainless',job='clamps the foil to the chamber')
        for j in range(3,80,12): put('band-rivet',at(pp[j]+nn[j]*(hh[j]+1.2),nn[j]))
# ================================================================ 6. lagging on the ducts and the small line
def wrap(p0,d,L,Rr,seed,up=(0,0,1),th=13,gap=6,q=(100,76),emb=2.0,halves=2,start=0):
    """split sleeve round a straight pipe: blankets laced along the split"""
    F=at(p0,d,up); o=[]
    for h in range(halves):
        a0=start+h*360/halves; r=Rr+2
        def f(u,v,a0=a0,r=r): t=np.radians(a0)+u/r; q=np.stack([r*np.cos(t),r*np.sin(t),np.asarray(v,float)],-1); return q@F[:3,:3].T+F[:3,3]
        def rf(p): w=p-F[:3,3]; return w-(w@F[:3,2])[...,None]*F[:3,2]
        P=Panel(Surf(f,rf),2*PI*r/halves-gap,L,seed+h*5,th,emb,2.4,q); o.append(P)
    for h in range(halves): seam(o[h],'u1',o[(h+1)%halves],'u0',pitch=54)
    return o
for p0,p1,f0,f1 in (((678,331,44),(991,511,304),.12,.40),((413,585,33),(942,616,332),.36,.72)):      # two lower support struts of the turbopump, +y side
    p0,p1=np.array(p0,float),np.array(p1,float); L=np.linalg.norm(p1-p0); W=wrap(p0+(p1-p0)*f0,p1-p0,L*(f1-f0),45,1200+int(p0[0]),up=(0,0,1),th=12,gap=7,q=(96,72),halves=1,start=200); strap(W[0],'u',40,w=20,buckle=True); strap(W[0],'u',W[0].V-40,w=20,buckle=True)
def lag(p0,p1,r,seed,th=6):
    """small line: felt, spiral foil, tied ends"""
    p0,p1=np.array(p0,float),np.array(p1,float); L=np.linalg.norm(p1-p0); F=at(p0,p1-p0); n=int(L/9); mm=16; z=np.linspace(0,L,n+1); g=noise(seed,24,80); t=np.arange(mm)*2*PI/mm; W=[]; e=np.clip(np.minimum(z,L-z)/22,0,1)**.5
    o=[]; i=[]
    for k in range(n+1): h=r+.4+(th*(.35+.65*e[k]))+1.3*g(t*30,z[k])*e[k]+1.4*(((z[k]/36)-t/(2*PI))%1)*e[k]; o.append(np.stack([h*np.cos(t),h*np.sin(t),np.full(mm,z[k])],1))
    m.add('lagging-foil-wrap',loft(o)-cyl(r+th*.35-1.0,L+2,seg=16,z=-1),'foil',F,'spiral foil round a small line'); m.add('lagging-felt',ring(r+th*.35-1.1,r+.1,.5,L-.5,18),'cloth',F,'batting under the foil')
    for q in(10,L-10): m.add('lagging-tie',torus(r+th*.9,1.2,18,6),'stainless',F@T(0,0,q),'wire tie')
    for q in np.arange(60,L-40,70): m.add('lagging-tape',ring(r+th+3.4,r+th+1.2,-9,9,20),'tape',F@T(0,0,q),'tape turn')
q=np.array(GG_LOX_LINE); 
for a,b in(((q[3],q[4],.373),(q[3],q[4],.605)),): lag(a[0]+(a[1]-a[0])*a[2],b[0]+(b[1]-b[0])*b[2],R_GG_LOX,int(a[2]*100))
# ---------------------------------------------------------------- hardware shapes
SH={'lacing-button':(rev([(0,0),(6.4,0),(6.4,1.2),(3.2,2.0),(3.0,7.6),(6.6,8.6),(6.8,9.8),(4.5,11.2),(0,11.6)],14),'stainless','lacing post'),
 'button-washer':(ring(9.0,6.45,-.2,1.1,16),'aluminium','spreads the load of the post on the foil'),
 'lacing-hook':(union(box(18,10,1.6,.4).translate((0,0,.8)),sweep(bend([(-3,0,1.2),(-3,0,9),(7,0,9.6),(9,0,6.4)],3,20),[(1.5*math.cos(t),2.6*math.sin(t)) for t in np.arange(8)*PI/4])),'stainless','open hook for the lacing wire'),
 'hook-rivet':(ball(2.2,8).scale((1,1,.6)).translate((5.5,0,1.7)),'aluminium','fixes the hook'),
 'retaining-washer':(rev([(3.0,0),(17,-1.2),(18.5,-1.6),(19,-.6),(17,.6),(8,2.2),(3.0,2.2)],24),'stainless','dished washer that keeps the blanket on its stud'),
 'snap-cap':(rev([(0,0),(8,0),(8.6,1),(8.2,3.6),(5.5,5.4),(0,5.8)],16),'stainless','locks the washer'),
 'anchor-eye':(union(cyl(6,2,seg=12,z=-9),cyl(2.2,12,seg=8,z=-8),move(torus(4.2,1.3,12,6),at((0,0,7.4),(1,0,0)))),'stainless','eye on the chamber for the hem wire'),
 'band-rivet':(ball(2.6,8).scale((1,1,.6)),'bolt','band fixing'),
 'flap-post':(rev([(0,0),(6,0),(6,1.4),(3,2.2),(3,10),(0,10)],10),'stainless','post that carries a flap'),'strap-rivet':(rev([(0,0),(5.5,0),(5.5,.8),(3.6,1),(2.6,2.2),(0,2.6)],12),'bronze','holds the strap end'),
 'corner-grommet':(ring(9,4.5,-1,1.4,16),'bronze','lined hole'),
 'buckle-frame':(extr(slab(44,34,6),3.2)-extr(slab(33,26.5,3),9,z=-2),'steel','strap buckle'),'buckle-bar':(move(cyl(1.7,33,seg=8,z=-16.5),at((-3,0,2.4),(0,1,0))),'steel','centre bar of the buckle'),'buckle-tongue':(sweep(np.array([(-3,0,4.6),(8,0,5.4),(19,0,4.4)]),[(1.4*math.cos(t),1.8*math.sin(t)) for t in np.arange(6)*PI/3]),'steel','tongue of the buckle')}
for P in list(CH.values())[::2]+MP[::3]+list(HP.values())[1::3]: corner_grommets(P)
for k,A in PL.items():
    if isinstance(k,tuple): _,st,h=k; m.add('standoff-stud',union(rev([(0,-st),(13,-st),(13,-st+1.5),(6,-st+3.5),(5.5,-1),(9,-.6),(9,0),(2.9,0),(2.9,h+6),(0,h+6)],12)),'stainless',A,'carries the blanket clear of the hot metal')
    else: m.add(k,SH[k][0],SH[k][1],A,SH[k][2])
m.save()
