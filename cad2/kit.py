"""Shared kit for the dense F-1. Every part is a closed solid (manifold3d). Units mm, z up the engine to the gimbal, throat at z=0, turbopump at +x.
    from kit import *; m=Mod('gasgen'); m.add('combustor-shell',solid,'cast',job='holds the hot gas'); m.add('flange-bolt',bolt(10,30),'bolt',at=around(18,117,z)); m.save()
A part = one shape, one material, many placements (4x4). Build once, place often. Placements are what we count as pieces."""
import numpy as np, math, json, os, sys, functools
from manifold3d import Manifold, CrossSection, Mesh
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'out'); I=25.4; PI=math.pi; V=lambda *a: np.array(a,float)
os.makedirs(OUT,exist_ok=True)
MATS=('cast',      # rough cast aluminium skin, pump and valve bodies
 'machined',       # turned or milled faces, flanges, bright
 'ground',         # ground/polished shafts, seats, balls
 'steel',          # plain structural steel, outriggers, gimbal
 'bolt',           # fasteners, slightly dark steel
 'tube_inconel',   # chamber tubes, straw and brown brazed
 'braze',          # braze fillets, weld beads
 'hot',            # Hastelloy hot-gas shells: heat-tinted, straw to blue to brown
 'shingle',        # nozzle-extension sheet
 'copper','bronze','stainless','aluminium',   # small tubes: stainless; sheet and brackets: aluminium
 'painted_grey','painted_white','red',        # housings; panels; protective covers and tags
 'rubber','teflon','braid',                   # cushions and seals; white seals; woven steel hose
 'cable','cable_tan','tape',                  # wire jackets black, tan; lacing tape and ties
 'connector',      # olive anodised plugs
 'foil','cloth',   # insulation: crinkled foil face, woven edge binding
 'plate',          # data plates, engraved aluminium
 'boot',           # moulded red-orange rubber elbow boots on cable ends, red loom clips
 'painted_blue',   # blue-grey paint: interface panel, brackets
 'black_steel',    # near-black coated steel with bright cut edges: the gimbal
 'silver_paint',   # outriggers
 'pump_cast',      # pump casings: cast, darker and bluer than the valves
 'white_wrap',     # white tape or cloth wound on a duct
 'stencil',        # flat black paint lettering
 'structural','galvanised','corrugated','fire_red','yellow_paint','deck','lamp','rope',   # the test stand only
 'glass','ceramic','gold')
# ---------------------------------------------------------------- placements (4x4)
def T(x=0,y=0,z=0): M=np.eye(4); M[:3,3]=x,y,z; return M
def R(axis,deg):
    a=np.array({'x':(1,0,0),'y':(0,1,0),'z':(0,0,1)}.get(axis,axis) if isinstance(axis,str) else axis,float); a/=np.linalg.norm(a); t=math.radians(deg); K=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]]); M=np.eye(4); M[:3,:3]=np.eye(3)+math.sin(t)*K+(1-math.cos(t))*K@K; return M
def at(p,d=(0,0,1),up=None,roll=0):
    """placement that puts a part's origin at p and its +z along d (up = where its +x should lean)"""
    d=np.array(d,float); d/=np.linalg.norm(d); u=np.array(up if up is not None else ((1,0,0) if abs(d[0])<.9 else (0,1,0)),float); x=u-d*(u@d); n=np.linalg.norm(x)
    if n<1e-6: u=np.array((0,1,0) if abs(d[1])<.9 else (0,0,1),float); x=u-d*(u@d); n=np.linalg.norm(x)
    x/=n; M=np.eye(4); M[:3,0]=x; M[:3,1]=np.cross(d,x); M[:3,2]=d; M[:3,3]=p; return M@R('z',roll) if roll else M
def around(n,r,z=0,start=0,centre=(0,0),frame=None,radial=False,span=360):
    """n placements on a circle of radius r; radial=True points each part's +z outward (its +x up). frame = a 4x4 the circle lives in"""
    o=[]
    for k in range(n):
        t=math.radians(start+span*k/(n if span==360 else max(1,n-1))); c,s=math.cos(t),math.sin(t); p=(centre[0]+r*c,centre[1]+r*s,z)
        M=at(p,(c,s,0),(0,0,1)) if radial else T(*p)@R('z',math.degrees(t)); o.append(frame@M if frame is not None else M)
    return o
def grid(nx,ny,dx,dy,frame=None): return [(frame if frame is not None else np.eye(4))@T((i-(nx-1)/2)*dx,(j-(ny-1)/2)*dy,0) for i in range(nx) for j in range(ny)]
def move(s,M): return s.transform(np.asarray(M,float)[:3,:4])
def union(*a): L=[x for q in a for x in (q if isinstance(q,(list,tuple)) else [q])]; return functools.reduce(lambda p,q:p+q,L) if len(L)<3 else Manifold.batch_boolean(L,_ADD)
from manifold3d import OpType; _ADD=OpType.Add
# ---------------------------------------------------------------- solids. seg = facets round a circle; keep it low on small parts (8 to 16)
def segs(r): return int(np.clip(round(6+2.2*math.sqrt(max(r,.1))),8,96))
def cyl(r,h,r2=None,seg=0,z=0): return Manifold.cylinder(h,r,r if r2 is None else r2,seg or segs(max(r,r2 or 0))).translate((0,0,z))
def ring(ro,ri,z0,z1,seg=0): return rev([(ri,z0),(ro,z0),(ro,z1),(ri,z1)],seg)
def rev(pts,seg=0,deg=360):
    """revolve a closed (r,z) outline about z, any winding"""
    P=np.array(pts,float); a=np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1]); P=P if a>0 else P[::-1]; return CrossSection([P]).revolve(seg or segs(P[:,0].max()),deg)
def extr(pts,h,holes=(),twist=0,z=0,div=0,top=1.0):
    P=np.array(pts,float); a=np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1]); c=CrossSection([P if a>0 else P[::-1]])
    for x,y,r in holes: c=c-CrossSection.circle(r,segs(r)).translate((x,y))
    return c.extrude(h,div,twist,(top,top)).translate((0,0,z))
def box(x,y,z,c=0,base=False):
    """block centred at the origin (base=True: sits on z=0) with every edge cut by c"""
    h=np.array([x,y,z])/2; b=min(c,h.min()*.45)
    if b<=0: s=Manifold.cube((x,y,z),True)
    else: s=Manifold.hull_points(np.array([[sx*(h[0]-(k!=0)*b),sy*(h[1]-(k!=1)*b),sz*(h[2]-(k!=2)*b)] for sx in(-1,1) for sy in(-1,1) for sz in(-1,1) for k in range(3)]))
    return s.translate((0,0,z/2)) if base else s
def poly(n,r,start=0): return [(r*math.cos(2*PI*k/n+math.radians(start)),r*math.sin(2*PI*k/n+math.radians(start))) for k in range(n)]
def slab(w,h,r,n=5): # rounded rectangle outline
    return [(sx*(w/2-r)+r*math.cos(t),sy*(h/2-r)+r*math.sin(t)) for sx,sy,a in((1,1,0),(-1,1,90),(-1,-1,180),(1,-1,270)) for t in np.radians(np.linspace(a,a+90,n))]
def ball(r,seg=0): return Manifold.sphere(r,seg or segs(r))
def torus(Rr,r,seg=0,m=0): m=m or max(8,segs(r)//2*2); return rev([(Rr+r*math.cos(2*PI*k/m),r*math.sin(2*PI*k/m)) for k in range(m)],seg)
def torus_xy(Rr,r): return torus(Rr,r)
def solid(Vv,F): return Manifold(Mesh(vert_properties=np.asarray(Vv,np.float32),tri_verts=np.asarray(F,np.uint32)))
# ---------------------------------------------------------------- paths
def bend(pts,r,step=12,closed=False):
    """polyline with every corner rounded to radius r (shrunk where a leg is short): the centre line of a bent tube. step = degrees per facet"""
    P=[np.array(p,float) for p in pts]; o=[P[0]]; n=len(P)
    for i in range(1,n-1):
        a,b,c=P[i-1],P[i],P[i+1]; u,v=a-b,c-b; lu,lv=np.linalg.norm(u),np.linalg.norm(v)
        if lu<1e-6 or lv<1e-6: continue
        u/=lu; v/=lv; ang=math.acos(np.clip(u@v,-1,1)); t=PI-ang
        if t<.03: o.append(b); continue
        d=min(r*math.tan(t/2),lu*(.49 if i>1 else .98),lv*(.49 if i<n-2 else .98)); q=d/math.tan(t/2); w=(u+v)/np.linalg.norm(u+v); c0=b+w*q/math.cos(t/2); s=b+u*d-c0; e=b+v*d-c0; k=max(2,int(math.degrees(t)/step)+1)
        for j in range(k+1): f=j/k; o.append(c0+(math.sin((1-f)*t)*s+math.sin(f*t)*e)/math.sin(t))
    o.append(P[-1]); q=[o[0]]
    for x in o[1:]:
        if np.linalg.norm(x-q[-1])>1e-3: q.append(x)
    return np.array(q)
def frames(P,up=None,closed=False):
    P=np.asarray(P,float); t=np.gradient(P,axis=0) if not closed else np.roll(P,-1,0)-np.roll(P,1,0); d=np.diff(P,axis=0)
    if not closed: d/=np.linalg.norm(d,axis=1)[:,None]; t=np.vstack([d[:1],d[1:]+d[:-1],d[-1:]])
    t/=np.linalg.norm(t,axis=1)[:,None]; x=at((0,0,0),t[0],up)[:3,0]; X=[x]
    for k in range(1,len(P)): v=np.cross(t[k-1],t[k]); c=t[k-1]@t[k]; x=X[-1]; x=x+np.cross(v,x)+np.cross(v,np.cross(v,x))/(1+c) if c>-.999 else x; x=x-t[k]*(x@t[k]); X.append(x/np.linalg.norm(x))
    X=np.array(X); return P,t,X,np.cross(t,X)
def sweep(P,sec,scale=None,closed=False,up=None,twist=0):
    """solid swept along the points P. sec = radius, or an (m,2) closed outline. scale = one factor per point"""
    P,t,X,Y=frames(P,up,closed); n=len(P)
    if np.isscalar(sec): m=max(6,min(32,segs(sec)//2*2)); sec=np.array([(sec*math.cos(2*PI*k/m),sec*math.sin(2*PI*k/m)) for k in range(m)])
    sec=np.array(sec,float); a=np.sum(sec[:,0]*np.roll(sec[:,1],-1)-np.roll(sec[:,0],-1)*sec[:,1]); sec=sec if a>0 else sec[::-1]; m=len(sec); sc=np.ones(n) if scale is None else np.asarray(scale,float)
    if closed: x0=X[0]; v=frames(np.vstack([P,P[:1]]),up)[2][-1]; g=math.atan2(np.cross(x0,v)@t[0],x0@v); tw=-g*np.arange(n)/n
    else: tw=np.zeros(n)
    tw=tw+np.radians(twist)*np.arange(n)/max(1,n-1); c,s=np.cos(tw)[:,None],np.sin(tw)[:,None]; X,Y=X*c+Y*s,Y*c-X*s
    W=(P[:,None]+sc[:,None,None]*(sec[None,:,:1]*X[:,None]+sec[None,:,1:]*Y[:,None])).reshape(-1,3); F=[]; N=n if closed else n-1
    i=np.arange(N)[:,None]*m; j=((np.arange(N)+1)%n)[:,None]*m; k=np.arange(m)[None]; l=(k+1)%m; F=np.concatenate([np.stack([i+k,i+l,j+l],-1).reshape(-1,3),np.stack([i+k,j+l,j+k],-1).reshape(-1,3)])
    if not closed:
        cap=_caps(sec); F=np.vstack([F,cap[:,::-1],cap+(n-1)*m])
    return solid(W,F)
def _caps(sec):
    M=CrossSection([sec]).extrude(1).to_mesh(); v=M.vert_properties[:,:3]; f=M.tri_verts; top=f[np.all(v[f][:,:,2]>.5,axis=1)]
    from scipy.spatial import cKDTree
    ix=cKDTree(sec).query(v[:,:2])[1]; return ix[top].astype(int)
def pipe(pts,ro,ri=0,r=0,step=12):
    """bent tube: pts through its corners, ro outside radius, ri bore (0 = solid, fine under 12 mm), r bend radius (default 3 ro)"""
    P=bend(pts,r or 3*ro,step); s=sweep(P,ro)
    if ri>0:
        Q=P.copy(); a=Q[0]-Q[1]; b=Q[-1]-Q[-2]; Q[0]=Q[0]+a/np.linalg.norm(a); Q[-1]=Q[-1]+b/np.linalg.norm(b); s=s-sweep(Q,ri)
    return s
def loft(secs,seg=0):
    """solid through sections given as (m,3) rings of equal length, in order; ends must be flat"""
    S=[np.asarray(s,float) for s in secs]; m=len(S[0]); n=len(S); W=np.vstack(S+[S[0].mean(0)[None],S[-1].mean(0)[None]]); F=[]
    for i in range(n-1):
        for k in range(m): l=(k+1)%m; F+=[(i*m+k,i*m+l,(i+1)*m+l),(i*m+k,(i+1)*m+l,(i+1)*m+k)]
    F+=[(n*m,l,k) for k in range(m) for l in [(k+1)%m]]+[(n*m+1,(n-1)*m+k,(n-1)*m+l) for k in range(m) for l in [(k+1)%m]]; s=solid(W,F); return s if s.volume()>0 else solid(W,np.array(F)[:,::-1])
def arc(Rr,a0,a1,z=0,n=0,centre=(0,0)): t=np.radians(np.linspace(a0,a1,n or max(3,int(abs(a1-a0)/6)+1))); return np.stack([centre[0]+Rr*np.cos(t),centre[1]+Rr*np.sin(t),np.full(len(t),float(z))],1)
def along(P,s0,s1=None,n=1):
    """placements along a path at distances s0..s1 (mm): +z runs along the path"""
    P,t,X,Y=frames(P); L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); o=[]
    for s in ([s0] if s1 is None else np.linspace(s0,s1,n)): k=min(max(np.searchsorted(L,s)-1,0),len(P)-2); f=(s-L[k])/max(L[k+1]-L[k],1e-9); o.append(at(P[k]+(P[k+1]-P[k])*f,P[k+1]-P[k],X[k]))
    return o
def length(P): return float(np.linalg.norm(np.diff(np.asarray(P,float),axis=0),axis=1).sum())
# ---------------------------------------------------------------- hardware. Origin at the seat, +z out of the joint. d = thread size in mm
def bolt(d,grip,head='hex',seg=12):
    """head above z=0, shank below. head: hex, 12 (twelve point), cap (socket), pan"""
    a=d*.88
    if head=='hex': h=extr(poly(6,a*1.03),d*.62)^cyl(a*1.03,d*.62,a*.80,24)+cyl(a*.98,d*.1,seg=16); h=(extr(poly(6,a*1.03),d*.62,z=d*.08)^rev([(0,0),(a*1.1,0),(a*1.1,d*.52),(a*.84,d*.70),(0,d*.70)],24))+cyl(a*1.0,d*.1,seg=16)
    elif head=='12': h=extr(poly(6,d*.76),d*.8,z=d*.25)+extr(poly(6,d*.76,30),d*.8,z=d*.25)+cyl(d*1.0,d*.27,seg=16); h=h-cyl(d*.35,d,seg=10,z=d*.75)
    elif head=='cap': h=cyl(d*.75,d*.95,seg=16)-extr(poly(6,d*.46),d,z=d*.45)
    else: h=cyl(d*.95,d*.55,d*.55,16)-box(d*2.2,d*.22,d*.4).translate((0,0,d*.55))
    return h+cyl(d/2,grip+d*.02,seg=seg,z=-grip)
def nut(d): return (extr(poly(6,d*.92),d*.8)^rev([(0,0),(d,0),(d,d*.62),(d*.78,d*.8),(0,d*.8)],24))+cyl(d*.5,d*1.05,seg=10)+cyl(d*.95,d*.1,seg=16)
def washer(d,t=0): t=t or d*.14; return ring(d*1.05,d*.53,0,t,18)
def stud(d,L): return cyl(d/2,L,seg=10)-ring(d,d*.46,L-d*.9,L-d*.75,10)
def flange(ro,ri,t,n,rb,dh,c=1.5,scallop=0):
    """flange with n holes on radius rb, soft edges; scallop>0 trims the rim between the bolts by that much. Sits on z=0..t"""
    f=rev([(ri,0),(ro-c,0),(ro,c),(ro,t-c),(ro-c,t),(ri+c*.6,t),(ri,t-c*.6)],max(48,n*4)); H=[cyl(dh/2,t+4,seg=12,z=-2).translate((rb*math.cos(a),rb*math.sin(a),0)) for a in [2*PI*k/n for k in range(n)]]
    if scallop: q=PI*ro/n*.62; H+=[cyl(q,t+4,seg=20,z=-2).translate(((ro+q-scallop)*math.cos(a),(ro+q-scallop)*math.sin(a),0)) for a in [2*PI*(k+.5)/n for k in range(n)]]
    return f-Manifold.batch_boolean(H,_ADD)
def gasket(ro,ri,t=2): return ring(ro,ri,0,t)
def bead(P,r,closed=False,pitch=0):
    """weld bead laid along a path: a small round with the ripples of the pool"""
    P=np.asarray(P,float); pitch=pitch or r*1.1; Q=np.vstack([P,P[:1]]) if closed else P; L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]); n=int(np.clip(L[-1]/pitch*2,8,900)); s=np.linspace(0,L[-1],n+1)[:n if closed else n+1]; W=np.stack([np.interp(s,L,Q[:,k]) for k in range(3)],1)
    m=[(r*math.cos(a),r*.7*math.sin(a)) for a in np.arange(6)*PI/3]; return sweep(W,m,1+.10*(-1.)**np.arange(len(W)),closed and len(W)%2==0 or closed)
def pclamp(r,w=0,ear=0,d=6):
    """loop clamp round a tube of radius r (tube along z through the origin): band with two ears on +x, rubber cushion, screw. Returns [(name,solid,material)]"""
    w=w or max(8,r*.8); t=max(1.0,r*.07); c=max(1.5,r*.14); e=ear or d*3.0; ro=r+c+t; g=t+.4
    band=ring(ro,r+c,-w/2,w/2)-box(ro*2,2*g-2*t+.01,w*2).translate((ro,0,0)); lug=lambda s: extr([(ro*.72,s*(g-t)),(ro+e-w*.3,s*(g-t)),(ro+e,s*(g-t+0)),(ro+e,s*g),(ro*.72,s*g)],w,z=-w/2)
    band=band+lug(1)+lug(-1); band=band-move(cyl(d/2+.2,40,seg=12,z=-20),at((ro+e*.55,0,0),(0,1,0)))
    return [('clamp-band',band,'stainless'),('clamp-cushion',ring(r+c,r+.05,-w/2-1,w/2+1),'rubber'),('clamp-screw',move(bolt(d,2*g+d*1.1),at((ro+e*.55,g+.05,0),(0,1,0))),'bolt'),('clamp-nut',move(nut(d),at((ro+e*.55,-g-.05,0),(0,-1,0))),'bolt')]
def comb(rs,pitch,w=14,h=0,d=6):
    """split block that holds parallel tubes (radii rs, spaced pitch along x, tubes along z). Returns parts like pclamp"""
    n=len(rs); h=h or max(rs)*2+10; W=(n-1)*pitch+2*max(rs)+4*d+8; xs=[(k-(n-1)/2)*pitch for k in range(n)]; b=box(W,h,w,1.2); H=[cyl(r+.05,w*2,z=-w,seg=16).translate((x,0,0)) for x,r in zip(xs,rs)]; q=[at((s*(W/2-d*1.2),0,0),(0,1,0)) for s in(-1,1)]
    b=b-Manifold.batch_boolean(H+[move(cyl(d/2+.1,h*2,seg=10,z=-h),M) for M in q],_ADD); up=b.trim_by_plane((0,1,0),.25); lo=b.trim_by_plane((0,-1,0),.25)
    return [('block-upper',up,'aluminium'),('block-lower',lo,'aluminium')]+[('block-screw',move(bolt(d,h+d),T(0,h/2,0)@M),'bolt') for M in q]+[('block-nut',move(nut(d),at((s*(W/2-d*1.2),-h/2,0),(0,-1,0))),'bolt') for s in(-1,1)]
def bnut(r):
    """flared-tube fitting for a tube of radius r: sleeve, coupling nut, union hex. Along +z, tube enters at z<0"""
    a=r*1.75; return [('fitting-sleeve',ring(r*1.25,r,-r*1.6,0,16),'stainless'),('fitting-nut',(extr(poly(6,a*1.12),r*2.0)^rev([(0,0),(a,0),(a*1.13,r*.25),(a*1.13,r*1.75),(a,r*2),(0,r*2)],24))-cyl(r*1.02,r*9,seg=16,z=-r*4),'stainless'),('fitting-union',extr(poly(6,a),r*.9,z=r*2.02)-cyl(r*.7,r*9,seg=12,z=-r*4),'aluminium')]
def hose(pts,r,rb=0,ends=True):
    """flexible line in woven steel: rounded path, fine helical rope texture, crimped collars at both ends"""
    P=bend(pts,rb or 6*r,8); L=length(P); n=int(np.clip(L/(r*.45),12,500)); s=np.linspace(0,L,n); c=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); Q=np.stack([np.interp(s,c,P[:,k]) for k in range(3)],1); m=16
    sec=[(r*(1+.035*(-1)**k)*math.cos(2*PI*k/m),r*(1+.035*(-1)**k)*math.sin(2*PI*k/m)) for k in range(m)]; o=[('hose-braid',sweep(Q,sec,twist=L/(r*7)*360),'braid')]
    if ends: col=ring(r*1.28,r*1.05,0,r*2.4,20)+ring(r*1.36,r*1.05,r*.5,r*.8,20)+ring(r*1.36,r*1.05,r*1.5,r*1.8,20); o+=[('hose-collar',move(col,M),'stainless') for M in (at(Q[0],Q[1]-Q[0]),at(Q[-1],Q[-2]-Q[-1]))]
    return o
def plug(r,L=0):
    """round electrical connector, cable leaves along +z, face on z=0: coupling ring with knurls, shell, backshell with saddle clamp"""
    L=L or r*3.2; k=extr([(r*(1.16+.05*(-1)**i)*math.cos(2*PI*i/40),r*(1.16+.05*(-1)**i)*math.sin(2*PI*i/40)) for i in range(40)],L*.30); b=rev([(0,0),(r,0),(r,L*.42),(r*.86,L*.46),(r*.86,L*.62),(r*.62,L*.72),(r*.62,L),(0,L)],24); s=box(r*1.5,r*.5,L*.16,.6)
    return [('plug-ring',k-cyl(r*1.0+.02,L,seg=24,z=-1),'connector'),('plug-shell',b,'connector'),('plug-saddle',union(s.translate((0,r*.66,L*.90)),s.translate((0,-r*.66,L*.90))),'connector')]+[('plug-screw',move(bolt(max(2,r*.16),r*1.5,'pan',8),at((x*r*.55,r*.92,L*.90),(0,1,0))),'bolt') for x in(-1,1)]
def loom(pts,n,r,rb=0,tie=60,mats=('cable','cable','cable_tan'),seed=1):
    """bundle of n wires of radius r along a path, slowly twisted, tied every `tie` mm. Returns parts"""
    P=bend(pts,rb or 5*r*math.sqrt(n),10); L=length(P); c=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); k=int(np.clip(L/18,4,240)); s=np.linspace(0,L,k); Q=np.stack([np.interp(s,c,P[:,q]) for q in range(3)],1); Q,t,X,Y=frames(Q); g=np.random.default_rng(seed); o=[]; R0=0
    for i in range(n):
        rr=0 if i==0 else (1.02 if i<7 else 1.95 if i<19 else 2.9)*2*r; a=(0 if i==0 else (i-1)/6 if i<7 else (i-7)/12 if i<19 else (i-19)/18)*2*PI; th=a+s/260+.10*np.sin(s/90+g.uniform(0,6)); w=Q+rr*(np.cos(th)[:,None]*X+np.sin(th)[:,None]*Y); m=6; o.append(('wire',sweep(w,[(r*.99*math.cos(2*PI*q/m),r*.99*math.sin(2*PI*q/m)) for q in range(m)]),mats[i%len(mats)])); R0=max(R0,rr+r)
    if tie: tt=ring(R0*1.10,R0*1.0,-2.2,2.2,14)+box(R0*.45,R0*.30,4.5).translate((R0*1.12,0,0)); o+=[('tie',move(tt,M),'tape') for M in along(Q,tie*.5,L-tie*.5,max(2,int(L/tie)))]
    return o
def lockwire(p,q,r=.45):
    """twisted pair between two bolt heads"""
    p,q=np.array(p,float),np.array(q,float); L=np.linalg.norm(q-p); n=max(6,int(L/3)); s=np.linspace(0,1,n); M=at((0,0,0),q-p)[:3]; o=[]
    for f in(0,PI): a=s*L/2.6+f; o.append(sweep(p+s[:,None]*(q-p)+r*1.02*(np.cos(a)[:,None]*M[:,0]+np.sin(a)[:,None]*M[:,1]),[(r*math.cos(k*2*PI/5),r*math.sin(k*2*PI/5)) for k in range(5)]))
    return o[0]+o[1]
def bellows(r,depth,pitch,n,t=1.0):
    """formed bellows from z=0 to n*pitch"""
    o=[];i=[]
    for k in range(n*8+1): z=k*pitch/8; h=depth*(.5-.5*math.cos(2*PI*k/8)); h=depth*(np.clip((h/depth-.5)*1.5+.5,0,1)); o.append((r+t+h,z)); i.append((r+h*.96,z))
    return rev(o+i[::-1])
def dataplate(w=70,h=40,t=1.2,seed=1):
    """name plate, origin at its back: rolled edge, rows of raised type as bars, four rivets"""
    g=np.random.default_rng(seed); b=extr(slab(w,h,3),t); L=[]
    for j in range(5):
        y=h*(.32-.16*j); x=-w*.42
        while x<w*.36: q=g.uniform(.03,.11)*w; L.append(box(q,h*.055,.5).translate((x+q/2,y,t+.2))); x+=q+w*.02
    return [('data-plate',Manifold.batch_boolean([b]+L,_ADD),'plate')]+[('plate-rivet',ball(1.8,10).scale((1,1,.6)).translate((sx*(w/2-4),sy*(h/2-4),t)),'aluminium') for sx in(-1,1) for sy in(-1,1)]
def _evenodd(L):
    a=lambda P: abs(np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1])); up=lambda P: P if np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1])>0 else P[::-1]
    L=sorted((np.array(P,float) for P in L),key=a,reverse=True); C=CrossSection([up(L[0])])
    for P in L[1:]: q=CrossSection([up(P)]); C=C-q if (C^q).area()>.5*q.area() else C+q
    return C
def text(s,h,t=.4,w=0,stencil=True):
    """painted lettering, capitals h tall, t thick, centred on the origin, reading along +x with +y up, face on +z. stencil=True leaves the bridges of a cut stencil"""
    G=_glyphs(); P=[]; x=0
    for c in s.upper():
        if c in G:
            C=_evenodd([np.array(p)*[h*.82,h]+[x,0] for p in G[c]['p']])
            if stencil and c in 'ABDOPQR04689': C=C-CrossSection.square((h*.055,h*1.2)).translate((x+G[c]['w']*h*.43,-h*.1))
            P.append(C.extrude(t)); x+=G[c]['w']*h*.82+h*.13
        else: x+=h*.36
    return Manifold.batch_boolean(P,_ADD).translate((-(x-h*.13)/2,-h/2,0))
@functools.lru_cache(1)
def _glyphs(): return json.load(open(os.path.join(HERE,'glyphs.json')))
def wrapped(P,r,pitch=40,t=1.2):
    """a duct skin wound with tape: spiral laps every `pitch` mm along the path P, over a duct of radius r. Material white_wrap"""
    P=bend(P,0) if len(P)<3 else np.asarray(P,float); L=length(P); c=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); n=int(L/(pitch/4)); s=np.linspace(0,L,n); Q=np.stack([np.interp(s,c,P[:,k]) for k in range(3)],1); Q,tt,X,Y=frames(Q); m=36; a=2*PI*np.arange(m)/m; W=[]
    ph=(s[:,None]/pitch+a[None]/(2*PI))%1; rr=r+t+t*1.1*np.clip(ph*1.15,0,1)*(1-np.clip((ph-.93)/.07,0,1)); O=(Q[:,None]+rr[...,None]*(np.cos(a)[None,:,None]*X[:,None]+np.sin(a)[None,:,None]*Y[:,None])); return loft(list(O))-sweep(np.vstack([Q[:1]-tt[:1],Q,Q[-1:]+tt[-1:]]),[(r*1.0005*math.cos(q),r*1.0005*math.sin(q)) for q in a])
# ---------------------------------------------------------------- a module: what one builder delivers
class Mod:
    def __init__(s,name,cut=None): s.name=name; s.parts=[]; s.cut=cut
    def add(s,name,sh,mat,at=None,job=''):
        """name = kind of part (kebab-case, says what it is), sh = Manifold, at = None | one 4x4 | list of 4x4"""
        assert mat in MATS,(mat,'not in MATS'); A=[np.eye(4)] if at is None else ([at] if isinstance(at,np.ndarray) and at.ndim==2 else list(at))
        if sh.is_empty() or sh.volume()<=0: print('  EMPTY',name); return
        s.parts.append((name,sh,mat,np.array(A,float).reshape(-1,4,4),job))
    def group(s,L,at=None,prefix='',job=''):
        """add a kit list [(name,solid,material)...], the whole group placed at each of `at`"""
        for n,sh,m in L: s.add(prefix+n,sh,m,at,job)
    def save(s):
        z={}; man=[]; tri=0
        for k,(n,sh,m,A,j) in enumerate(s.parts):
            M=sh.to_mesh(); v=np.asarray(M.vert_properties)[:,:3].astype('f4'); f=np.asarray(M.tri_verts).astype('u4'); z[f'v{k}']=v; z[f'f{k}']=f; z[f'm{k}']=A.astype('f4'); tri+=len(f)*len(A); man.append(dict(name=n,mat=m,n=len(A),tris=len(f),vol=float(sh.volume()),job=j))
        z['meta']=np.array(json.dumps(dict(name=s.name,parts=man,cut=s.cut))); fn=os.path.join(OUT,s.name+'.npz'); np.savez(fn+'.tmp.npz',**z); os.replace(fn+'.tmp.npz',fn)
        c=len({q['name'] for q in man}); print(f'{s.name}: {sum(q["n"] for q in man)} pieces, {c} kinds, {tri:,} triangles placed, {sum(q["tris"] for q in man):,} stored',flush=True)
def load(name):
    z=np.load(os.path.join(OUT,name+'.npz')); g=json.loads(str(z['meta'])); return [(q['name'],z[f'v{k}'],z[f'f{k}'],q['mat'],z[f'm{k}']) for k,q in enumerate(g['parts'])],g
def modules(): return sorted(f[:-4] for f in os.listdir(OUT) if f.endswith('.npz') and '.tmp' not in f)
