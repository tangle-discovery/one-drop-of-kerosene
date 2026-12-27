"""lines: small stainless tubes in clamped parallel runs. Routes, counts and fittings are assumed from the look of museum pictures; end points come from the layout."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from kit import *; from layout import *; m=Mod('lines'); RT=R
N=lambda v: np.asarray(v,float)/np.linalg.norm(v)
STAT=dict(tubes=0); PATHS=[]
def tag():
    f=sys._getframe(2); o=[]
    while f: o.append(str(f.f_lineno)); f=f.f_back
    return '<'.join(o)
# ------------------------------------------------------------------ router: one centre line -> n parallel lines with nested bends
def rot(v,k,c,s): return v*c+np.cross(k,v)*s+k*(k@v)*(1-c)
def legframes(P,nrm):
    """direction, sideways and outward vector of every leg; carried round each corner without twist"""
    t=[N(b-a) for a,b in zip(P,P[1:])]; y=np.asarray(nrm,float); y=N(y-t[0]*(y@t[0])); X=[np.cross(y,t[0])]; Y=[y]
    for a,b in zip(t,t[1:]):
        k=np.cross(a,b); s=np.linalg.norm(k); c=a@b
        if s<1e-6: X.append(X[-1]); Y.append(Y[-1]); continue
        k/=s; X.append(rot(X[-1],k,c,s)); Y.append(rot(Y[-1],k,c,s))
    return t,X,Y
def offset(P,nrm,dx,dy,R):
    """corner points and bend radii of the line that runs dx sideways and dy outward of P, bends on the same centres as P's"""
    t,X,Y=legframes(P,nrm); e=[dx*x+dy*y for x,y in zip(X,Y)]; Q=[P[0]+e[0]]; r=[0]
    for i in range(1,len(P)-1):
        a,b=t[i-1],t[i]; c=a@b; w=b-a*c; n=np.linalg.norm(w)
        if n<1e-6: Q.append(P[i]+e[i]); r.append(R); continue
        w/=n; q=e[i-1]@w; Q.append(P[i]+e[i-1]-q*math.tan(math.acos(np.clip(c,-1,1))/2)*a); r.append(max(8,R-q))
    Q.append(P[-1]+e[-1]); r.append(0); return Q,r
def fillet(P,rad,step=11):
    o=[P[0]]; n=len(P)
    for i in range(1,n-1):
        a,b,c=P[i-1],P[i],P[i+1]; u,v=a-b,c-b; lu,lv=np.linalg.norm(u),np.linalg.norm(v); u=u/lu; v=v/lv; t=PI-math.acos(np.clip(u@v,-1,1))
        if t<.02: o.append(b); continue
        d=min(rad[i]*math.tan(t/2),lu*(.49 if i>1 else .9),lv*(.49 if i<n-2 else .9)); q=d/math.tan(t/2); w=N(u+v); c0=b+w*q/math.cos(t/2); s=b+u*d-c0; e=b+v*d-c0; k=max(2,int(math.degrees(t)/step)+1)
        for j in range(k+1): f=j/k; o.append(c0+(math.sin((1-f)*t)*s+math.sin(f*t)*e)/math.sin(t))
    o.append(P[-1]); q=[o[0]]
    for x in o[1:]:
        if np.linalg.norm(x-q[-1])>.5: q.append(x)
    return np.array(q)
def split(P,L):
    o=[P[0]]
    for a,b in zip(P,P[1:]):
        n=max(1,int(np.ceil(np.linalg.norm(b-a)/L))); o+=[a+(b-a)*k/n for k in range(1,n+1)]
    return np.array(o)
class Flat:                                        # plain space
    seg=1e9
    def f(s,p): return np.asarray(p,float)
class Round:                                       # unrolled chamber: (u along the skin from angle a0, z, distance h). r(z)+h from the axis
    seg=58
    def __init__(s,a0,r=lambda z:0*z,ref=None,cx=0): s.a0=math.radians(a0); s.r=r; s.ref=ref; s.cx=cx
    def f(s,p): p=np.asarray(p,float); r=s.r(p[...,1])+p[...,2]; a=s.a0+p[...,0]/(s.ref or r); return np.stack([s.cx+r*np.cos(a),r*np.sin(a),p[...,1]],-1)
    def u(s,a): return (math.radians(a)-s.a0)*s.ref
def cutlen(P,a,b):
    """path shortened by a at its start and b at its end"""
    L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); s=np.concatenate([[a],L[(L>a+.5)&(L<L[-1]-b-.5)],[L[-1]-b]]); return np.stack([np.interp(s,L,P[:,k]) for k in range(3)],1)
BN={}
def bn(r):
    if r not in BN: BN[r]=dict(at=[],stub={})
    return BN[r]
def endfit(P,r,gap):
    """coupling nut on the end of a path, then an adapter across the remaining gap to the port"""
    d=N(P[-1]-P[-2]); bn(r)['at'].append(at(P[-1]-d*r*2.9,d))
    if gap>1: bn(r)['stub'].setdefault(round(gap),[]).append(at(P[-1],d))
NOFEET=[[172.2,498.1,474.0],[-489.3,195.8,474.0],[-40.0,-527.0,142.0],[870.0,-1028.0,261.8],[440.0,-1013.7,261.8],[103.1,585.0,-75.0],[153.7,-573.8,-75.0],[323.5,-498.2,667.7],[-153.7,573.8,-75.0],[-153.7,-573.8,-75.0],[-441.4,-397.5,-75.0],[-426.2,411.6,-75.0],[937.0,715.0,1166.9],[1602.0,-930.2,1166.9],[224.9,1012.5,260.3],[259.7,-532.5,578.2],[278.7,-446.1,105.6],[361.7,-381.9,400.0],[487.7,-197.0,276.2],[358.7,384.7,105.6],[443.6,282.6,400.0],[525.2,-49.4,250.0],[-561.0,0.0,1072.0],[-263.5,-456.4,440.0],[55.1,-524.1,560.0],[-279.3,446.9,440.0],[-519.0,91.5,380.0],[-45.9,-525.0,210.0],[-108.3,-516.6,123.0],[437.4,-757.6,-818.0],[1602.0,-715.0,1166.9],[10.4,-593.9,-45.0],[130.2,-510.2,380.9],[263.8,533.3,578.2],[-25.2,526.4,444.9],[-229.0,474.6,176.0],[229.8,474.3,182.3],[103.1,585.0,644.2],[-164.5,501.5,123.0],[-181.8,566.2,626.8],[-125.7,581.3,626.8],[-125.7,-581.3,626.8],[-181.8,-566.2,626.8],[-443.0,396.3,683.0],[356.9,-618.2,-473.6],[937.0,930.2,1166.9],[1478.2,-1054.0,1166.9],[-227.9,475.2,250.0],[-561.6,-193.4,-1.6],[-16.6,-527.4,-137.0],[35.0,-526.5,-137.0],[234.7,-546.4,717.0],[25.8,527.0,-137.0],[-25.8,527.0,-137.0],[219.6,552.5,578.2],[215.5,554.3,717.0],[267.7,531.0,717.0],[-550.7,222.5,606.9],[-518.1,96.6,445.0],[488.6,-197.4,105.6],[564.9,183.6,-65.0],[509.0,-136.4,145.9],[-422.0,318.2,142.0],[-521.0,-88.8,142.0],[-292.7,-440.1,142.0],[119.5,-514.8,142.0],[1085.0,-1035.2,261.8],[225.0,-1006.5,261.8],[153.7,-573.8,644.2],[1762.1,-148.3,1145.0],[-136.7,-510.0,123.0],[-153.7,573.8,626.8],[-153.7,-573.8,626.8],[-441.4,-397.5,683.0],[-426.2,411.6,683.0],[278.7,-849.8,-798.1],[278.7,-446.1,276.2],[438.9,-289.9,400.0],[500.3,162.5,276.2],[241.0,541.3,578.2],[271.4,-491.0,1072.0],[-181.8,566.2,-75.0],[-125.7,581.3,-75.0],[-125.7,-581.3,-75.0],[-181.8,-566.2,-75.0],[-443.0,396.3,-75.0],[834.3,-1054.0,1166.9],[-433.7,299.4,250.0],[209.4,-484.2,537.6],[234.7,-546.4,647.0]]
TAPES=('red','gold','painted_white','connector','copper'); TAPE={}
def tape(P,r,s,cols):
    for k,c in enumerate(cols): TAPE.setdefault((r,c),[]).append(along(P,s+k*13)[0])
POST={}; FOOT={}; COMB={}; BRK={}; CNT=[0]
def comb_at(rs,pitch,M,drop,foot='pad',w=14):
    """split block at M (y outward) on a post that reaches `drop` below the tube centre line"""
    key=(tuple(rs),round(pitch,1),w); COMB.setdefault(key,[]).append(M); h=max(rs)*2+10
    if drop:
        CNT[0]+=1; H=round((drop-h/2)/3)*3
        if foot=='pad' and CNT[0]%2 and 45<H<150: BRK.setdefault((max(84,round((len(rs)-1)*pitch+30)),H),[]).append(M@T(0,-h/2-H,0)@at((0,0,0),(0,1,0),(1,0,0))); return
        L=round(drop-h/2); wide=(len(rs)-1)*pitch>58; xs=(-pitch*(len(rs)-1)/2*.72,pitch*(len(rs)-1)/2*.72) if wide else (0,)
        for x in xs:
            POST.setdefault(L,[]).append(M@T(x,-h/2,0)@at((0,0,0),(0,-1,0),(0,0,1)))
            if foot: FOOT.setdefault(foot,[]).append(M@T(x,-drop,0)@at((0,0,0),(0,1,0),(0,0,1)))
def frame_at(sp,q,t,Y):
    p=sp.f(q); d=N(sp.f(q+t)-sp.f(q-t)); y=sp.f(q+Y)-sp.f(q-Y); y=N(y-d*(y@d)); M=np.eye(4); M[:3,0]=np.cross(y,d); M[:3,1]=y; M[:3,2]=d; M[:3,3]=p; return M
def stations(P,R,extra,every,skip=(),e0=75):
    t=[N(b-a) for a,b in zip(P,P[1:])]; o=[]
    for i in range(len(t)):
        if i in skip: continue
        L=np.linalg.norm(P[i+1]-P[i]); hb=lambda j: 0 if j in(0,len(P)-1) else min((R+extra)*math.tan(math.acos(np.clip(t[j-1]@t[j],-1,1))/2),L*.45); s0=hb(i)+(e0 if i==0 else 14); s1=L-hb(i+1)-(e0 if i==len(t)-1 else 14)
        if s1-s0<4: continue
        o+=[(i,s) for s in ([(s0+s1)/2] if s1-s0<110 else np.linspace(s0,s1,max(1,int(np.ceil((s1-s0)/every)))+1))]
    return o
def run(rs,pts,nrm,R=0,pitch=0,sp=None,every=255,drop=None,ends=(0,0),clampy=True,skip=(),tp=None,foot='pad',avoid=None):
    """a bundle: tubes of radii rs along pts (in space sp), side by side, outward = nrm on the first leg. drop = post length or function of the point"""
    sp=sp or Flat(); P=[np.asarray(p,float) for p in pts]; n=len(rs); rm=max(rs); pitch=pitch or 3.05*rm+2.5; R=R or 7*rm+(n-1)*pitch/2; xs=[(k-(n-1)/2)*pitch for k in range(n)]; out=[]
    for k,(x,r) in enumerate(zip(xs,rs)):
        Q,rad=offset(P,nrm,x,0,R); Q=fillet(Q,rad); Q=sp.f(split(Q,sp.seg)); g=[2+(r*5.4 if k%2 else r*1.2) for _ in(0,1)]; C=cutlen(Q,g[0],g[1]); s=8 if r<7 else 10 if r<10 else 12 if r<14 else 18
        m.add('line-tube',sweep(C,[(r*math.cos(2*PI*j/s),r*math.sin(2*PI*j/s)) for j in range(s)]),'stainless',job='small tube in a clamped run'); STAT['tubes']+=1
        for e,W in((0,C[::-1]),(1,C)):
            if ends[e] is not None: endfit(W,r,g[e]+ends[e])
        if tp!=0: q=(tp or 0)+STAT['tubes']; cols=[TAPES[q%5],TAPES[(q//2+2)%5]]; [tape(W,r,r*9+16,cols) for W in(C,C[::-1]) if length(C)>240]
        out.append((C,r)); PATHS.append((tag(),C,r))
    if clampy:
        t,X,Y=legframes(P,nrm)
        for i,s in stations(P,R,(n-1)*pitch/2,every,skip): M=frame_at(sp,P[i]+t[i]*s,t[i],Y[i]); w=avoid and avoid(M[:3,3]); comb_at(rs,pitch,M,None if w else drop(M[:3,3]) if callable(drop) else drop,foot)
    return out
# ------------------------------------------------------------------ what a post stands on
def jack(p):
    r=math.hypot(p[0],p[1]); z=p[2]
    for zc,hh,fr in WELD_BANDS:
        if abs(z-zc)<hh+6: return r-fr
    return r-R_JACKET if JACKET[0]<z<JACKET[1] else r-float(tubes_out(z))-5
# ------------------------------------------------------------------ inline fittings: placed on a tube, bore clears it
INL={}
def inline(kind,P,r,s): INL.setdefault((kind,r),[]).append(along(P,s if s>1 else s*length(P))[0])
def bore(s,r): return s-cyl(r*1.01,r*40,seg=12,z=-r*20)
def hexes(r,z,h,k=1.95): return extr(poly(6,r*k),h,z=z)^rev([(0,z),(r*k*.90,z),(r*k,z+h*.15),(r*k,z+h*.85),(r*k*.9,z+h),(0,z+h)],18)
def union_(r): return [('union-nut',bore(hexes(r,s*r*1.6-r,r*2),r),'stainless') for s in(-1,1)]+[('union-body',bore(cyl(r*1.45,r*1.3,seg=14,z=-r*.65),r),'aluminium')]
def check(r): b=bore(union(rev([(0,-r*5),(r*1.4,-r*5),(r*1.4,-r*3.4),(r*2.3,-r*2.4),(r*2.3,r*2.0),(r*1.4,r*3.2),(r*1.4,r*5),(0,r*5)],20),hexes(r,-r*2.1,r*1.6,2.75)),r); ar=union(ring(r*2.36,r*2.2,r*.4,r*.7,20),ring(r*2.36,r*2.2,r*1.1,r*1.4,20)); return [('check-valve-body',b,'stainless'),('check-valve-band',ar,'red')]
def filt(r): b=bore(union(rev([(0,-r*7),(r*1.5,-r*7),(r*1.5,-r*5.5),(r*3,-r*4.4),(r*3,r*4.0),(r*3.2,r*4.2),(r*3.2,r*5),(r*1.5,r*5.6),(r*1.5,r*7),(0,r*7)],24),hexes(r,r*2.6,r*1.6,3.5)),r); return [('filter-body',b,'aluminium'),('filter-label',ring(r*3.06,r*2.95,-r*2.4,-r*.2,24),'painted_white')]
def orif(r): f=union(*[flange(r*3.0,r*1.01,r*1.0,4,r*2.35,r*.55,.6).translate((0,0,z)) for z in(-r*1.05,r*.05)]); return [('orifice-flange',f,'stainless'),('orifice-tag',extr([(r*2.4,-r*.8),(r*6.2,-r*.8),(r*6.8,0),(r*6.2,r*.8),(r*2.4,r*.8)],.9,[(r*6,0,r*.25)],z=-.45),'plate')]+[('orifice-bolt',move(bolt(max(3,r*.5),r*2.1,seg=8),at((r*2.35*math.cos(a),r*2.35*math.sin(a),r*1.05))),'bolt') for a in(0,PI/2,PI,1.5*PI)]
def reducer(r): return [('reducer-body',bore(union(rev([(0,-r*3),(r*1.35,-r*3),(r*1.35,-r*1.6),(r*2.1,r*.4),(r*2.1,r*2.2),(0,r*2.2)],20),hexes(r,r*1.0,r*1.4,2.5)),r),'stainless')]
def tee(r):
    b=bore(union(cyl(r*1.6,r*5,seg=14,z=-r*2.5),move(cyl(r*1.6,r*3.4,seg=14),at((0,0,0),(0,1,0))),ball(r*1.75,14)),r); return [('tee-body',b,'stainless')]+[('tee-nut',bore(hexes(r,s*r*3.2-r*.9,r*1.8,1.95),r),'stainless') for s in(-1,1)]+[('tee-branch-nut',move(hexes(r,0,r*1.8,1.95),at((0,r*3.4,0),(0,1,0))),'stainless')]
def bleed(r): # tee with a small valve, cap and chain
    y=lambda s,h: move(s,at((0,h,0),(0,1,0))); ch=[]
    for k in range(9): a=k/8; ch.append(move(torus(2.4,.65,8,6),T(r*(1.6+2.2*math.sin(a*PI)),r*(5.6+a*4.6),r*1.2*math.sin(a*PI))@R('z',40+100*a)@R('x',90*(k%2))))
    return tee(r)+[('bleed-valve-body',y(union(cyl(r*1.25,r*2.6,seg=12),hexes(r,r*.6,r*1.1,1.9)),r*5.1),'stainless'),('bleed-valve-cap',y(extr([(r*1.45*(1+.07*(-1)**i)*math.cos(i*PI/12),r*1.45*(1+.07*(-1)**i)*math.sin(i*PI/12)) for i in range(24)],r*1.7),r*7.75),'red'),('cap-chain',union(ch),'stainless')]
def bondclip(r): c=ring(r+1.6,r+.02,-4,4,16)+box(13,3.2,8,.5).translate((r+6.5,0,0)); return [('bonding-clip',c,'copper'),('bonding-screw',move(bolt(4,4,'pan',8),at((r+9,1.6,0),(0,1,0))),'bolt')]
def sleeve(r): return [('braided-sleeve',ring(r*1.42,r*1.02,-r*9,r*9,16),'braid')]+[('sleeve-collar',ring(r*1.62,r*1.02,s*r*9-r*.6,s*r*9+r*.6,16),'stainless') for s in(-1,1)]
KIND=dict(union=union_,check=check,filter=filt,orifice=orif,reducer=reducer,tee=tee,bleed=bleed,bond=bondclip,sleeve=sleeve)
def dress(B,seed=0,kinds=('union','check','tee','filter','orifice','bond','bleed','reducer','sleeve')):
    """spread inline fittings over a bundle, staggered from tube to tube"""
    for k,(P,r) in enumerate(B):
        L=length(P)
        if L<330: continue
        n=max(1,int(L/560))
        for j in range(n):
            s=(j+.32+.18*((k*2+j)%3))/n*L; kd=kinds[(k*3+j*2+seed)%len(kinds)]
            if r>13 and kd in('filter','orifice'): kd='union'
            if 90<s<L-90: inline(kd,P,r,s)
# ------------------------------------------------------------------ larger pipes with bolted flanges, braid sleeves, loop clamps
def bigpipe(pts,r,nrm,sp=None,R=0,every=320,drop=None,sleeves=(.3,.7),mid=(),nb=8,ends=(1,1),fr=0,every_clamp=True):
    sp=sp or Flat(); P=[np.asarray(p,float) for p in pts]; R=R or 6.2*r; C=sp.f(split(fillet(P,[R]*len(P),9),sp.seg)); m.add('pipe',sweep(C,r)-sweep(np.vstack([C[0]+(C[0]-C[1])*.02,C[1:-1],C[-1]+(C[-1]-C[-2])*.02]),r*.86),'stainless',job='larger pipe with bolted flanges'); STAT['tubes']+=1; PATHS.append((tag(),C,r))
    db=max(6,round(r*.3)); fr=fr or r*2; rb=fr*.77; fl=flange(fr,r*1.0,r*.5+4,nb,rb,db+.8,1.2)+ring(r*1.28,r,r*.4,r*1.15,24); L=length(C); th=r*.5+4
    J2=[(at(C[0],C[1]-C[0]),0)]*(ends[0]) + [(at(C[-1],C[-2]-C[-1]),0)]*(ends[1]); W=[]
    for s in mid: M=along(C,L-s if s>1 else s*L)[0]; J2+=[(M@T(0,0,1),0),(M@RT('x',180)@T(0,0,1),1)]
    m.add('pipe-flange',fl,'machined',[M for M,_ in J2]); face=[M for M,k in J2 if not k]
    m.add('pipe-gasket',gasket(r*1.35,r*1.0,1.6),'copper',[M@T(0,0,-1.6) for M in face]); bp=[M@T(rb*math.cos(a),rb*math.sin(a),th) for M in face for a in [2*PI*k/nb for k in range(nb)]]
    m.add('pipe-flange-washer',washer(db),'steel',bp); m.add('pipe-flange-bolt',bolt(db,2*th+2,seg=8).translate((0,0,db*.14)),'bolt',bp); mf=[M for M,k in J2 if k]; bq=[M@T(rb*math.cos(a),rb*math.sin(a),th) for M in mf for a in [2*PI*k/nb for k in range(nb)]]
    if bq: m.add('pipe-flange-nut',nut(db),'bolt',bq)
    m.add('pipe-weld',torus(r*1.0,r*.09,24,6),'braze',[M@T(0,0,r*1.15) for M,_ in J2])
    for f in sleeves:
        Ls=float(np.clip(r*8.5,200,350)); a=f*L-Ls/2; q=[M[:3,3] for M in along(C,a,a+Ls,max(6,int(Ls/(r*.5))))]; n=20; rr=r*1.33; m.add('braided-sleeve',sweep(q,[(rr*(1+.03*(-1)**k)*math.cos(2*PI*k/n),rr*(1+.03*(-1)**k)*math.sin(2*PI*k/n)) for k in range(n)],twist=200),'braid'); m.add('sleeve-collar',ring(r*1.42,r*1.0,0,r*.8,24),'stainless',[at(q[0],np.subtract(q[0],q[1])),at(q[-1],np.subtract(q[-1],q[-2]))])
    if not every_clamp: return C
    t,X,Y=legframes(P,nrm); pc=pclamp(r,w=max(14,r*.7),d=8); A=[]
    for i,s in stations(P,R,0,every,e0=110):
        M=frame_at(sp,P[i]+t[i]*s,t[i],Y[i]); A.append(M@RT('z',-90)); h=drop(M[:3,3]) if callable(drop) else drop
        if h: L2=h-r-24-14; Q=M@T(0,-r-12,0)@at((0,0,0),(0,-1,0),(0,0,1)); POST.setdefault(round(h-r-12),[]).append(Q); FOOT.setdefault('pad',[]).append(M@T(0,-h,0)@at((0,0,0),(0,1,0),(0,0,1)))
    m.group(pc,A,prefix='pipe-'); return C
# ------------------------------------------------------------------ blocks and brackets
def block(n,pitch,rm,M,deep=34,plugs=True):
    """port block that a bundle ends on: M = port face centre, +z back into the block, x across the bundle"""
    W=n*pitch+rm*2+14; H=rm*3.6+14; b=box(W,H,deep,2).translate((0,0,deep/2)); xs=[(k-(n-1)/2)*pitch for k in range(n)]
    b=b-Manifold.batch_boolean([cyl(rm*.7,deep*.6,seg=10,z=-1).translate((x,0,0)) for x in xs]+[move(cyl(rm*.45,W+4,seg=8,z=-W/2-2),at((0,0,deep*.5),(1,0,0)))],_ADD)
    G=[('port-block',b,'aluminium')]+[('port-boss',ring(rm*1.75,rm*.7,-2.5,.5,16).translate((x,0,0)),'machined') for x in xs]
    if plugs: G+=[('block-plug',move(bolt(rm*1.7,6,'cap'),at((s*W/2,0,deep*.5),(s,0,0))),'steel') for s in(-1,1)]+[('block-plug',move(bolt(rm*1.4,6,'hex'),at((x,H/2,deep*.55),(0,1,0))),'steel') for x in xs[::2]]
    m.group(G,M)
def bracket(L,H,t=2.2):
    """folded sheet: foot flange on the skin with bolts, web with rimmed lightening holes, stiff side lips, top lip under the clamp block. z = 0..H, x along"""
    n=max(1,int((L-20)/(H*.62+10))) if H<L else 1; rh=min(H*.24,(L-24)/n*.36); xs=[(k-(n-1)/2)*(L-16)/n for k in range(n)]; up=np.eye(4); up[:3,0]=(-1,0,0); up[:3,1]=(0,0,1); up[:3,2]=(0,1,0); D=26
    web=move(extr(slab(L,H,7),t,[(x,0,rh) for x in xs]).translate((0,H/2,0)),up); G=[web,box(L-14,D,t,.6).translate((0,D/2,H-t/2)),extr(slab(L-6,D+6,6),t,[(q*(L/2-13),5,3.7) for q in(-1,1)]).translate((0,(D+6)/2,0))]+[box(t,11,H-20,.6).translate((q*(L/2-t/2),5.5,H/2)) for q in(-1,1)]+[move(ring(rh+2.6,rh-.05,0,t+2.4,20).translate((x,H/2,0)),up) for x in xs]
    return [('sheet-bracket',union(G),'aluminium')]+[(k,move(b,T(q*(L/2-13),21,t+dz)),mt) for q in(-1,1) for k,b,dz,mt in(('bracket-washer',washer(7),0,'steel'),('bracket-bolt',bolt(7,8,seg=8),1,'bolt'))]
from kit import _ADD
# ================================================================== the runs
J=lambda a0: Round(a0,ref=620.)
pit=lambda rs: 3.05*max(rs)+2.5
def tangent(a): c=math.radians(a); return np.array([-math.sin(c),math.cos(c),0])
def standoff(p,n,L): # block leg back to the skin
    POST.setdefault(round(L),[]).append(at(p,-np.asarray(n))); FOOT.setdefault('pad',[]).append(at(np.asarray(p)-np.asarray(n)*L,n))
def skinblock(rs,p,d,x,n,deep=34,L=None):
    """port block on two legs: p = face centre, d = direction the tubes arrive, x = across, n = outward"""
    p=np.asarray(p,float); n=np.asarray(n,float); d=N(d); x=N(x); block(len(rs),pit(rs),max(rs),at(p,d,x),deep); b=max(rs)*1.8+7; [standoff(p+d*deep/2+x*s*pit(rs)*len(rs)*.32-n*b,n,(L or jack(p+d*deep/2))-b) for s in(-1,1)]
def ringrun(rs,a0,a1,z,r,seed=0,blk=(1,1)):
    sp=J(a0); B=run(rs,[(sp.u(a0),z,r),(sp.u(a1),z,r)],(0,0,1),sp=sp,drop=jack); dress(B,seed); e=1 if a1>a0 else -1
    for a,s,k in((a0,-e,blk[0]),(a1,e,blk[1])):
        if k: skinblock(rs,polar(r,a,z),s*tangent(a),(0,0,1),polar(1,a,0))
    return B
def upright(a,rs,top,bot=-150,seed=0,extra=None,jog=True,r=655,blk=(1,1)):
    """run standing on the jacket; ducks under the wiring ring; extra = further corners in space after the top"""
    q=[polar(r,a,bot)]+([polar(r,a,196),polar(585,a,262),polar(585,a,366),polar(r,a,436)] if jog else [])+[polar(r,a,top)]+[np.array(e,float) for e in(extra or [])]; n=polar(1,a,0); B=run(rs,q,n,drop=jack,skip=range(5 if jog else 1,99) if extra else ()); dress(B,seed); x=np.cross(n,(0,0,1.))
    if blk[0]: skinblock(rs,q[0],(0,0,-1),x,n)
    if blk[1] and not extra: skinblock(rs,q[-1],(0,0,1),x,n)
    return B,q
# rings round the jacket
ringrun([6.5,5,6.5,8],64,296,474,594,1)
ringrun([8,6.5,9.5,8],66,290,142,627,4)
# uprights
for a,s,rs in((80,1,[8,6.5,6.5]),(285,-1,[6.5,8,6.5])): upright(a,rs,768,seed=a,extra=[(330,s*770,768),(330,s*1000,768),(330,s*1000,922),(205,s*1000,922)])
for a,s,rs in((105,1,[6.5,8,8,6.5]),(255,-1,[8,8,6.5,6.5])): upright(a,rs,748,seed=a+1,extra=[(-440,s*745,820),(-440,s*745,1325),(-440,s*957,1325),(-328,s*957,1325)]); block(4,pit(rs),max(rs),at((-328,s*957,1325),(1,0,0),(0,0,1)))
upright(180,[8,6.5,8],740,seed=3,extra=[(-745,0,790)])
upright(222,[5,6.5,8,6.5,5],758,seed=5)
upright(136,[6.5,9.5,6.5],758,seed=9)
# down the clean chamber
def downrun(a,rs,h,z0,z1,hend,seed,pitch=0,clips=5):
    sp=Round(a,lambda z: outside(z)); d=math.radians(9)*700; P=[(-d,z0,h),(-d,-480,h),(0,-480-d,h)]+[(0,z,h) for z in list(np.linspace(-480-d-120,z1+140,12))]+[(0,z1+60,h+(hend-h)*.55),(0,z1,hend)]
    zs=[z for z,hat in BANDS if z1+90<z<-480-d-60]; B=run(rs,P,(0,0,1),sp=sp,clampy=False,pitch=pitch)
    for z in [zs[int(i)] for i in np.linspace(0,len(zs)-1,clips)]: M=frame_at(sp,np.array((0,z,h)),np.array((0,-1.,0)),np.array((0,0,1.))); comb_at(rs,pitch or pit(rs),M,h*.92,'pad',18)
    dress(B,seed,('union','bond','sleeve')); return B
downrun(150,[5,5],50,-60,-2020,70,2,pitch=22)
D=downrun(205,[25,6],52,-142,-1990,56,3,pitch=48)
# one 50 mm line down the whole bell, over the exhaust manifold, on bolted clamps; thin lines cross it on the slant
def bellskin(p):
    r=math.hypot(p[0],p[1]); z=p[2]; return jack(p) if z>-1800 else r-float(wall(z))-28 if z<-2340 else 0
def bellline(a):
    sp=Round(a,ref=1500.); w=lambda z,h: (0,z,float(wall(z))+h); o=lambda z,h: (0,z,float(outside(z))+h); P=[(0,-150,680)]+[o(z,48) for z in(-420,-800,-1200,-1500)]+[(0,-1790,1880),(0,-2390,1880),w(-2620,125),w(-3000,125),w(-3400,125),w(-3800,125)]
    bigpipe(P,25,(0,0,1),sp=sp,sleeves=(.05,.52),mid=(.27,.72),every=330,drop=bellskin,R=170)
bellline(-60)
def slant(a0,z0,a1,z1,rs,h,seed):
    sp=Round((a0+a1)/2,lambda z: outside(z)); u=lambda a,z: math.radians(a-(a0+a1)/2)*float(outside(z)+h); B=run(rs,[(u(a0,z0),z0,h),(u(a1,z1),z1,h)],(0,0,1),sp=sp,drop=lambda p: h-2,every=330); dress(B,seed,('union','bond','sleeve')); return B
slant(-92,-520,-30,-1620,[6.5],96,1)
# along the big ducts, slung underneath
def ductrun(P,rs,off,nrm,seed,every=255,skip=()): B=run(rs,P,nrm,drop=off-3,every=every,skip=skip); dress(B,seed); return B
z=Z_LOX-186; nog=lambda p: 255<p[0]<480
for s,x0,xe in((1,642,937),(-1,330,1602)):
    rs=[6.5,8,6.5]; B=run(rs,[(x0,s*1054,z),(xe,s*1054,z),(xe,s*640,z)],(0,0,-1),drop=88,avoid=nog); dress(B,11+s); skinblock(rs,(xe,s*640,z),(0,-s,0),(1,0,0),(0,0,-1),L=88); skinblock(rs,(x0,s*1054,z),(-1,0,0),(0,1,0),(0,0,-1),L=88 if s>0 else 36)
z=335.3-172; nog=lambda p: 240<p[0]<420
for rs,P in(([8,6.5,8,6.5],[(850,1050,z),(150,1008,z)]),([6.5,9.5,8,6.5],[(1590,-1052,z),(150,-1004,z)])):
    B=run(rs,P,(0,0,-1),drop=97,avoid=nog); dress(B,13); d=N(np.subtract(P[1],P[0])); [skinblock(rs,q,e,(0,1,0),(0,0,-1),L=97) for q,e in((P[0],-d),(P[1],d))]
for rs,P,n in(([6.5,8],[(1638,-1054-112,560),(1638,-1054-112,800)],(0,-1,0)),([8,6.5,6.5],[(901,1054+112,800),(901,1054+112,560)],(0,1,0))):
    B=run(rs,P,n,drop=38,foot='saddle'); dress(B,19); d=N(np.subtract(P[1],P[0])); [skinblock(rs,q,e,(1,0,0),n,L=38) for q,e in((P[0],-d),(P[1],d))]
# control valve group
C=CONTROL_VALVE
B=run([6.5,6.5,8,6.5],[(C[0]-130,C[1],C[2]),(C[0]-230,C[1],C[2]),(290,560,C[2])],(0,0,1)); dress(B,60)
B=run([6.5,8,6.5],[(C[0],C[1],C[2]+130),(C[0],C[1],700),(C[0],985,700),(C[0],985,1015)],(1,0,0)); dress(B,61)
# gas generator valve
B=run([6.5,8,6.5],[polar(655,303,560),polar(655,303,760),(430,-600,849),(480,-630,849)],polar(1,303,0),drop=jack,skip=(1,2)); dress(B,70)
# three matched pipes swinging over the dome
for k in range(3): x=-330-k*58; x0=(100,-95,-158)[k]; m.add('valve-top-stub',cyl(20,60,seg=24),'machined',[T(x0,q*1000,1391) for q in(-1,1)]); bigpipe([(x0,-1000,1452),(x0,-1000,1560),(x,-600,1560),(x,600,1560),(x0,1000,1560),(x0,1000,1452)],15,(1,0,0),sleeves=(.5,),every=500,nb=6)
# larger pipes in the outer layer round the jacket
sp=J(150); bigpipe([(sp.u(100),770,735),(sp.u(100),250,735),(sp.u(161),250,735),(sp.u(161),-20,735)],25,(0,0,1),sp=sp,drop=jack)
sp=J(230); bigpipe([(sp.u(262),770,752),(sp.u(262),215,752),(sp.u(199),215,752),(sp.u(199),-150,752)],31,(0,0,1),sp=sp,drop=jack)
sp=J(180); bigpipe([(sp.u(170),770,730),(sp.u(170),70,730),(sp.u(187),70,730),(sp.u(187),-150,730)],19,(0,0,1),sp=sp,drop=jack,nb=6)
# families in the outer layer: down, round, down
def famblocks(sp,P,rs,cx=0,L=None):
    for i,k in((0,1),(-1,-2)):
        a=np.array(P[i],float); b=np.array(P[k],float); e=sp.f(a); d=N(e-sp.f(a+(b-a)*.01)); n=N((e[0]-cx,e[1],0)); skinblock(rs,e,d,np.cross(n,d),n,L=L)
def family(a,z,r,rs,seed): sp=J(sum(a)/len(a)); P=[(sp.u(x),y,r) for x,y in zip(a,z)]; B=run(rs,P,(0,0,1),sp=sp,drop=jack); dress(B,seed); famblocks(sp,P,rs); return B
family((271,271,228,228),(-120,305,305,120),700,[8,6.5,8],101)
family((296,296,233,233),(630,405,405,480),700,[6.5,6.5,5,5],102)
family((90,90,131,131),(-120,305,305,120),700,[6.5,8,8],103)
family((66,66,128,128),(700,405,405,480),700,[5,6.5,6.5,5],104)
family((158,158,206,206),(720,445,445,330),700,[8,8,6.5],105)
family((302,302,338,338),(-140,400,400,-140),632,[8,6.5,8],106)
family((47,47,18,18),(-140,400,400,-140),632,[6.5,8,6.5],107)
family((345,345,375,375),(-140,250,250,-140),632,[6.5,6.5,6.5],108)
# round the dome flange, above the fuel manifold
for a0,a1,rs in((112,248,[6.5,8,6.5]),(-68,68,[8,6.5,8])): sp=J((a0+a1)/2); P=[(sp.u(a0),1072,640),(sp.u(a1),1072,640)]; B=run(rs,P,(0,0,1),sp=sp,drop=80,every=350); dress(B,110+a1); famblocks(sp,P,rs,L=80)
# across the gap between chamber and pump
B=run([8,6.5],[(735,-430,760),(735,-430,1078),(735,540,1078),(735,540,730)],(1,0,0)); dress(B,120)
# pump and turbine: families that wrap the outer face
Q=lambda a0: Round(a0,ref=580.,cx=PX)
def wrapfam(a,z,r,rs,seed,drop): sp=Q(sum(a)/len(a)); P=[((math.radians(x)-sp.a0)*580.,y,r) for x,y in zip(a,z)]; B=run(rs,P,(0,0,1),sp=sp,drop=drop); dress(B,seed); famblocks(sp,P,rs,PX,drop); return B
wrapfam((-58,-58,58,58),(740,395,395,740),592,[8,6.5,9.5],130,30)
wrapfam((-108,-108,-35,-35),(-25,150,150,-25),640,[6.5,8,6.5],131,74)
wrapfam((35,35,108,108),(-25,150,150,-25),640,[8,8,6.5],132,74)
wrapfam((-29,-29,29,29),(1065,1145,1145,1065),575,[6.5,6.5,8],133,60)
wrapfam((-80,-80,-36,-36),(190,455,455,730),652,[8,6.5,6.5,8],134,86)
wrapfam((80,80,36,36),(190,455,455,730),652,[6.5,8,6.5],135,86)
# in front of the gas generator, from the fuel duct up to the LOX duct
rs=[8,8,6.5,9.5]; P=[(1265,-1205,345),(1265,-1205,640),(870,-1205,640),(870,-1205,1130)]; B=run(rs,P,(0,-1,0)); dress(B,140); skinblock(rs,P[0],(0,0,-1),(1,0,0),(0,-1,0),L=80); block(4,pit(rs),9.5,at(P[-1],(0,0,1),(1,0,0)))
rs=[6.5,6.5,8]; P=[(480,-1200,345),(480,-1200,860),(700,-1200,860),(700,-1200,1130)]; B=run(rs,P,(0,-1,0)); dress(B,141); skinblock(rs,P[0],(0,0,-1),(1,0,0),(0,-1,0),L=80); block(3,pit(rs),8,at(P[-1],(0,0,1),(1,0,0)))
# four larger lines from the valve and pump area down the chamber side of the pump, bent in one plane, to flanges on the side of the heat exchanger
def hxlines():
    d=np.array((*GG['d'],0)); n=np.array((d[1],-d[0],0)); b=np.array((GG['x'],GG['y'],0)); g=lambda t,z: b+n*240+d*t+np.array((0,0,z)); HZ=np.array(HX); T4=((-40,31,-850,1207),(40,28,-746,560),(120,35,-642,1322),(200,25,-538,640)); CL={}
    for k,(t,r,z1,z0) in enumerate(T4):
        cx=float(np.interp(-z1,-HZ[:,0],HZ[:,1])); foot=(np.array((cx,0,0))-b)@d; rs_=float(np.interp(-z1,-HZ[:,0],HZ[:,2])); en=math.sqrt(rs_**2-240**2)-8-(16,46,58,26)[k]; sr=en+(120,50)[k%2]; t0=-229 if k%2==0 else T4[k-1][0]+T4[k-1][1]*.6
        bigpipe([g(t0,z0),g(t,z0),g(t,z1),g(foot-en,z1)],r,n,R=min(6*r,180),sleeves=((.2,.52),(.38,),(.24,.6),(.3,))[k],mid=(sr-en,),ends=(0,0),fr=76,every_clamp=False)
        h=at(g(t0+(0 if k%2==0 else T4[k-1][1]*.4),z0),d); m.add('branch-collar',rev([(r,0),(r*1.45,0),(r*1.45,12),(r*1.12,34),(r,34)],24),'machined',h); m.add('pipe-weld',torus(r*1.12,r*.12,24,6),'braze',[h@T(0,0,34),h]); m.add('shell-boss',rev([(r,0),(r*1.7,0),(r*1.7,14),(r*1.2,40),(r,40)],24),'machined',at(g(foot-en-20,z1),-d)); m.add('pipe-weld',torus(r*1.7,r*.14,24,6),'braze',at(g(foot-en-20,z1),-d))
        for z in(420,150,-140):
            if z1+190<z<z0-160: CL.setdefault(z,[]).append(t); M=at(g(t,z),(0,0,1),n); m.group(pclamp(r,w=20,d=8,ear=62-r),M@RT('z',180),prefix='pipe-')
    for z,ts in CL.items():
        L=max(ts)-min(ts)+70; q=at(g((max(ts)+min(ts))/2,z)-n*70,-n,d); hs=[(t-(max(ts)+min(ts))/2)+40 for t in ts][:-1]; m.add('pipe-tie-strap',extr(slab(L,34,6),4,[(x,0,11) for x in hs]),'aluminium',q); m.add('strap-bolt',bolt(8,12,seg=8),'bolt',[q@T(x,0,4) for x in hs for _ in(0,)] and [q@T(t-(max(ts)+min(ts))/2,0,4) for t in ts])
hxlines()
# quick-disconnect halves with dust caps on chains, on small shelf brackets
def qdshelf(a,z,n=4,r=9):
    L=n*44+20; H=96; M=at(polar(R_JACKET,a,z),polar(1,a,0),tangent(a)); BRK.setdefault((L,H),[]).append(M); G=[]
    ch=lambda x: union([move(torus(2.6,.7,8,6),T(x+13+7*math.sin(k/11*PI),24+k*2.2,-6-26*math.sin(k/11*PI))@RT('z',50*k)@RT('x',90*(k%2))) for k in range(12)])
    for k in range(n):
        x=(k-(n-1)/2)*44; b=union(cyl(r*1.5,20,seg=18,z=-10),extr(poly(6,r*1.9),9,z=2.3),cyl(r*1.25,34,seg=18,z=2),ring(r*1.5,r*1.2,24,28,18)); G+=[('quick-disconnect-half',move(b,T(x,13,H)),'stainless'),('dust-cap',move(extr([(r*1.75*(1+.05*(-1)**i)*math.cos(i*PI/15),r*1.75*(1+.05*(-1)**i)*math.sin(i*PI/15)) for i in range(30)],20)+cyl(r*1.5,24,seg=18),T(x,13,H+34)),('red','red','gold','red')[k%4]),('dust-cap-chain',move(ch(x),T(0,0,H+36)),'stainless')]
        G+=[('quick-disconnect-label',box(26,.8,9,.2).translate((x,-.4,H-14)),'plate')]
    m.group(G,M)
for a,z in((240,440),(276,560),(312,470),(122,440),(170,380),(265,210)): qdshelf(a,z)
# braided hoses from the chamber to the pump; one large armoured hose hanging in a U by each valve
def hoseline(P,r,rb): m.group(hose(P,r,rb)); Q=bend(P,rb,8); PATHS.append((tag(),Q,r)); [endfit(W,r,8) for W in(Q,Q[::-1])]; STAT['tubes']+=1
for k in range(3):
    for s in(-1,1): a=s*(40-2*k); y=262-35*k; hoseline([polar(600,a,285+33*k),polar(690,a,285+33*k),(755,s*y,480+15*k),(755,s*y,985-k*22),(PX-math.sqrt(500**2-y**2),s*y,985-k*22)],(9.5,8,8)[k],70)
for s in(-1,1):
    P=[(-252,s*1059,930),(-252,s*1059,470),(-300,s*(1059-330),470),(-300,s*(1059-330),760)]; m.group(hose(P,24,165),prefix='armoured-')
    m.add('hose-end-flange',flange(48,24,16,8,37,9)+ring(31,24,14,30,24),'machined',[at(P[0],(0,0,-1)),at(P[-1],(0,0,-1))]); m.add('hose-end-bolt',bolt(8,15,seg=8),'bolt',[at(p,(0,0,-1))@T(37*math.cos(a),37*math.sin(a),16) for p in(P[0],P[-1]) for a in np.arange(8)*PI/4])
# ================================================================== flush what was collected
# feet that would stand inside a neighbouring part (checked against the other modules): these posts and brackets are left out
SKIP=np.array(NOFEET,float).reshape(-1,3)
def stands(p): return not len(SKIP) or np.linalg.norm(SKIP-np.asarray(p),axis=1).min()>4
BRK={k:[M for M in A if stands(M[:3,3])] for k,A in BRK.items()}; POST={L:[M for M in A if stands((M@T(0,0,L))[:3,3])] for L,A in POST.items()}; FOOT={k:[M for M in A if stands(M[:3,3])] for k,A in FOOT.items()}
for r,q in BN.items():
    m.group(bnut(r),q['at'])
    for g_,A in q['stub'].items(): m.add('port-adapter',ring(r*1.15,r*.7,-.2,g_,12),'stainless',A)
for (r,c),A in TAPE.items(): m.add('identification-band',ring(r+.35,r+.01,-5.5,5.5,14),c,A)
for (rs,p,w),A in COMB.items():
    for n_,s_,mt in comb(list(rs),p,w): m.add('clamp-'+n_,s_,mt,A)
for (L,H),A in BRK.items(): A and m.group(bracket(L,H),A)
for L,A in POST.items():
    if L>12 and A: m.add('stand-off-post',rev([(0,0),(7,0),(7,4),(4.6,6),(4.6,L-5),(6.5,L-2),(6.5,L),(0,L)],12),'steel',A)
W=[]
for k,A in FOOT.items(): m.add('post-foot',union(extr(slab(44,24,6),4),rev([(0,0),(11,0),(11,5),(8,10),(0,10)],14)),'steel',A); W+=[M@T(s*15.5,0,4) for M in A for s in(-1,1)]
m.add('foot-washer',washer(6),'steel',W); m.add('foot-bolt',bolt(6,3,seg=8).translate((0,0,.8)),'bolt',W)
for (k,r),A in INL.items(): m.group(KIND[k](r),A)
print(STAT); m.save()
import pickle; pickle.dump(PATHS,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','out','lines_paths.pkl'),'wb'))      # centre lines, for whoever routes something next to them
