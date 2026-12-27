"""How many holes has the F-1 injector face in a 1965 photograph? Counted by program; no published ring count is in this file.
    python -I holes.py <f-1-engine-injector.jpg> <scratch folder for pictures>
Photograph 1DB21-8/12/65/C1A, http://heroicrelics.org/info/f-1/f-1-injector.html (linked, not kept here)."""
import sys, json, time, pathlib
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as nd
from scipy.optimize import least_squares
from scipy.signal import oaconvolve
from scipy.spatial import cKDTree
HERE=pathlib.Path(__file__).parent; PIC=sys.argv[1]; OUT=pathlib.Path(sys.argv[2]); t0=time.process_time()
raw=np.asarray(Image.open(PIC).convert('L')).astype(np.float32); TAU=2*np.pi

# 1. straighten: centre, stretch, skew and tilt that turn the rim, then the ring edges, into circles
def warp(p,R,A):
    cx,cy,s,q,u,v=p; x=R*np.cos(A); y=R*np.sin(A); w=1+u*1e-5*x+v*1e-5*y
    return cx+(x*(1+s*.01)+y*q*.01)/w, cy+(y*(1-s*.01)+x*q*.01)/w
def inv(X,Y,p):
    cx,cy,s,q,u,v=p; x=X-cx; y=Y-cy; M=np.linalg.inv([[1+s*.01,q*.01],[q*.01,1-s*.01]]); a,b=x,y
    for _ in range(4): w=1+u*1e-5*a+v*1e-5*b; a,b=M[0,0]*x*w+M[0,1]*y*w,M[1,0]*x*w+M[1,1]*y*w
    return np.hypot(a,b),np.degrees(np.arctan2(b,a))%360
def polar(im,p,R,A): X,Y=warp(p,R[:,None],A[None]); return nd.map_coordinates(im,[Y,X],order=1)
A=np.radians(np.arange(0,360,1.)); R=np.arange(900,1040,1.); P=polar(raw,[1130,1203,0,0,0,0],R,A); last=[np.where(P[:,j]>90)[0] for j in range(360)]
e=np.array([(a,R[b[-1]]) for a,b in zip(A,last) if len(b)]); X,Y=1130+e[:,1]*np.cos(e[:,0]),1203+e[:,1]*np.sin(e[:,0])
rim=least_squares(lambda q:np.hypot((X-q[0])*(1-q[2]*.01)-(Y-q[1])*q[3]*.01,(Y-q[1])*(1+q[2]*.01)-(X-q[0])*q[3]*.01)-q[4],[1130,1203,0,0,965],loss='soft_l1').x
p=np.r_[rim[:4],0,0]; n=60; A=np.linspace(0,TAU,720,endpoint=False); R=np.arange(300,880,1.)
for _ in range(5):
    S=np.median(polar(raw,p,R,A).reshape(len(R),n,-1),2); S=S-nd.uniform_filter1d(S,31,axis=0); S/=S.std(0)+9; mid=np.median(S,1); obs=[]
    for a,b in ((330,500),(560,690),(690,850)):
        i=np.where((R>=a)&(R<b))[0]
        for j in range(n):
            c=[np.corrcoef(mid[i],S[i+k,j])[0,1] for k in range(-8,9)]; k=int(np.argmax(c))
            if c[k]>.45: obs.append(((a+b)/2,(j+.5)*TAU/n,k-8))
    o=np.array(obs,float); X,Y=warp(p,o[:,0]+o[:,2],o[:,1])
    def g(q): x,y=warp(q,o[:,0],o[:,1]); return (x-X)*np.cos(o[:,1])+(y-Y)*np.sin(o[:,1])
    p=least_squares(g,p,loss='soft_l1',f_scale=.5,x_scale=[1,1,.1,.1,.3,.3]).x
SCALE=rim[4]/22                                        # pixels per inch; the plate is published as 44 in across
print('straightened',p.round(2),'px/in',SCALE.round(1),round(time.process_time()-t0,1),flush=True)

# 2. darkness map. Closing along the ring direction fills anything narrower than WIN and leaves grooves, shadows and baffles dark, so they cancel
WIN=17; LAND=25; N=1840; x0,y0=int(p[0])-N//2,int(p[1])-N//2; im=raw[y0:y0+N,x0:x0+N]; RR=np.arange(8,900.); M=5400
Q=polar(raw,p,RR,np.arange(M)*TAU/M); clo=np.empty_like(Q); land=np.empty_like(Q); hi,lo=nd.maximum_filter1d,nd.minimum_filter1d
for i,r in enumerate(RR):
    f=lambda L:min(int(L*M/(r*TAU))|1,M//2-1); clo[i]=lo(hi(Q[i],f(WIN),mode='wrap'),f(WIN),mode='wrap'); land[i]=hi(lo(clo[i],f(LAND),mode='wrap'),f(LAND),mode='wrap')
yy,xx=np.mgrid[0:N,0:N].astype(np.float32); r_,t_=inv(xx+x0,yy+y0,p); c2=nd.map_coordinates(np.c_[clo,clo[:,:1]],[r_-8,t_*M/360],order=1,mode='nearest')
D=np.where((c2<60)|(r_>898),0,np.maximum(c2-im,0)/np.maximum(c2,60)).astype(np.float32); del xx,yy,r_,t_,c2

# 3. one round template: mean darkness of a disc less that of the ring round it
def disc(r0,r1): n=int(r1+2); d=np.hypot(*np.mgrid[-n:n+1,-n:n+1]); k=np.clip(r1+.5-d,0,1); return (k*np.clip(d-r0+.5,0,1) if r0>0 else k).astype(np.float32)
def score(D,a): d,k=disc(0,a),disc(a+1.5,a+4.5); m=(k.shape[0]-d.shape[0])//2; return oaconvolve(D,np.pad(d/d.sum(),m)-k/k.sum(),mode='same')
def peaks(s,d,lo=.05):
    y,x=np.where((s==nd.maximum_filter(s,size=5))&(s>lo)); v=s[y,x]; o=np.argsort(-v); x,y,v=x[o],y[o],v[o]; keep=np.ones(len(x),bool)
    for i,j in sorted(cKDTree(np.c_[x,y]).query_pairs(d)): keep[j]&=not keep[i]
    return x[keep],y[keep],v[keep]
G=np.mgrid[-8:9,-8:9]; g8=np.hypot(*G)<=8
def table(s,d,ox=0,oy=0):                              # x, y, score, radius, angle, dark pixels, brightness of the land under it
    x,y,v=peaks(s,d); x,y=x+ox,y+oy; r,a=inv(x+x0,y+y0,p); k=(r>12)&(r<890); x,y,v,r,a=x[k],y[k],v[k],r[k],a[k]
    area=(np.stack([D[y+b,x+c] for b,c in zip(G[0][g8],G[1][g8])],1)>.3).sum(1); return np.c_[x,y,v,r,a,area,land[np.clip((r-8).round().astype(int),0,len(RR)-1),(a*M/360).astype(int)%M]]

# 4. set size, threshold and spacing in ONE ring: third from the outside, compartment just right of the top
gx,gy=warp(p,np.array([800.,835.])[:,None],np.radians(np.arange(266,320,1.))[None]); X0,X1,Y0,Y1=[int(v) for v in (gx.min()-x0-12,gx.max()-x0+12,gy.min()-y0-12,gy.max()-y0+12)]
best=None
for a in np.arange(3,6.6,.5):
    t=table(score(D[Y0:Y1,X0:X1],a),1.5*a,X0,Y0); t=t[(abs(t[:,3]-818)<12)&(t[:,4]>272)&(t[:,4]<314)]; z=np.r_[np.sort(t[:,2])[::-1],.05]; gap=z[:-1]-z[1:]; i=int(np.argmax(gap))
    if best is None or gap[i]>best[0]:
        q=t[t[:,2]>=z[i]]; best=(gap[i],a,(z[i]+z[i+1])/2,float(np.median(cKDTree(q[:,:2]).query(q[:,:2],2)[0][:,1])),q[:,5].min()/2,len(q))
gap,a,thr,pair,amin,ncal=best; print('set in one ring: radius %.1f px, threshold %.3f (gap %.2f wide), pair spacing %.1f px, least dark area %.0f px'%(a,thr,gap,pair,amin),flush=True)

# 5. rings: circles (with a slow wobble) on which marks crowd; a mark off every ring is not counted
def basis(t,k=2): t=np.radians(t); return np.stack([np.ones_like(t)]+[f(m*t) for m in range(1,k+1) for f in (np.cos,np.sin)],1)
def hits(t,thr=thr,amin=amin): return t[(t[:,2]>thr)&(t[:,5]>=amin)&(t[:,6]>60)]
def rings(t):
    h=nd.gaussian_filter1d(np.histogram(t[:,3],np.arange(0,900))[0].astype(float),2); pk=[i for i in range(20,890) if h[i]==h[max(0,i-9):i+10].max() and h[i]>.5]; out=[]
    for r in pk:
        k=abs(t[:,3]-r)<9; c=np.array([r,0,0,0,0.])
        for w in (7,5,4):
            k=abs(t[:,3]-basis(t[:,4])@c)<w
            if k.sum()<12: break
            B=basis(t[k,4]); c=np.linalg.solve(B.T@B+np.diag([0,1,1,1,1.])*3,B.T@t[k,3]+np.array([0,0,0,0,0.]))
        near=abs(t[:,3]-basis(t[:,4])@c)<10; on=abs(t[:,3]-basis(t[:,4])@c)<5
        if on.sum()>=12 and on.sum()>=.85*near.sum() and (not out or c[0]-out[-1][0]>12): out.append(c)
    return np.array(out)
def assign(t,C): d=abs(t[:,3][:,None]-basis(t[:,4])@C.T); j=d.argmin(1); return np.where(d.min(1)<6,j,-1)
s0=score(D,a); T=table(s0,pair/2); H=hits(T); C=rings(H); J=assign(H,C); seen=np.bincount(J[J>=0],minlength=len(C))
deg=np.arange(M)*360/M; vis=np.array([(land[np.clip((basis(deg)@c-8).round().astype(int),0,len(RR)-1),np.arange(M)]>60).mean() for c in C]); filled=seen/vis
print('rings',len(C),'seen',seen.sum(),'filled along rings',filled.sum().round(),'off-ring marks',(J<0).sum(),round(time.process_time()-t0,1),flush=True)
for c,s,v,f in zip(C,seen,vis,filled): print('  r %.2f in  seen %3d  visible %.2f  filled %.0f'%(c[0]/SCALE,s,v,f))
Hon=H[J>=0]; np.savez(OUT/'marks.npz',H=Hon,off=H[J<0],C=C,x0=x0,y0=y0,T=T)

# 6. shake it
def count(t,**k): h=hits(t,**k); return int((assign(h,C)>=0).sum())
shake={'threshold x%.2f'%f:count(T,thr=thr*f) for f in (.5,.75,.9,1.1,1.25,1.5)}
shake|={'least area x%.1f'%f:count(T,amin=amin*f) for f in (.5,1.5)}; shake|={'spacing x%.2f'%f:count(table(s0,pair/2*f)) for f in (.75,1.25)}
shake|={'template x%.2f'%f:count(table(score(D,a*f),pair/2)) for f in (.75,1.25)}
for dx,dy in ((3,0),(0,3)): r,an=inv(T[:,0]+x0+dx,T[:,1]+y0+dy,p); t=T.copy(); t[:,3],t[:,4]=r,an; h=hits(t); shake['centre off by 3 px, %s'%('x' if dx else 'y')]=int((assign(h,rings(h))>=0).sum())
print(shake,round(time.process_time()-t0,1),flush=True)

# 7. how small a hole could the picture hide? plant dark spots on bare land along the rings and look for them
rng=np.random.default_rng(1965); tree=cKDTree(T[T[:,2]>.15][:,:2]); pts=[]
while len(pts)<150:
    c=C[rng.integers(len(C))]; th=rng.uniform(0,360); r=float((basis(np.array([th]))@c)[0]); x,y=warp(p,r,np.radians(th)); x,y=x-x0,y-y0
    if land[int(r-8),int(th*M/360)%M]>60 and tree.query((x,y))[0]>13 and all(np.hypot(x-u,y-v)>26 for u,v in pts): pts.append((x,y))
plant={}; bg=float(np.median(Hon[:,2])); w=np.mgrid[-14:15,-14:15].astype(float)
for d in (.05,.075,.1,.15,.2,.25):
    ok=big=0
    for x,y in pts:
        i,j=int(round(x)),int(round(y)); q=D[j-14:j+15,i-14:i+15]; b=nd.gaussian_filter(np.clip(d*SCALE/2+.5-np.hypot(w[0]-(y-j),w[1]-(x-i)),0,1),.8)*.6
        q=np.maximum(q,b); s=score(q,a)[11:18,11:18].max(); ok+=s>thr; big+=s>thr and (q[g8.nonzero()[0]+6,g8.nonzero()[1]+6]>.3).sum()>=amin
    plant['%.3f in'%d]={'marked at all':round(float(ok/len(pts)),2),'passes as a hole':round(float(big/len(pts)),2)}
sm=T[(T[:,2]>thr)&(T[:,5]<amin)&(T[:,6]>60)]; small=int((assign(sm,C)>=0).sum()); # added after the first full run: a smaller template (1.5 px, same threshold) looks for spots too small for the first one, away from counted holes
sS=score(D,1.5); x,y,v=peaks(sS,5,thr); r,th=inv(x+x0,y+y0,p); far=(cKDTree(Hon[:,:2]).query(np.c_[x,y])[0]>12)&(r>12)&(r<890); r,th=r[far],th[far]; dr=abs(r[:,None]-basis(th)@C.T).min(1)
tiny=int(((dr<9)&(land[np.clip((r-8).round().astype(int),0,len(RR)-1),(th*M/360).astype(int)%M]>60)).sum())
for d in (.05,.075,.1):
    b=nd.gaussian_filter(np.clip(d*SCALE/2+.5-np.hypot(*w),0,1),.8)*.6; ok=0
    for x,y in pts: i,j=int(round(x)),int(round(y)); q=np.maximum(D[j-14:j+15,i-14:i+15],b); ok+=score(q,1.5)[12:17,12:17].max()>thr
    plant['%.3f in'%d]['found by the small template']=round(float(ok/len(pts)),2)
print(plant,'tiny',tiny,'small marks on lands',small,round(time.process_time()-t0,1))

# 8. twelve random patches for an eye check, three inches wide
img=Image.fromarray(im.clip(0,255).astype('uint8')); rng=np.random.default_rng(12); W=132; sheet=[Image.new('RGB',(3*W*3+20,2*W*3+10)) for _ in range(2)]; patches=[]
while len(patches)<12:
    r,th=878*np.sqrt(rng.random()),rng.uniform(0,TAU); x,y=int(p[0]-x0+r*np.cos(th))-W//2,int(p[1]-y0+r*np.sin(th))-W//2
    if min(x,y)<0 or max(x,y)>N-W: continue
    c=img.crop((x,y,x+W,y+W)).resize((W*3,W*3),3).convert('RGB'); d=ImageDraw.Draw(c); k=(Hon[:,0]>=x)&(Hon[:,0]<x+W)&(Hon[:,1]>=y)&(Hon[:,1]<y+W)
    for u,v in Hon[k][:,:2]: d.ellipse([(u-x+.5)*3-4,(v-y+.5)*3-4,(u-x+.5)*3+4,(v-y+.5)*3+4],outline=(255,40,0),width=2)
    n=len(patches); sheet[n//6].paste(c,((n%3)*(W*3+10),(n%6)//3*(W*3+10))); patches.append(dict(x=x,y=y,marks=int(k.sum())))
[s.save(OUT/('patch%d.png'%i)) for i,s in enumerate(sheet)]

# entered by hand after looking at the twelve patches: false marks (a shadow on a baffle wall, two slotted screws, one hole marked twice) and holes with no mark
EYE=dict(marks=201,false=4,missed=1); assert sum(q['marks'] for q in patches)==EYE['marks']
fix=seen.sum()*(1+(EYE['missed']-EYE['false'])/EYE['marks']); sd=seen.sum()*np.sqrt(EYE['missed']+EYE['false'])/EYE['marks']
LEN=sum(TAU*c[0]/SCALE for c in C)
res=dict(photograph='1DB21-8/12/65/C1A',px_per_inch=round(SCALE,1),set_in_one_ring=dict(ring='third from outside, compartment right of top',radius_px=a,threshold=round(float(thr),3),gap=round(float(gap),3),pair_px=round(pair,1),least_dark_px=float(amin)),
 rings=[dict(radius_in=round(float(c[0]/SCALE),2),seen=int(s),visible=round(float(v),3),filled=round(float(f),1)) for c,s,v,f in zip(C,seen,vis,filled)],
 seen=int(seen.sum()),filled_along_rings=round(float(filled.sum())),eye_check=EYE,corrected=round(float(fix)),corrected_two_sigma=round(float(2*sd)),off_ring_marks=int((J<0).sum()),shake=shake,planted=plant,small_marks_on_lands=small,spots_found_by_small_template=tiny,
 ring_length_in=round(float(LEN)),mean_spacing_if_6300_in=round(float(LEN/6300),2),patches=patches,cpu_s=round(time.process_time()-t0,1))
(HERE/'result.json').write_text(json.dumps(res,indent=1)); print({k:res[k] for k in ('seen','corrected','corrected_two_sigma','filled_along_rings','ring_length_in','mean_spacing_if_6300_in','cpu_s')},[q['marks'] for q in patches])
