#!/usr/bin/env python
"""Fast picture without Blender (z-buffer): python see.py gasgen[,ducts] out.png [view=iso] [size=800] [cut=y:0] [with=chamber,dome] [zoom=1] [at=x,y,z] [span=mm] [min=mm: leave out pieces smaller than this]
views: hero side back pump far top bottom iso iso2, or view=dx,dy,dz (direction from the part to the eye). `with` modules are drawn grey. cut=y:0 removes everything on the -y side of y=0 (x: and z: too; a minus, -y:0, keeps the other side)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'cad'))
import numpy as np; from PIL import Image; import kit; import math
C=dict(cast=(.66,.67,.68),machined=(.78,.79,.80),ground=(.86,.87,.88),steel=(.50,.52,.54),bolt=(.42,.42,.43),tube_inconel=(.70,.58,.42),braze=(.60,.50,.36),hot=(.55,.46,.40),shingle=(.56,.53,.50),copper=(.78,.45,.26),bronze=(.66,.50,.28),stainless=(.72,.73,.74),aluminium=(.74,.76,.78),painted_grey=(.45,.48,.50),painted_white=(.88,.88,.85),red=(.75,.12,.08),rubber=(.10,.10,.10),teflon=(.90,.90,.86),braid=(.60,.61,.62),cable=(.09,.09,.10),cable_tan=(.62,.48,.30),tape=(.80,.76,.62),connector=(.36,.38,.24),foil=(.80,.80,.80),cloth=(.70,.62,.48),plate=(.82,.82,.80),glass=(.6,.75,.75),ceramic=(.9,.88,.82),gold=(.83,.66,.3),boot=(.62,.16,.06),painted_blue=(.38,.43,.52),black_steel=(.14,.14,.15),silver_paint=(.66,.67,.69),pump_cast=(.42,.43,.47),white_wrap=(.86,.85,.80),stencil=(.04,.04,.04),structural=(.42,.44,.45),galvanised=(.62,.64,.65),corrugated=(.55,.57,.56),fire_red=(.7,.1,.07),yellow_paint=(.85,.65,.1),deck=(.5,.48,.44),lamp=(1,1,.9),rope=(.2,.18,.15))
W=dict(hero=(.766,-.643,-.12),side=(0,-1,0),back=(0,1,0),pump=(1,0,0),far=(-1,-.45,.3),top=(.25,-.25,1),bottom=(.3,-.4,-1),iso=(.75,-1,.45),iso2=(.75,1,.45))
from numba import njit
@njit(cache=True)
def draw(V,F,M,col,R,c,k,H,img,zb,L,cut,cs,ca,cq,xs,ys):
    n=len(V)
    for a in range(len(M)):
        A=M[a]; p=np.empty((n,3)); w=np.empty(n)
        for i in range(n):
            x=A[0,0]*V[i,0]+A[0,1]*V[i,1]+A[0,2]*V[i,2]+A[0,3]; y=A[1,0]*V[i,0]+A[1,1]*V[i,1]+A[1,2]*V[i,2]+A[1,3]; z=A[2,0]*V[i,0]+A[2,1]*V[i,1]+A[2,2]*V[i,2]+A[2,3]
            w[i]=cs*((x,y,z)[ca]-cq) if cut else 1.; x-=c[0]; y-=c[1]; z-=c[2]; p[i,0]=H/2+k*(R[0,0]*x+R[0,1]*y+R[0,2]*z); p[i,1]=H/2-k*(R[1,0]*x+R[1,1]*y+R[1,2]*z); p[i,2]=R[2,0]*x+R[2,1]*y+R[2,2]*z
        if p[:,0].max()<0 or p[:,1].max()<0 or p[:,0].min()>H or p[:,1].min()>H: continue
        for t in range(len(F)):
            f=F[t]; x0,y0,z0=p[f[0],0],p[f[0],1],p[f[0],2]; x1,y1,z1=p[f[1],0],p[f[1],1],p[f[1],2]; x2,y2,z2=p[f[2],0],p[f[2],1],p[f[2],2]; d=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
            if d>=-1e-9 and not cut: continue
            if abs(d)<1e-9: continue
            i0,i1=max(0,int(min(x0,x1,x2))),min(H-1,int(max(x0,x1,x2))+1); j0,j1=max(0,int(min(y0,y1,y2))),min(H-1,int(max(y0,y1,y2))+1)
            if i0>i1 or j0>j1: continue
            ux,uy,uz=(x1-x0)/k,-(y1-y0)/k,z1-z0; vx,vy,vz=(x2-x0)/k,-(y2-y0)/k,z2-z0; nx,ny,nz=uy*vz-uz*vy,uz*vx-ux*vz,ux*vy-uy*vx; q=math.sqrt(nx*nx+ny*ny+nz*nz)+1e-30; sh=.32+.62*max(0.,(nx*L[0]+ny*L[1]+nz*L[2])/q)+.16*abs(nz)/q
            for j in range(j0,j1+1):
                for i in range(i0,i1+1):
                    px,py=i+.5,j+.5; w1=((px-x0)*(y2-y0)-(x2-x0)*(py-y0))/d; w2=((x1-x0)*(py-y0)-(px-x0)*(y1-y0))/d; w0=1-w1-w2
                    if w0<-1e-6 or w1<-1e-6 or w2<-1e-6: continue
                    z=w0*z0+w1*z1+w2*z2
                    if z<=zb[j,i]: continue
                    if cut and w0*w[f[0]]+w1*w[f[1]]+w2*w[f[2]]<0: continue
                    zb[j,i]=z
                    if d>0: img[j,i,0]=.80; img[j,i,1]=.22; img[j,i,2]=.16
                    else:
                        for g in range(3): img[j,i,g]=min(1.,col[g]*sh)
def tris(names,grey=(),small=0):
    return [(v.astype(float),f.astype(np.int64),M.astype(float),np.array((.60,.62,.66) if n in grey else C[mat],float)) for n in list(names)+list(grey) for name,v,f,mat,M in kit.load(n)[0] if np.ptp(v,0).max()>=small]
def shot(G,view='iso',size=800,cut=None,centre=None,span=None,zoom=1):
    d=np.array(W[view] if view in W else [float(x) for x in view.split(',')],float); d/=np.linalg.norm(d); up=np.array([1.,0,0]) if abs(d[2])>.97 else np.array([0,0,1.]); r=np.cross(up,d); r/=np.linalg.norm(r); u=np.cross(d,r); R=np.array([r,u,d])
    if centre is None or not span:
        B=[]
        for v,f,M,_ in G: b=np.array([[x,y,z,1.] for x in(v[:,0].min(),v[:,0].max()) for y in(v[:,1].min(),v[:,1].max()) for z in(v[:,2].min(),v[:,2].max())]); B.append((M[:,:3]@b.T).transpose(0,2,1).reshape(-1,3))
        B=np.concatenate(B)
    c=np.array(centre,float) if centre is not None else (B.min(0)+B.max(0))/2; h=span or max(np.ptp((B-c)@r),np.ptp((B-c)@u))*1.04; h/=zoom; H=size*2; k=H/h; img=np.full((H,H,3),.93); zb=np.full((H,H),-1e9); L=np.array([-.5,.62,.55]); L/=np.linalg.norm(L); ca,cs,cq=0,1.,0.
    if cut: a,q=cut.split(':'); cs=-1. if a[0]=='-' else 1.; ca='xyz'.index(a[-1]); cq=float(q)
    for v,f,M,col in G: draw(v,f,M,col,R,c,k,H,img,zb,L,bool(cut),cs,ca,cq,0,0)
    g=np.abs(np.diff(zb,axis=0,prepend=zb[:1]))+np.abs(np.diff(zb,axis=1,prepend=zb[:,:1])); img[g>h*.004]*=.5; return Image.fromarray((np.sqrt(img)*255).clip(0,255).astype('u1')).resize((size,size),Image.LANCZOS)
if __name__=='__main__':
    o=dict(x.split('=',1) for x in sys.argv[3:]); names=kit.modules() if sys.argv[1]=='all' else sys.argv[1].split(','); G=tris(names,[x for x in o.get('with','').split(',') if x and x in kit.modules()],float(o.get('min',0))); vs=o.get('view','iso').split('+'); ims=[shot(G,v,int(o.get('size',800)),o.get('cut'),[float(x) for x in o['at'].split(',')] if 'at' in o else None,float(o['span']) if 'span' in o else None,float(o.get('zoom',1))) for v in vs]; J=Image.new('RGB',(sum(i.width for i in ims),ims[0].height)); x=0
    for i in ims: J.paste(i,(x,0)); x+=i.width
    J.save(sys.argv[2])
