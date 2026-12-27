#!/usr/bin/env python
"""Fast look at the GLB without a GPU: python cad/look.py <glb> <out.png> <view> [cut] [hide=a,b] [only=a,b] [size=900]
A z-buffer in numba. With cut, everything at y<0 is discarded per pixel and the inside faces are tinted, so a section reads."""
import sys,json,struct,math,numpy as np
from numba import njit
from PIL import Image
def load(fn,hide=(),only=()):
    b=open(fn,'rb').read(); n=struct.unpack('<I',b[12:16])[0]; g=json.loads(b[20:20+n]); D=b[28+n:]
    T={5123:'<u2',5125:'<u4',5126:'<f4',5120:'i1'}; K={'VEC3':3,'SCALAR':1}
    def acc(i):
        a=g['accessors'][i]; v=g['bufferViews'][a['bufferView']]; dt=np.dtype(T[a['componentType']]); k=K[a['type']]; st=v.get('byteStride',dt.itemsize*k)//dt.itemsize
        q=np.frombuffer(D,dt,a['count']*st if st else 0,v['byteOffset']).reshape(a['count'],st)[:,:k]
        return q.astype(float)/{5123:65535,5120:127}[a['componentType']] if a.get('normalized') else q
    P,N,C=[],[],[]
    def rot(q,v):
        x,y,z,w=q; u=np.array([x,y,z]); return v+2*np.cross(u,np.cross(u,v)+w*v)
    for r in g['scenes'][0]['nodes']:
        nd=g['nodes'][r]; nm=nd['name']
        if nm in hide or (only and nm not in only): continue
        for c in [r]+nd.get('children',[]):
            x=g['nodes'][c]
            if 'mesh' not in x: continue
            p=g['meshes'][x['mesh']]['primitives'][0]; v=acc(p['attributes']['POSITION']).astype(float)*np.array(x.get('scale',[1,1,1])); n_=acc(p['attributes']['NORMAL'])
            if 'rotation' in x: v=rot(x['rotation'],v); n_=rot(x['rotation'],n_)
            v=v+np.array(x.get('translation',[0,0,0])); i=acc(p['indices']).ravel().astype(int)
            col=np.array(g['materials'][p['material']]['pbrMetallicRoughness']['baseColorFactor'][:3])**(1/2.2)
            P.append(v[i].reshape(-1,3,3)); N.append(n_[i].reshape(-1,3,3)); C.append(np.repeat(col[None],len(i)//3,0))
    return np.concatenate(P),np.concatenate(N),np.concatenate(C)
@njit(cache=True)
def rast(S,W,N,C,H,Wd,img,zb,cut,L,view):
    for t in range(len(S)):
        x0,y0,x1,y1,x2,y2=S[t,0,0],S[t,0,1],S[t,1,0],S[t,1,1],S[t,2,0],S[t,2,1]
        d=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
        if abs(d)<1e-9: continue
        a,b=max(0,int(min(x0,x1,x2))),min(Wd-1,int(max(x0,x1,x2))+1); c,e=max(0,int(min(y0,y1,y2))),min(H-1,int(max(y0,y1,y2))+1)
        for j in range(c,e+1):
            for i in range(a,b+1):
                px,py=i+.5,j+.5
                w1=((px-x0)*(y2-y0)-(x2-x0)*(py-y0))/d; w2=((x1-x0)*(py-y0)-(px-x0)*(y1-y0))/d; w0=1-w1-w2
                if w0<-1e-6 or w1<-1e-6 or w2<-1e-6: continue
                z=w0*S[t,0,2]+w1*S[t,1,2]+w2*S[t,2,2]
                if z<=zb[j,i]: continue
                if cut and w0*W[t,0]+w1*W[t,1]+w2*W[t,2]<0: continue
                nx=w0*N[t,0,0]+w1*N[t,1,0]+w2*N[t,2,0]; ny=w0*N[t,0,1]+w1*N[t,1,1]+w2*N[t,2,1]; nz=w0*N[t,0,2]+w1*N[t,1,2]+w2*N[t,2,2]
                zb[j,i]=z; f=nx*view[0]+ny*view[1]+nz*view[2]
                if cut and f<0: img[j,i,0]=.80; img[j,i,1]=.22; img[j,i,2]=.16; continue
                if f<0: nx,ny,nz=-nx,-ny,-nz
                k=.32+.62*max(0,nx*L[0]+ny*L[1]+nz*L[2])+.16*abs(f)
                for q in range(3): img[j,i,q]=min(1,C[t,q]*k)
V={'side':((0,-1,0),(.05,0,-1.15),6.0),'back':((0,1,0),(.05,0,-1.15),6.0),'iso':((.75,-1,.45),(.1,0,-1.25),6.2),'iso2':((.75,1,.45),(.1,0,-1.25),6.2),'pump':((1,0,0),(0,0,-1.15),6.0),'far':((-1,-.5,.4),(0,0,-1.2),6.2),'front':((0,0,1),(0,0,0),4.0),'aft':((0,0,-1),(0,0,0),4.0),
 'top':((.9,-1,.75),(.6,0,.7),2.9),'top2':((.9,1,.75),(.6,0,.7),2.9),'tp':((0,-1,0),(1.27,0,.72),1.75),'head':((0,-1,0),(0,0,1.0),1.9),'joint':((0,-1,0),(1.42,0,-2.15),1.0),'press':((.55,-.75,.62),(.1,0,-1.1),6.0)}
def shot(G,view,cut=False,size=900,ss=2):
    P,N,C=G; d,t,h=V[view]; d=np.array(d,float); d/=np.linalg.norm(d); up=np.array([1.,0,0]) if abs(d[2])>.99 else np.array([0,0,1.]); r=np.cross(up,d); r/=np.linalg.norm(r); u=np.cross(d,r)
    H=size*ss; Wd=int(H*.85); k=H/h; Q=P-np.array(t); S=np.stack([Q@r*k+Wd/2,H/2-Q@u*k,Q@d],-1)
    img=np.full((H,Wd,3),.965); zb=np.full((H,Wd),-1e9); L=d*.55+u*.62-r*.5; L/=np.linalg.norm(L)
    rast(S,P[:,:,1].copy(),N.astype(float),C.astype(float),H,Wd,img,zb,cut,L,d)
    e=np.abs(np.diff(zb,axis=0,prepend=zb[:1]))+np.abs(np.diff(zb,axis=1,prepend=zb[:,:1])); img[(e>.03)]*=.45     # depth edges
    im=Image.fromarray((img*255).clip(0,255).astype('u1')); return im.resize((Wd//ss,H//ss),Image.LANCZOS)
if __name__=='__main__':
    a=sys.argv; o={x.split('=')[0]:x.split('=')[1] for x in a[4:] if '=' in x}; G=load(a[1],o.get('hide','').split(','),[x for x in o.get('only','').split(',') if x])
    ims=[shot(G,v.replace('+cut',''),'cut' in a[4:] or v.endswith('+cut'),int(o.get('size',900))) for v in a[3].split(',')]
    W=Image.new('RGB',(sum(i.width for i in ims),ims[0].height)); x=0
    for i in ims: W.paste(i,(x,0)); x+=i.width
    W.save(a[2])
