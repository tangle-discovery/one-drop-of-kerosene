"""See what the drop sees, without a GPU: python cad/ride_look.py <out.png> [stage[:fraction] ...]
The wheels are turned to the drop's own instant. Magenta = a surface seen from behind."""
import sys,json,math,os,struct
import numpy as np
from numba import njit
from PIL import Image,ImageDraw
H=os.path.dirname(os.path.abspath(__file__))
def load(fn):
    b=open(fn,'rb').read(); n=struct.unpack('<I',b[12:16])[0]; g=json.loads(b[20:20+n]); B=b[28+n:]
    def acc(i):
        a=g['accessors'][i]; v=g['bufferViews'][a['bufferView']]; t={5120:'i1',5123:'u2',5125:'u4',5126:'f4'}[a['componentType']]; c={'VEC3':3,'SCALAR':1}[a['type']]; it=np.dtype(t).itemsize; st=v.get('byteStride',c*it)
        r=np.ndarray((a['count'],c),t,B,v['byteOffset'],(st,it)).astype(float); return r/{'i1':127,'u2':65535}[t] if a.get('normalized') else r
    out={}
    for i in g['scenes'][0]['nodes']:
        nd=g['nodes'][i]; V=[]
        for c in nd['children']:
            e=g['nodes'][c]; pr=g['meshes'][e['mesh']]['primitives'][0]; P=acc(pr['attributes']['POSITION']); N=acc(pr['attributes']['NORMAL']); T=acc(pr['indices']).astype(int).reshape(-1,3); P=P*np.array(e.get('scale',[1,1,1]))
            if 'rotation' in e: a=2*math.atan2(e['rotation'][2],e['rotation'][3]); R=np.array([[math.cos(a),-math.sin(a),0],[math.sin(a),math.cos(a),0],[0,0,1]]); P=P@R.T; N=N@R.T
            V.append((P+np.array(e.get('translation',[0,0,0])),N,T))
        out[nd['name']]=(V,g['materials'][g['meshes'][g['nodes'][nd['children'][0]]['mesh']]['primitives'][0]['material']]['pbrMetallicRoughness']['baseColorFactor'][:3])
    return out
@njit(cache=True)
def rast(P,N,C,W,f,near,img,zb,lr):
    for k in range(len(P)):
        poly=np.zeros((4,6)); m=0
        for i in range(3):
            j=(i+1)%3; a,b=P[k,i,2],P[k,j,2]
            if a>near:
                poly[m,:3]=P[k,i]; poly[m,3:]=N[k,i]; m+=1
            if (a>near)!=(b>near):
                t=(near-a)/(b-a); poly[m,:3]=P[k,i]+t*(P[k,j]-P[k,i]); poly[m,3:]=N[k,i]+t*(N[k,j]-N[k,i]); m+=1
        for q in range(1,m-1):
            A,B,E=poly[0],poly[q],poly[q+1]; iz=np.array([1/A[2],1/B[2],1/E[2]]); x=np.array([A[0]*iz[0],B[0]*iz[1],E[0]*iz[2]])*f+W/2; y=W/2-np.array([A[1]*iz[0],B[1]*iz[1],E[1]*iz[2]])*f
            de=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])
            if abs(de)<1e-9: continue
            for j in range(int(max(0.,y.min())),int(min(W-1.,y.max()+1))+1):
                for i in range(int(max(0.,x.min())),int(min(W-1.,x.max()+1))+1):
                    u=((i-x[0])*(y[2]-y[0])-(x[2]-x[0])*(j-y[0]))/de; v=((x[1]-x[0])*(j-y[0])-(i-x[0])*(y[1]-y[0]))/de
                    if u<0 or v<0 or u+v>1: continue
                    w0=(1-u-v)*iz[0]; w1=u*iz[1]; w2=v*iz[2]; z=1/(w0+w1+w2)
                    if z>=zb[j,i]: continue
                    zb[j,i]=z; n=(A*w0+B*w1+E*w2)*z; nn=n[3:]/(np.sqrt((n[3:]**2).sum())+1e-9); p=n[:3]; d=np.sqrt((p**2).sum()); c=-(nn*p).sum()/d; L=1/(1+(d/lr)**2)
                    if c<-.05: img[j,i,0]=.35; img[j,i,1]=0; img[j,i,2]=.3; continue
                    for h in range(3): img[j,i,h]=C[k,h]*(.10+.9*max(c,0.))*L*.95+.25*max(c,0.)**24*L+.012
def look(G,J,k,ahead=2.5,size=520,fov=85):
    Q=np.array(J['points']); R=J['radius_m']; rot=J['rotating']; e=Q[k]; r=max(R[k],.003); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]; s=J['stage'][k]
    if L[k]+ahead*r<L[-1]: t=np.array([np.interp(L[k]+ahead*r,L,Q[:,i]) for i in range(3)])
    else: t=e+(Q[-1]-Q[-4])
    w=t-e; w/=np.linalg.norm(w); up=np.array([0,0,1.]) if abs(w[2])<.9 else np.array([1.,0,0]); x=np.cross(w,up); x/=np.linalg.norm(x); y=np.cross(x,w); M=np.stack([x,y,w],1); ang=rot['shaft_angle_at_t0']; ax=np.array([rot['axis_xy'][0],0,0])
    if s in('inducer','impeller'):
        q=np.array([np.hypot(e[0]-ax[0],e[1]),e[2]]); i=np.argmin(np.hypot(np.array(rot['r'])-q[0],np.array(rot['z'])-q[1])); ang=math.atan2(e[1],e[0]-ax[0])-rot['theta_rel'][i]
    W=size*2; img=np.zeros((W,W,3)); zb=np.full((W,W),1e9); ca,sa=math.cos(ang),math.sin(ang); Z=np.array([[ca,-sa,0],[sa,ca,0],[0,0,1]])
    for nm,(ms,c) in G.items():
        for P,N,T in ms:
            if nm in('fuel-inducer-in','fuel-impeller-in'): P=(P-ax)@Z.T+ax; N=N@Z.T
            V=(P-e)@M; rast(V[T],(N@M)[T],np.repeat(np.array([c])**.6,len(T),0),W,W/2/math.tan(math.radians(fov/2)),r*.03,img,zb,max(r*9,.05))
    im=Image.fromarray((np.clip(img,0,1)**(1/2.2)*255).astype('u1')).resize((size,size),Image.LANCZOS); ImageDraw.Draw(im).text((8,6),f"{J['detail'][k]}  {k}",fill=(255,255,255)); return im
if __name__=='__main__':
    G=load(H+'/out/ride_web.glb'); J=[q for q in json.load(open(H+'/out/paths.json')) if q['id']=='drop'][0]; S=J['detail']; O=[]
    for a in sys.argv[2:]:
        s,_,f=a.partition(':'); i=[int(s)] if s.isdigit() else [k for k,x in enumerate(S) if x==s]; O.append(look(G,J,i[int(float(f or .5)*(len(i)-1))]))
    n=min(4,len(O)); m=-(-len(O)//n); im=Image.new('RGB',(520*n,520*m))
    for i,o in enumerate(O): im.paste(o,(520*(i%n),520*(i//n)))
    im.save(sys.argv[1])
