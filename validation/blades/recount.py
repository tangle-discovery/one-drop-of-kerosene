"""How many blades on the second turbine wheel? A count that nobody makes by eye.
Straighten the photograph with the 16 bolt holes, unroll the rim, ask which whole number of teeth per turn repeats most strongly.
Photo: F1-2013-0046-2B.JPG in NIST data set 10.18434/mds2-2851 (not reproduced here)."""
import sys, json, pathlib
import numpy as np
from PIL import Image, ImageOps
from scipy.ndimage import map_coordinates, gaussian_filter1d
from scipy.optimize import least_squares, minimize
P=pathlib.Path(sys.argv[1])
im=np.asarray(ImageOps.exif_transpose(Image.open(P)).convert('L'),float); S=im.shape[1]/1600
# bolt holes read on the photo at 1600 px wide, clockwise; the one under the yellow tag (index 5) is skipped
B={0:(717,253),1:(810,244),2:(901,267),3:(977,320),4:(1028,395),6:(1020,577),7:(954,655),8:(858,705),9:(750,714),10:(650,685),11:(570,620),12:(529,535),13:(529,442),14:(566,359),15:(631,292)}
th=np.array([2*np.pi*k/16 for k in B]); uv=np.array(list(B.values()),float)
def H(p,x,y): w=p[6]*x+p[7]*y+1; return (p[0]*x+p[1]*y+p[2])/w,(p[3]*x+p[4]*y+p[5])/w
f=least_squares(lambda p:(np.array(H(p,np.cos(th),np.sin(th))).T-uv).ravel(),[-90,240,787,-240,-90,480,0,0]); hp=f.x
res=float(np.sqrt(np.mean(f.fun**2)))
A=np.linspace(0,2*np.pi,8192,endpoint=False)
def strip(cx,cy,R,n=9,w=.012):
    r=R*(1+np.linspace(-w,w,n))[:,None]; X,Y=H(hp,cx+r*np.cos(A),cy+r*np.sin(A)); return map_coordinates(im,[Y*S,X*S],order=1,mode='nearest')
def spec(s):
    s=s-gaussian_filter1d(s,60,axis=1,mode='wrap'); s/=np.sqrt(gaussian_filter1d(s*s,150,axis=1,mode='wrap'))+4; return (np.abs(np.fft.rfft(s,axis=1))**2).sum(0)
out={}
if __name__=='__main__':
    print(f'bolt fit: {res:.2f} px rms at 1600 px wide')
    X,Y=np.array([292,1282,800,800]),np.array([540,540,67,985])
    # coarse look: which radius holds the teeth
    best=[]
    for R in np.linspace(1.75,2.05,61):
        q=spec(strip(0,0,R)); k=80+int(np.argmax(q[80:141])); best.append((q[k]/q[80:141].mean(),R,k))
    best.sort(reverse=True); print('strongest radii (ratio, radius, count):',[(round(a,1),round(b,3),c) for a,b,c in best[:10]])
    # margin over the rival counts at the strongest radius, and four quarter-rims on their own
    s=strip(0,0,best[0][1]); q=spec(s); rel={k:round(float(q[k]/q[best[0][2]]),4) for k in (105,106,107,108,109,110,111,112)}
    print('power against the winner:',rel); quarters=[]
    z=s-gaussian_filter1d(s,60,axis=1,mode='wrap'); N=np.arange(80,141,.05)
    for i in range(4):
        a=slice(i*2048,(i+1)*2048); w=np.hanning(2048); e=np.exp(-1j*np.outer(N,A[a])); pw=(np.abs((z[:,a]*w)@e.T)**2).sum(0); quarters.append(round(float(N[pw.argmax()]),1))
    print('teeth per full turn, from each quarter of the rim alone:',quarters)
    json.dump(dict(photo='F1-2013-0046-2B.JPG, NIST data set 10.18434/mds2-2851',bolt_fit_px_rms=round(res,2),count=best[0][2],radii_agreeing=sum(c==best[0][2] for _,_,c in best[:20]),of=20,power_relative=rel,quarters=quarters,published={'Saturn V News Reference 1968':107,'NASA SP-8110 1974':109}),open(pathlib.Path(__file__).parent/'result.json','w'),indent=1)
    sys.exit(best[0][2]!=109)
