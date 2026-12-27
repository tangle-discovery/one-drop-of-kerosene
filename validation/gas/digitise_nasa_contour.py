"""Digitise the F-1 inner wall from NASA's 1993 CFD mesh plot (J. Ruf, MSFC, NTRS 19950017010, page 1441) -> nasa1993_contour.csv
usage: python digitise_nasa_contour.py 19950017010.pdf
Scales: the plot has no axes. Axial scale from the published throat-to-exit length (spec z_exit). Radial scale and offset from two radii, throat and 16:1 exit;
the chamber radius and the 10:1 tube end are then independent checks (printed below)."""
import sys,os,csv,numpy as np,pymupdf
from scipy.signal import savgol_filter
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..')); import spec
d=pymupdf.open(sys.argv[1]); p=d[6]; p.set_rotation((p.rotation+90)%360); k=300/72; pm=p.get_pixmap(dpi=300,colorspace=pymupdf.csGRAY); a=np.frombuffer(pm.samples,np.uint8).reshape(pm.height,pm.width)<128
s=300/130; box=a[int(240*s):int(650*s),int(180*s):int(1215*s)]; H=box.shape[0]; cols=np.where(box[:, :].sum(0)>40)[0]
top=np.array([np.argmax(np.convolve(box[:,c],np.ones(12),'valid')>=11) for c in cols]).astype(float); x=cols.astype(float)
bot=np.array([H-1-np.argmax(box[::-1,c]) for c in cols]).astype(float); A=np.polyfit(x[20:-20],bot[20:-20],1); g=np.polyfit(x[20:-20][np.abs(bot[20:-20]-np.polyval(A,x[20:-20]))<4],bot[20:-20][np.abs(bot[20:-20]-np.polyval(A,x[20:-20]))<4],1)
h=(np.polyval(g,x)-top); th=np.arctan(-g[0]); h=savgol_filter(h,31,2); it=np.argmin(h[:len(h)*3//4]); it=int(np.mean(np.where(h[:len(h)*3//4]<h[it]+.6)[0])); ie=int(np.where(h>h.max()-6)[0].max())-6; x,h,top,bot=x[:ie+1],h[:ie+1],top[:ie+1],bot[:ie+1]
sx=-spec.v('z_exit')/(x[ie]-x[it]); rt,re=spec.r_eps(1)/spec.IN,spec.r_eps(16)/spec.IN; b=(re-rt)/(h[ie]-h[it]); R=rt+b*(h-h[it]); X=(x-x[it])*sx
if '-v' in sys.argv: print(len(x),it,ie,th,[(int(x[i]),int(top[i]),int(bot[i]),round(float(h[i]),1)) for i in range(0,len(x),len(x)//40)],g)
print(f'axial scale {sx:.4f} in/px, radial {b:.4f} in/px (ratio {b/sx:.3f}; 1 expected of an undistorted plot), 1 px = {b:.2f} in')
print('chamber radius',np.median(R[(X<-20)&(X>-35)]).round(2),'in against 19.5 (39 in face)')
sl=np.degrees(np.arctan(np.gradient(savgol_filter(R,61,2),X))); j=np.where((X>70)&(X<100))[0]; q=j[np.argmax(sl[j])]
print('slot step at',X[q].round(1),'in; radius just before',np.interp(X[q]-4,X,R).round(2),'in against 10:1 =',round(spec.r_eps(10)/spec.IN,2))
for e in (3,5,10): print('area ratio',e,'at x =',np.interp(spec.r_eps(e)/spec.IN,R[it:],X[it:]).round(1),'in')
for v in (5,10,20,30,45,60,75,100,120,140): print(v,'in: r',np.interp(v,X,R).round(2),'slope',np.interp(v,X,sl).round(1))
with open(HERE+'/nasa1993_contour.csv','w') as f:
    w=csv.writer(f); w.writerow(['x_in_downstream_of_throat','r_in']); [w.writerow([round(float(u),2),round(float(v),2)]) for u,v in zip(X[::6],R[::6])]
