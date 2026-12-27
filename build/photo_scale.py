"""Single-view metrology of the bare F-1 thrust chamber photograph.
Image: heroicrelics.org f-1-thrust-chamber-bare.jpg (De Carlo 1965, p4), 3909x5197 px (not redistributed here).
Model: pinhole, vertical film plane, engine axis vertical. Each horizontal ring of radius R at height h gives
three pixel readings: silhouette half-width, height of its nearest (front) point, height of its silhouette point.
  half = f R/sqrt(D^2-R^2);  y_front = y0 - f h/(D-R);  y_side = y0 - f h/(D-R^2/D)
Unknown: f/D, D, y0 and each ring's R,h. Scale comes from one published number: the 10:1 inner diameter 110.6 in
(throat area 961.4 in2, R-3896-1 p207) plus one tube (about 1.0 in) each side at the tube ends.
Run: python build/photo_scale.py"""
import numpy as np
from scipy.optimize import least_squares
rng=np.random.default_rng(1967)
# name: (half width px, y_front px, y_side px) read by eye on 1.27x-2.5x crops; reading error about 8 px, side heights 20 px
R10=np.sqrt(961.4*10/np.pi)+1.0
rings={'top of chamber body':(616,188,403),'jacket flange, upper':(661,906,1081),'jacket flange, lower':(657,1214,1385),
       'bell start (dark jacket edge)':(630,1693,1797),'splice (3:1) band':(None,2285,None),
       'tube ends (10:1)':(1688,4557,4289),'exhaust flame-shield rim':(1798,4678,4382)}
names=list(rings)
def model(p):
    k,D,y0=p[:3]; f=k*D; out={}
    for i,n in enumerate(names):
        R,h=p[3+2*i],p[4+2*i]
        out[n]=(f*R/np.sqrt(D*D-R*R), y0-f*h/(D-R), y0-f*h/(D-R*R/D))
    return out
def fit(obs,R10=R10,Rs=np.sqrt(961.4*3/np.pi)+1.3):
    def res(p):
        m=model(p); r=[]
        for n in names:
            for o,c,s in zip(obs[n],m[n],(8,8,20)):
                if o is not None: r.append((c-o)/s)
        r.append((p[3+2*names.index('tube ends (10:1)')]-R10)/.3)
        r.append((p[3+2*names.index('splice (3:1) band')]-(Rs or 31.6))/(.7 if Rs else 3))
        return r
    p0=[29,400,2800]+sum([[21,75],[22,60],[22,50],[22,38],[31.6,18],[56,-52],[60,-56]],[])
    return least_squares(res,p0,x_scale=np.abs(p0))
if __name__=='__main__':
    s=fit(rings); p=s.x; print('scale px/in %.2f  camera distance %.0f in  horizon y %.0f  chi2 %.1f (dof %d)'%(p[0],p[1],p[2],2*s.cost,len(s.fun)-len(p)))
    def lens(p):
        h={n:p[4+2*i] for i,n in enumerate(names)}; R={n:p[3+2*i] for i,n in enumerate(names)}
        return dict(splice_to_10=h['splice (3:1) band']-h['tube ends (10:1)'], throat_to_10=30+h['splice (3:1) band']-h['tube ends (10:1)'],
          throat_to_bellstart=30-(h['bell start (dark jacket edge)']-h['splice (3:1) band']),
          bellstart_to_10=h['bell start (dark jacket edge)']-h['tube ends (10:1)'],
          jacket_flange_dia=2*R['jacket flange, lower'], bellstart_dia=2*R['bell start (dark jacket edge)'],
          rim_dia=2*R['exhaust flame-shield rim'], top_to_bellstart=h['top of chamber body']-h['bell start (dark jacket edge)'], top_dia=2*R['top of chamber body'], top_to_throat=h['top of chamber body']-h['splice (3:1) band']-30, flange_spacing=h['jacket flange, upper']-h['jacket flange, lower'])
    base=lens(p); mc=[]
    for _ in range(300):
        o={n:tuple(None if v is None else v+rng.normal(0,sg) for v,sg in zip(t,(8,8,20))) for n,t in rings.items()}
        mc.append(lens(fit(o,R10+rng.normal(0,.3),np.sqrt(961.4*3/np.pi)+1.3+rng.normal(0,.7)).x))
    f2=fit(rings,Rs=None); print('without the 3:1 diameter constraint:',{k:round(v,1) for k,v in lens(f2.x).items() if k in('top_to_bellstart','bellstart_to_10','jacket_flange_dia')},'splice height is then unknown')
    for k in base: print('%-22s %7.1f +/- %.1f in'%(k,base[k],2*np.std([m[k] for m in mc])))
    # reinforcing bands: front-of-chamber pixel heights read at x=1700, near the axis
    k,D,y0=p[:3]; f=k*D
    zc=[h for n,h in lens(p).items() if 0]; hh={n:p[4+2*i] for i,n in enumerate(names)}; RR={n:p[3+2*i] for i,n in enumerate(names)}
    order=[n for n in names if n not in('exhaust flame-shield rim','jacket flange, upper','jacket flange, lower','top of chamber body')]
    ph=[hh[n] for n in order]; pr=[RR[n] for n in order]
    def height(y):
        h=0.
        for _ in range(30):
            R=np.interp(h,ph[::-1],pr[::-1]); h=(y0-y)*(D-R)/f
        return h
    T=hh['tube ends (10:1)']
    for lab,ys in (('flat straps (bottom edges)',[1784,1904,2026]),('hat-section bands (web line)',[2115,2285,2441,2605,2768,2943,3118,3264,3423,3568,3721]),('flat straps (bottom edges, lower)',[3871,3976,4096,4222,4340,4440])):
        print(lab,len(ys),'inches above the 10:1 tube ends:',[round(float(height(y)-T),1) for y in ys])
