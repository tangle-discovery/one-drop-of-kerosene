"""Write web.json for the page: contour, wall arrays, coarse quantised fields. z positive toward the injector, z=0 throat, metres, kelvin, pascal.
Fields: value = offset + scale*int, flattened with z as the slow index (row = one z station). 'log' true: the decoded number is ln(value)."""
import json, numpy as np
from plume_fv import clean
def q(a,n=255,nd=6):
    a=np.asarray(a,float); lo,hi=a.min(),a.max(); sc=(hi-lo)/n or 1.0
    return dict(scale=float(f'{sc:.{nd}g}'),offset=float(f'{lo:.{nd}g}'),data=np.rint((a-lo)/sc).astype(int).ravel().tolist())
rl=lambda a,k=3: [round(float(x),k) for x in a]
def sample(xc,yc,F,xs,frac=None,ys=None):
    """bilinear: columns xs; rows either r/wall fractions or absolute radii"""
    x=xc[:,0]; out=[]
    for X in xs:
        i=int(np.clip(np.searchsorted(x,X)-1,0,len(x)-2)); t=np.clip((X-x[i])/(x[i+1]-x[i]),0,1)
        if frac is not None: 
            a=np.interp(frac,yc[i]/frac_w(yc[i]),F[i]); b=np.interp(frac,yc[i+1]/frac_w(yc[i+1]),F[i+1])
        else: a=np.interp(ys,yc[i],F[i]); b=np.interp(ys,yc[i+1],F[i+1])
        out.append((1-t)*a+t*b)
    return np.array(out)
def frac_w(y): return y[-1]+(y[-1]-y[-2])/2
def nozzle_block(s,nz=64,ne=20):
    xc,yc,r,u,v,p,T,M=s.fields(); x=xc[:,0]; xs=np.interp(np.linspace(0,len(x)-1,nz),np.arange(len(x)),x); e=np.linspace(0,1,ne)
    return dict(z=rl(-xs),eta=rl(e),M=q(sample(xc,yc,M,xs,e)),T=q(sample(xc,yc,T,xs,e)),p=q(sample(xc,yc,p,xs,e)))
def plume_block(s,bx,br,x_exit,xmax,rmax,nz=130,nr=40,T_air=None,M_air=0.,**meta):
    xc,yc,r,u,v,p,T,M=s.fields(); T,M=clean(s); o=yc>br[:,None]; T=np.where(o,T_air,T); M=np.where(o,M_air,M)   # outside the slip line: the real air
    xs=np.linspace(xc[0,0],xmax,nz); ys=np.linspace(0,1,nr)**1.3*rmax
    b=np.interp(xs,bx,br); out=dict(z=rl(-(xs+x_exit),2),r=rl(ys,2))
    if xs[-1]>100: xs=xs[0]+(xs[-1]-xs[0])*np.linspace(0,1,nz)**1.6; ys=np.linspace(0,1,nr)**1.8*rmax; b=np.interp(xs,bx,br); out['z']=rl(-(xs+x_exit),2); out['r']=rl(ys,2)
    for k,F in (('M',M),('T',T),('p',p)):
        g=k=='p' and F.max()/F.min()>300; out[k]=q(sample(xc,yc,np.log(F) if g else F,xs,ys=ys))
        if g: out[k]['log']=True
    out['boundary']=dict(z=rl(-(xs+x_exit),2),r=rl(b,3)); out.update(meta); return out
def write(fn,contour,wall,nozzle,plumes,meta,**extra):
    json.dump(dict(meta=meta,contour=contour,wall=wall,nozzle_field=nozzle,plumes=plumes,**extra),open(fn,'w'),separators=(',',':'))
