"""Why is our first sideways note of the chamber (727 Hz) so far above the record (538 without baffles, 460 with)?
Tests one assumption at a time. Writes mode.json.  python analysis/sound/mode.py   (expectations: mode_expected.json, committed first)
Record: Oefelein and Yang, J. Propulsion and Power 9(5), 1993, Table 4 (printed 663), text on printed 669, 671, 675.
Equation: div(c^2 grad p) + (2 pi f)^2 p = 0, still gas, density x c^2 the same everywhere (constant pressure and gamma), rigid walls.
Finite volumes in r, angle and z. The baffle pattern repeats every quarter turn, so one quarter is solved, with the wave a quarter cycle on at its far side."""
import os; os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'      # two threads on a busy machine made this 1000 times slower
import json, math, pathlib, sys
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.optimize import brentq
HERE=pathlib.Path(__file__).resolve().parent; ROOT=HERE.parents[1]; sys.path.insert(0,str(ROOT))
from spec import v, IN
c_=json.load(open(ROOT/'analysis/gas/combustion.json'))['chamber']; C0=math.sqrt(c_['gamma_s']*8314.46/c_['M']*c_['T_K']); R=v('d_injector_face')/2*IN
G=json.load(open(ROOT/'analysis/gas/web.json')); ZF=max(G['contour']['z']); MACH=float(np.mean(G['wall']['M'][:8]))
BAF_R=(3.24*IN,10.57*IN); LB=.0762            # baffle ring radii from cad/f1.py (published section); length 7.62 cm from Table 4
GAP0,GAP1=.0181,.0905                          # wall gap, standard and with the outer rings shut, printed 669
def inner(s): return np.interp(ZF-s,G['contour']['z'][::-1],G['contour']['r'][::-1])     # radius at distance s from the injector
def solve(c=lambda r,s:C0+0*r,baffle=0.,shaped=False,radius=R,nr=None,nq=None,nz=None,length=None):
    """lowest first-tangential frequency, Hz. c(r,s): sound speed, s from the injector face"""
    nr=nr or (27 if baffle else 54); nz=nz or (32 if baffle else 60); nq=nq or (8 if baffle else 1)      # cells of 18 and 9 mm fit the 18 and 90 mm wall gaps
    H=length or ZF; k=int(round(nz*.5)); L1=.20; sf=np.r_[np.linspace(0,L1,k+1),L1+(H-L1)*np.linspace(0,1,nz-k+1)[1:]]
    if baffle: j=int(np.argmin(abs(sf-baffle))); sf[j]=baffle
    rf=np.linspace(0,radius,nr+1); r=(rf[1:]+rf[:-1])/2; s=(sf[1:]+sf[:-1])/2; dq=2*math.pi/4/nq; dr,ds=np.diff(rf),np.diff(sf)
    Rr,_,Ss=np.meshgrid(r,np.arange(nq),s,indexing='ij'); inside=Rr<(inner(Ss) if shaped else radius+1); C2=np.broadcast_to(c(Rr,Ss),Rr.shape)**2
    ib=[int(np.argmin(abs(rf-x*radius/R))) for x in BAF_R]; wet=s<baffle; id_=np.arange(nr*nq*nz).reshape(nr,nq,nz); I=[];J=[];W=[]
    hm=lambda a,b:2*a*b/(a+b)
    def link(a,b,w,ph=1.): I.extend([a,b,a,b]); J.extend([a,b,b,a]); W.extend([w+0j,w+0j,-w*ph,-w*np.conj(ph)])
    for i in range(nr-1):
        w=hm(C2[i],C2[i+1])*rf[i+1]*dq*ds/(r[i+1]-r[i])*(inside[i]&inside[i+1])
        if i+1 in ib: w=w*~wet
        link(id_[i],id_[i+1],w)
    for i in range(nr):                           # round the circle; blades every 90 deg in the middle ring, every 45 in the outer
        for q in range(nq):
            q2=(q+1)%nq; w=hm(C2[i,q],C2[i,q2])*dr[i]*ds/(r[i]*dq)*inside[i,q]; ang=(q+1)*90./nq
            if (ib[0]<=i<ib[1] and abs(ang-45)<1e-6) or (i>=ib[1] and (abs(ang-22.5)<1e-6 or abs(ang-67.5)<1e-6)): w=w*~wet
            if nq==1: w=w*dq*dq/2                # no baffle: round, so one cell with the exact cos(angle) factor
            link(id_[i,q],id_[i,q2],w,1j if q2==0 else 1.)
    for k in range(nz-1): link(id_[:,:,k],id_[:,:,k+1],hm(C2[:,:,k],C2[:,:,k+1])*(r[:,None]*dr[:,None]*dq)/(s[k+1]-s[k])*(inside[:,:,k]&inside[:,:,k+1]))
    f=lambda L:np.concatenate([np.ravel(x) for x in L]); n=nr*nq*nz; W=[np.broadcast_to(w,np.shape(a)) for w,a in zip(W,I)]; A=sp.csr_matrix((f(W),(f(I),f(J))),shape=(n,n))
    m=(Rr*dr[:,None,None]*dq*ds[None,None,:]).ravel(); keep=inside.ravel(); A=A[keep][:,keep]; d=1/np.sqrt(m[keep]); B=sp.diags(d)@A@sp.diags(d)
    lu=splu(B.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True))      # the quarter-turn condition leaves no zero mode, so plain inverse iteration finds the lowest note
    x=np.ones(B.shape[0],complex)*np.sqrt(m[keep])*(Rr*np.exp(1j*((np.arange(nq)+.5)*dq))[None,:,None]).ravel()[keep]; lam=0
    for _ in range(80):
        x=x/np.linalg.norm(x); y=lu.solve(x); new=1/np.vdot(x,y).real; x=y
        if abs(new/lam-1)<1e-7 if lam else False: break
        lam=new
    return math.sqrt(new)/2/math.pi
def spray(length,x0=.05,gap=GAP0):
    """mist that moves with the sound: c = c_hot sqrt(burned share), burned share rising in a straight line over `length`; hot gas in the gap by the wall"""
    return lambda r,s: C0*np.sqrt(np.where(r>R-gap,1.,np.clip(x0+(1-x0)*s/length,x0,1.)))
def fit(x0,gap=GAP0,target=538.): return brentq(lambda L:solve(spray(L,x0,gap))-target,.01,1.5,xtol=.001)
def main():
    f0=1.8412*C0/(2*math.pi*R); eff=.946; o=dict(ours=f0,sound_speed=C0,radius=R,mach=MACH)
    o['check']=dict(plain_cylinder_solved=solve(),in_three_dimensions=solve(nr=21,nq=8,nz=32),baffled=solve(baffle=LB),baffled_finer=solve(baffle=LB,nr=30,nq=16,nz=48))
    one={}; one['chamber half an inch wider']=1.8412*C0/(2*math.pi*(R+.25*IN)); one['real shape']=solve(shaped=True); one['burning 94.6 % complete, evenly']=f0*eff
    one['13 baffle compartments, 7.62 cm']=solve(baffle=LB); one['the same, longer (15.24 cm)']=solve(baffle=2*LB); one[f'gas moving at Mach {MACH:.2f}, lowest possible']=f0*math.sqrt(1-MACH**2)
    o['one_at_a_time']={k:dict(hz=x,change_pct=100*(x/f0-1)) for k,x in one.items()}
    o['uniform_sound_speed_needed_for_538']=C0*538/f0; o['width_needed_in']=2*R/IN*f0/538
    o['spray']=[]
    for x0 in (.02,.05,.15):
        L=fit(x0); o['spray'].append(dict(burned_share_at_face=x0,length_fitted_m=L,flat=solve(spray(L,x0)),baffled=solve(spray(L,x0),baffle=LB),outer_rings_shut=solve(spray(L,x0,GAP1)),all_burned=f0))
    o['spray_length_scan']=[dict(length_m=L,flat=solve(spray(L)),baffled=solve(spray(L),baffle=LB),outer_rings_shut=solve(spray(L,gap=GAP1))) for L in (.02,.05,.1,.2,.35,.6)]
    down=(2*R/IN)/(2*R/IN+.5)*eff*math.sqrt(1-MACH**2); o['every_downward_effect_at_its_largest']=dict(flat=f0*down,baffled=f0*down*o['check']['baffled']/f0)
    o['baffles_if_the_wave_filled_only_the_first_part']=[dict(length_m=H,change_pct=100*(solve(baffle=LB,length=H)/f0-1)) for H in (.6,.4,.3)]; o['baffle_change_measured_pct']=dict(table=100*(460/538-1),text=100*(440/540-1))
    return o
if __name__=='__main__': o=main(); json.dump(o,open(HERE/'mode.json','w'),indent=1); print(json.dumps(o,indent=1))
