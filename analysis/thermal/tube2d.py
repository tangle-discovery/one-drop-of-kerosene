"""2-D conduction in the throat tube wall (polar finite volume): convection+carbon on the exposed half, coolant inside, adiabatic back."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, regen as R
def solve(m,nth=48,nr=6,path='down',q_shape=True):
    i=int(np.argmin(abs(m['z']))); a=m[path]; t=m['opt']['t']; ro=a['w'][i]/2; ri=ro-t
    U=1/(1/a['hg'][i]+a['Rs'][i]); Taw=a['Taw'][i]; Tb=a['T'][i]; hc=a['hc'][i]
    th=(np.arange(nth)+.5)*np.pi/nth; dth=np.pi/nth; dr=t/nr; rc=ri+(np.arange(nr)+.5)*dr; I=lambda j,k:j*nr+k
    w=np.where(th<np.pi/2,np.maximum(np.cos(th),0)**.5 if q_shape else 1.,0.)     # exposure falls to zero in the crevice between tubes: assumed shape
    T=np.full(nth*nr,600.)
    for _ in range(12):
        K=R.k_x750(T).reshape(nth,nr); A=sp.lil_matrix((nth*nr,)*2); b=np.zeros(nth*nr)
        for j in range(nth):
            for k in range(nr):
                p=I(j,k)
                if k<nr-1: g=.5*(K[j,k]+K[j,k+1])*(ri+(k+1)*dr)*dth/dr; q=I(j,k+1); A[p,p]+=g;A[q,q]+=g;A[p,q]-=g;A[q,p]-=g
                if j<nth-1: g=.5*(K[j,k]+K[j+1,k])*dr/(rc[k]*dth); q=I(j+1,k); A[p,p]+=g;A[q,q]+=g;A[p,q]-=g;A[q,p]-=g
            g=1/(1/hc+dr/2/K[j,0])*ri*dth; A[I(j,0),I(j,0)]+=g; b[I(j,0)]+=g*Tb
            if w[j]>0: g=1/(1/(U*w[j])+dr/2/K[j,-1])*ro*dth; A[I(j,nr-1),I(j,nr-1)]+=g; b[I(j,nr-1)]+=g*Taw
        Tn=sl.spsolve(A.tocsr(),b); d=abs(Tn-T).max(); T=Tn
        if d<1e-6: break
    F=T.reshape(nth,nr); qo=(Taw-F[:,-1])/(1/np.maximum(U*w,1e-9)+dr/2/K[:,-1]); To=F[:,-1]+qo*dr/2/K[:,-1]; qi=(F[:,0]-Tb)/(1/hc+dr/2/K[:,0]); Ti=Tb+qi/hc
    G=np.c_[Ti,F,To]
    return dict(note='half section, theta=0 at the hot crown, 180 = back of tube; rows theta, columns inner->outer surface',theta_deg=[round(float(x),2) for x in np.degrees(th)],
      r_m=[round(float(x),6) for x in np.r_[ri,rc,ro]],T_K=[[round(float(x),1) for x in row] for row in G],T_coolant_K=round(float(Tb),1),crown_Tg=float(To[0]),crown_Tc=float(Ti[0]),heated_factor=float((qo*ro*dth).sum()*2/(qo[0]*2*ro)))
