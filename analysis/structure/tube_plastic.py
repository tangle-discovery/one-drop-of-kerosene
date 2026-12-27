"""Heat, cool, heat again with kinematic hardening: strain range the crown sees per start, and life by Manson's universal slopes."""
import numpy as np, common as C, tube_ccx as T, math
def lab(S,n,k): return [s[1] for s in S if s[0]==n][k]
def eqr(e):  # equivalent total strain of a difference tensor
    e=np.array(e); m=e[:3].mean(); d=e.copy(); d[:3]-=m; return math.sqrt(2/3*((d[:3]**2).sum()+2*(d[3:]**2).sum()))
def run(nth=48,nr=4):
    L=C.tube_load(); X,S=T.deck(L,nth,nr,True,f'tp{nth}'); out={}
    for nm,R in (('outer',L['ro']),('inner',L['ri'])):
        n=min(X,key=lambda q:abs(X[q][0])+abs(X[q][1]-R)); names={s[0] for s in S}; E='MESTRAIN' if 'MESTRAIN' in names else 'TOSTRAIN'
        lb=[s[0] for s in S]; ns=len([1 for s in lb if s=='STRESS']); k=[lab(S,'STRESS',i)[n] for i in range(ns)]; te=[lab(S,'NDTEMP',i)[n][0] for i in range(ns)]
        tot=[np.array(lab(S,E,i)[n]) for i in range(ns)]; pe=[lab(S,'PE',i)[n][0] for i in range(ns)]
        # mechanical strain = total - thermal if only total strain is available
        if E=='TOSTRAIN': tot=[e-np.r_[[np.interp(t,C.X['Ta'],C.X['a'])*(t-C.T0)]*3,0,0,0] for e,t in zip(tot,te)]
        out[nm]=dict(field=E,steps=ns,T=te,hoop=[s[0]/1e6 for s in k],axial=[s[2]/1e6 for s in k],peeq=pe,range_first=eqr(tot[0]),range_cycle=eqr(tot[-1]-tot[-2]),plastic_per_cycle=pe[-1]-pe[-2])
    return out
def life(de,su,E,RA):
    D=math.log(1/(1-RA)); f=lambda N:3.5*su/E*N**-.12+D**.6*N**-.6-de; a,b=1.,1e9
    if f(b)>0: return b
    for _ in range(200):
        m=math.sqrt(a*b); a,b=(m,b) if f(m)>0 else (a,m)
    return a
if __name__=='__main__':
    import json
    for n,r in ((24,2),(48,4),(96,6)):
        o=run(n,r); print(n,r,json.dumps(o,default=float)); de=o['outer']['range_cycle']; print('life',life(de,C.ip(797,C.X['Ty'],C.X['su']),C.ip(797,C.X['T'],C.X['E']),C.ip(797,C.X['Ty'],C.X['RA'])))
