"""Check analysis/thermal/regen.bartz() on hardware we did not design. Same function the F-1 march calls, no tuning.
A) NASA TN D-3221 (Boldman, Schmidt, Fortini 1966): hot air, 1.492 in conical nozzle, 19 heat-flux meters, tabulated.
B) NASA TP-2862 (Masters, Armstrong, Price 1988): LOX/RP-1 calorimeter, 2.595 in throat, curves digitised by eye (+/-4 %)."""
import sys, os, json, math, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+'/../../analysis/thermal'); import regen as R
IN=.0254; PSI=6894.757; F2K=R.F2K; out={}
# ---- A: air ----
x=[-3.026,-2.356,-1.684,-1.446,-1.214,-.979,-.744,-.411,-.117,0,.087,.171,.263,.425,.818,1.834,3.665,5.497,7.394]
D=[6.230,5.080,3.922,3.512,3.112,2.710,2.304,1.754,1.512,1.492,1.502,1.532,1.600,1.724,2.042,2.846,4.316,5.780,7.308]
Tw=[222.6,246.0,284.6,302.7,320.0,337.9,353.8,372.5,370.7,365.9,360.8,352.0,338.7,328.1,302.1,237.9,138.3,95.7,86.9]  # F; station 11,12 interpolated
hi=[9.63,13.19,16.81,19.46,22.35,27.32,34.87,42.95,43.84,43.61,42.17,41.03,36.63,32.59,25.43,14.74,4.80,2.77,2.23]     # 1e-4 lb/s/in2, without generator; station 2 with generator
T0=960/1.8; pc=300*PSI; gam=1.39; cp=1040.; mu=2.80e-5; air=dict(T0=T0,cp=cp,mu=mu,Pr=.70); Rg=287.05
cs=math.sqrt(Rg*T0)/math.sqrt(gam*(2/(gam+1))**((gam+1)/(gam-1))); A=[]
for a,d,t,h in zip(x,D,Tw,hi):
    M=R.mach(max((d/1.492)**2,1),gam,a>0); hb,_=R.bartz(d*IN,1.492*IN,1.492*IN,pc,cs,air,M,F2K(t),gam)
    hm=h*1e-4*.45359237/IN**2*cp; A.append((a,(d/1.492)**2,hm,hb,hb/hm-1))
print('A) air nozzle, h W/m2K\n x/Dt  A/At   measured  Bartz  error')
for r in A: print('%6.3f %6.2f %8.0f %8.0f %+6.0f%%'%(r[0],r[1],r[2],r[3],100*r[4]))
e=np.array([r[4] for r in A]); out['air']=dict(rows=A,throat=A[9][4],worst=float(e[np.argmax(abs(e))]),mean_abs=float(abs(e).mean()),within20=int((abs(e)<=.2).sum()),n=len(e))
# ---- B: LOX/RP-1 calorimeter, short chamber, uniform mixture ratio ----
cm=[2.65,6,10,14,18,22,25.5,28,30.5,33.2]
qI=[.89,1.22,1.34,1.53,1.92,2.78,3.84,2.4,1.85,1.36]; qIV=[2.49,3.20,3.26,3.65,4.89,6.33,7.92,5.25,4.25,3.05]  # kW/cm2
def rad(c):
    if c<=6.3: return 6.1
    if c<=25.4: return 3.295+(6.1-3.295)*(.5+.5*math.cos(math.pi*(c-6.3)/19.1))     # smooth contraction, shape read off fig 2: assumed
    return 3.295+(c-25.4)*math.tan(math.radians(15))
B={}
for name,OF,p,q in (('run28 O/F 2.63 4.29 MPa',2.63,4.29e6,qI),('run33 O/F 3.32 8.87 MPa',3.324,8.87e6,qIV)):
    g=R.gas(OF,p); gm=1.2; rows=[]
    for c,qm in zip(cm,q):
        r=rad(c); M=R.mach(max((r/3.295)**2,1),gm,c>25.5); hg,Taw=R.bartz(2*r*.01,.0659,.0659,p,g['cstar'],g,M,600.,gm)
        G=p/g['cstar']*(3.295/r)**2; Rs=R.r_soot(G); qc=hg*(Taw-600)/1e7; qs=(Taw-600)/(1/hg+Rs)/1e7
        rows.append((c,(r/3.295)**2,qm,qc,qc/qm-1,qs,qs/qm-1))
    B[name]=rows; print('\nB)',name,{k:round(v,3) for k,v in g.items() if k in('T0','cstar','Pr','gam_f')},'\n  cm   A/At  measured  clean Bartz        with eq.10 soot  [kW/cm2]')
    for r in rows: print('%5.1f %5.2f %7.2f %8.2f %+5.0f%% %9.2f %+5.0f%%'%(r[0],r[1],r[2],r[3],100*r[4],r[5],100*r[6]))
thr=[(2.39,3.25),(2.63,3.72),(2.80,4.2),(3.0,4.55)]; F8=[]
for OF,qm in thr:
    g=R.gas(OF,4.32e6); hg,Taw=R.bartz(.0659,.0659,.0659,4.32e6,g['cstar'],g,1,600.,1.2); F8.append((OF,qm,hg*(Taw-600)/1e7,hg*(Taw-600)/1e7/qm-1))
print('\nThroat, 4.32 MPa, fig 8:'); [print('O/F %.2f measured %.2f clean Bartz %.2f %+.0f%%'%(*r[:3],100*r[3])) for r in F8]
out['rp1']=dict(runs=B,throat_fig8=F8,clean_throat=[B[k][6][4] for k in B],soot_throat=[B[k][6][6] for k in B])
# carbon resistance the calorimeter itself implies, given our clean h
out['implied_soot_calorimeter']=[ (lambda r,p,OF:(lambda g:(lambda hT:(hT[1]-600)/(r[2]*1e7)-1/hT[0])(R.bartz(.0659,.0659,.0659,p,g['cstar'],g,1,600.,1.2)))(R.gas(OF,p)))(B[k][6],p,OF) for k,p,OF in zip(B,(4.29e6,8.87e6),(2.63,3.324))]
# pressure exponent
k=list(B); print('implied calorimeter carbon resistance',out['implied_soot_calorimeter'])
# summary for F-1
json.dump(out,open(H+'/results.json','w'),indent=1); print({a:out['air'][a] for a in('throat','worst','mean_abs','within20','n')},out['rp1']['clean_throat'],out['rp1']['soot_throat'])
