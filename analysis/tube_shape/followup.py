"""Done AFTER the first result was seen, to ask what the disagreement could mean. Not part of the prediction. python followup.py -> followup.json"""
import json, math, sys, numpy as np
import tubes as T
from tubes import *
sys.path.insert(0,R_+'/analysis/structure'); import common as C, hand
from regen import F2K
n=1500; p=draw(n,11); rg=rings(p)+p['other']; out={}
def take(q,k): return {a:b[k] for a,b in q.items()}
# 1. where each number gets its information: change made by the last bit of depth, above and below the split, at f=0.3
a=model(BASE,.3); b=model(BASE,.4); c=model(BASE,.4,f2=.3); out['sensitivity']=dict(fill_from_above_split=float((c['tubes']-a['tubes'])[0]/(b['tubes']-a['tubes'])[0]),drop_from_above_split=float((c['dp']-a['dp'])[0]/(b['dp']-a['dp'])[0]))
# 2. two shares instead of one: primary tubes f1, secondary tubes f2, both prints met
g1=np.linspace(0,1,26); g2=np.linspace(0,1,26); dp=np.zeros((26,26,n)); vol=dp.copy()
for i,x in enumerate(g1):
    for j,y in enumerate(g2): m=model(p,x,61,f2=y); dp[i,j]=m['dp']; vol[i,j]=m['tubes']+rg
sol=[]
for k in range(n):
    # fill is met along a curve f2(f1); then the drop picks the point on it
    f2=np.array([np.interp(p['fill_print'][k],vol[i,:,k],g2,left=np.nan,right=np.nan) for i in range(26)]); e=np.array([np.interp(q,g2,dp[i,:,k]) if q==q else np.nan for i,q in enumerate(f2)])-p['dp_print'][k]
    s=[i for i in range(25) if e[i]==e[i] and e[i+1]==e[i+1] and e[i]*e[i+1]<=0]
    if s: i=s[0]; t=e[i]/(e[i]-e[i+1]); sol.append((g1[i]+t*(g1[i+1]-g1[i]),f2[i]+t*(f2[i+1]-f2[i])))
s=np.array(sol); q=lambda x:[round(float(y),2) for y in np.quantile(x,[.05,.5,.95])]
out['two_shares']=dict(solvable=len(s)/n,D_throat=q(D0(s[:,0])),share_above_split=q(s[:,0]),share_below_split=q(s[:,1]))
# 3. what must be missing if one number is right
r0=json.load(open(H+'/results.json')); inv=lambda D:(D-1)/(DMAX-1); fd,fv=r0['drop_band']['median'],r0['cases']['rings_counted']['fill_band']['median']
m=model(p,inv(fv)); x=p['dp_print']-m['dp']; out['if_fill_right']=dict(D=fv,missing_psi=q(x)); X=float(np.median(x))*PSI; mj=.7*v('mdot_fuel_tc')*LBM
out['if_fill_right']['slot_speed_m_s']=math.sqrt(2*X/805); out['if_fill_right']['equivalent_area_per_down_tube_in2']=mj/89/805/out['if_fill_right']['slot_speed_m_s']/IN**2
m=model(p,inv(fd)); out['if_drop_right']=dict(D=fd,missing_gal=q(p['fill_print']-m['tubes']-rg))
# 4. the wall
L0=C.tube_load(); T9=F2K(975); wall=[]
for D in (1.,fd,1.35,fv,DMAX):
    f=inv(D); so=R.calibrate(flat=f); mm=R.march(soot=so,flat=f); d=mm['down']; i=int(np.argmin(abs(mm['z']))); keep=C.tube_load
    L=dict(L0,U=float(1/(1/d['hg'][i]+d['Rs'][i])),hg=float(d['hg'][i]),Tb=float(d['T'][i]),hc=float(d['hc'][i]),pc=float(d['p'][i])); C.tube_load=lambda:L
    try: st=hand.tube()
    finally: C.tube_load=keep
    g=model(BASE,f); mf=R.march(soot=2.2606,flat=f)['head']
    wall.append(dict(D=round(D,2),depth_in=float(g['h'][0]/IN),width_in=float(g['w'][0]/IN),soot_multiplier=so,q_MW_m2=mm['head']['q_throat']/1e6,speed_m_s=mm['head']['V_throat'],fuel_side_wall_K=mm['head']['Twc_throat_up'],Q_MW=mm['head']['Q_total']/1e6,crown_vm_MPa=st['outer']['vm'],yield_factor=st['yield_outer']/st['outer']['vm'],crown_K_if_round_tube_soot=mf['Twg_throat_down']))
out['wall']=wall
# 5. does the bundle fit under the jacket? barrel, 19.5 in inside radius; jacket outside radius 20.6 +/-0.35 in measured from photographs; at least 0.18 in of metal (analysis/structure)
g=np.random.default_rng(3); Rj=g.normal(20.6,.175,20000); w=2*math.pi*19.5/178/(1-math.pi/178); fit=[]
for D in (1.,fd,1.35,fv,DMAX): h=w+inv(D)*math.pi*(K1/IN-w)/2; fit.append(dict(D=round(D,2),depth_barrel_in=h,room_in=20.6-19.5-h,chance_it_fits=float((Rj-19.5-h>=.18).mean())))
out['jacket']=fit; json.dump(out,open(H+'/followup.json','w'),indent=1); print(json.dumps(out,indent=1))
