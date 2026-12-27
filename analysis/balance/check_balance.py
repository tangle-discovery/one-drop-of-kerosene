"""Fails if a headline of the balance or start model drifts from the numbers in EXPECT (set 2026-12-23, after both slopes were replaced by outside sources)."""
import sys, pathlib, json; sys.path.insert(0,str(pathlib.Path(__file__).parent))
import balance as B, start as S, slopes as X
nom,rows,cmp,st=B.main(); r,e=S.run(); L=dict(zip(S.COL,r[-1])); r2,e2=S.run(1e-4); sl=X.main(); te=st['by_output']['p_turb_exit']; c=st['compare']
g=json.load(open(B.ROOT/'analysis/gas/results.json'))['nozzle']['fv_shifting_180x58']['F_film']/4.4482216
EXPECT={'GG temperature slope, SP-125, F per O/F':(sl['DTDMR'],B.DTDMR,1),'c* slope, equilibrium':(sl['CSLOPE'],B.CSLOPE,.001),'exhaust film thrust vs gas results, lbf':(g,B.FEXH,1000),
 'influence, large effects scored':(st['n_big'],53,0),'  within 20 %':(st['within20'],10,0),'  within 50 %':(st['within50'],31,0),'  right direction':(st['signs'],48,0),'  r, large effects':(st['r'],.8741,.003),
 '  turbine exit pressure within 20 % (of 6)':(te['within20'],2,0),'  old nine rows within 20 % (of 37)':(c['new_slopes_nine_rows']['within20'],8,0),
 'thrust lbf':(nom['thrust'],1522000,500),'turbine eff':(nom['eta_t'],.642,.005),'time-marched rpm':(L['rpm'],5481,20),'time-marched thrust MN':(L['thrust_MN'],6.74,.03),
 'start to 99 % speed s (fitted)':(e["99 % speed"],5.20,.05),'half-step change s':(abs(e['99 % speed']-e2['99 % speed']),0,.02)}
bad=0
for k,(x,w,tol) in EXPECT.items(): ok=abs(x-w)<=tol; bad+=not ok; print(f"{'ok  ' if ok else 'FAIL'} balance: {k:42s} {x:.4g} (expected {w:.4g} +/- {tol})")
sys.exit(int(bad>0))
