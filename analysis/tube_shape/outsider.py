"""Would ranges an outsider might fairly choose close the gap between the two tube-shape bands? (faults.md F36)
Reruns tubes.py with one group of input ranges changed at a time. The ranges below are the reviewer's, picked after RESULT.md was known.
python outsider.py -> outsider.json. Same draws every time (seed 5). About 30 s of processor time, shared by four processes."""
import concurrent.futures as cf
import json, pathlib, sys
import numpy as np
H=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(H))
import tubes as T
from tubes import IN, N_, L_, U_
SEED=5
CASES=[ # name, changed inputs, draws
 ('ranges as committed',{},2500),
 ('0 to 10 gal lying elsewhere (was 0 to 3)',dict(other=U_(0,10)),2500),
 ('end losses doubled',dict(Kin=L_(1.4,.5),Kout=L_(1.6,.35)),2500),
 ('inlet loss median 1.5, wide spread: feed slot unknown',dict(Kin=L_(1.5,.7)),2500),
 ('inlet loss anywhere from 0.5 to 6: feed slot unknown',dict(Kin=U_(.5,6)),2500),
 ('printed numbers taken loosely: 100 to 106 gal, 243 +/-12 psi',dict(fill_print=lambda g,n:g.uniform(100,106,n),dp_print=lambda g,n:g.normal(243,12,n)),2500),
 ('drop 242 to 265 psi: the earlier engines let in',dict(dp_print=lambda g,n:g.uniform(242,265,n)),2500),
 ('manifold ring bores less certain',dict(ring_d=N_(5.14*IN,.5*IN),ret_A=L_(1.05*IN**2,.8)),2500),
 ('tube wall 0.020 in, as De Carlo prints',dict(t=N_(.020*IN,.0007*IN)),1500),
 ('jacket filled near the top',dict(level=U_(39*IN,41.01*IN)),1500),
 ('inlet loss median 1.0, spread 0.6',dict(Kin=L_(1.,.6)),1500),
 ('a modest mix: 0 to 6 gal elsewhere, inlet 1.0, outlet 1.0, rougher wall',dict(other=U_(0,6),Kin=L_(1.,.8),Kout=L_(1.,.5),rough=L_(3e-6,.7)),1500)]
def run(change,n):
    g=np.random.default_rng(SEED); p={k:f(g,n) for k,f in {**T.INP,**change}.items()}; F=T.F[::2]
    Y=[T.model(p,f,81) for f in F]; dp=np.array([y['dp'] for y in Y]); gal=np.array([y['tubes'] for y in Y])+T.rings(p)+p['other']
    drop=np.array([np.interp(p['dp_print'][i],dp[::-1,i],F[::-1],left=1.01,right=-.01) for i in range(n)])     # off the end of the family: beyond 1 or below 0
    fill=np.array([np.interp(p['fill_print'][i],gal[:,i],F,left=-.01,right=1.01) for i in range(n)])
    b=lambda x:[round(float(v),3) for v in T.D0(np.quantile(x,[.05,.5,.95]))]
    d,f=b(drop),b(fill); return dict(draws=n,depth_over_width_from_drop=d,depth_over_width_from_fill=f,gap=round(f[0]-d[2],3),fill_asks_deeper_pct=round(100*float((fill>drop).mean()),1))
def case(i): return run(CASES[i][1],CASES[i][2])
if __name__=='__main__':
    out={}
    with cf.ProcessPoolExecutor(4) as ex: res=list(ex.map(case,range(len(CASES))))
    for (name,_,_),r in zip(CASES,res):
        out[name]=r; print(f"{name:72s} drop {r['depth_over_width_from_drop']} fill {r['depth_over_width_from_fill']} gap {r['gap']:+.2f}  fill deeper {r['fill_asks_deeper_pct']:.1f} %",flush=True)
    json.dump(dict(note='90 % bands (5th, 50th, 95th percentile) of depth over width at the throat. A negative gap means the bands overlap.',seed=SEED,cases=out),open(H/'outsider.json','w'),indent=1)
