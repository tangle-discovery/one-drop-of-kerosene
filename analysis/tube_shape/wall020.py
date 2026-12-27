# After the result and after the sealed evidence: does De Carlo's printed 0.020 in tube wall
# (1965) instead of SP-8087's 0.018 in close the gap? Exploration, not part of the test.
import json, os
from tubes import *
N=1500; p=draw(N,5); G=F[::4]
def bands(p):
    Y=[model(p,f,81) for f in G]; rg=rings(p)+p['other']
    dp=np.array([y['dp'] for y in Y]); vb=np.array([y['tubes'] for y in Y])+rg
    fd=np.array([np.interp(p['dp_print'][i],dp[::-1,i],G[::-1],left=2,right=-1) for i in range(N)])
    fv=np.array([np.interp(p['fill_print'][i],vb[:,i],G,left=-1,right=2) for i in range(N)])
    return dict(drop=band(fd),fill=band(fv),fill_deeper=float((fv>fd).mean()))
out={'draws':N,'wall_0.018':bands(p),'wall_0.020':bands(dict(p,t=p['t']*20/18))}
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'wall020.json'),'w'),indent=1); print(out)
