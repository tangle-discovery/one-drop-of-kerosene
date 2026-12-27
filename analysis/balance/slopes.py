"""Two slopes the balance needs, taken from outside the influence table it is scored on. Writes slopes.json.
1. Gas generator temperature against mixture ratio: Huzel & Huang, NASA SP-125 Table 6-4, printed p197, LOX/RP-1 (archive.org NASA_NTRS_Archive_19710019929).
   Cross-check, measured: LOX/RP-1 line in Figure 1 of NTRS 19900009152 (Aerojet, 1,000 psia, thermocouple rake), read by eye.
2. c* against mixture ratio: shifting equilibrium, analysis/gas/combustion.py."""
import sys, json, pathlib, numpy as np
H=pathlib.Path(__file__).resolve().parent; R=H.parents[1]; sys.path[:0]=[str(R),str(R/'analysis/gas')]
import spec
SP125=dict(T_F=list(range(1100,1701,50)),MR=[.303,.320,.337,.354,.372,.390,.408,.425,.443,.460,.478,.497,.516],
  cp=[.635,.639,.643,.646,.648,.651,.653,.655,.657,.659,.660,.661,.662],gamma=[1.097,1.100,1.106,1.111,1.115,1.119,1.124,1.128,1.132,1.137,1.140,1.144,1.148],
  R=[43.3,45.1,47.1,None,50.4,51.8,53.6,55.4,58.0,59.0,60.7,62.4,64.0])   # R at 1,250 F is printed 58.6, out of line with its neighbours: a misprint, left out
MEAS=dict(MR=[.200,.574],T_F=[817.,2118.])   # ends of the straight line; axis read at 93 px per 500 F, about +/-30 F
def gg_slope(mr=49/118.,half=.075):
    x,y=np.array(SP125['MR']),np.array(SP125['T_F'],float); k=abs(x-mr)<=half; b,a=np.polyfit(x[k],y[k],1); return float(b),float(a+b*mr),int(k.sum())
def gas_slopes(mr=49/118.,half=.075):
    """relative change of cp and R, and change of gamma, per unit mixture ratio"""
    o={}
    for k in ('cp','gamma','R'):
        q=[(m,y) for m,y in zip(SP125['MR'],SP125[k]) if y and abs(m-mr)<=half]; b,a=np.polyfit(*zip(*q),1); o[k]=float(b if k=='gamma' else b/(a+b*mr))
    return o
def cstar_slope(d=.02,mode='shifting'):
    import combustion as C
    p0=spec.v('pc_stag')*spec.PSI; p=np.concatenate([p0*np.exp(-np.linspace(0,1.2,121)),p0*np.exp(-np.linspace(1.2,8,161)[1:])])
    def cs(of): g=C.chamber(of,p0); return C.performance(C.isentrope(g,p,mode),g.h,16.)['cstar']
    m=spec.v('mr_tc'); return float(np.log(cs(m*(1+d))/cs(m*(1-d)))/np.log((1+d)/(1-d)))
def main():
    b,T,n=gg_slope(); m=(MEAS['T_F'][1]-MEAS['T_F'][0])/(MEAS['MR'][1]-MEAS['MR'][0])
    return dict(DTDMR=b,DTDMR_points=n,T_at_F1_mixture_F=T,T_published_F=spec.v('turb_tin'),DTDMR_measured_crosscheck=m,gas_slopes=gas_slopes(),CSLOPE=cstar_slope(),CSLOPE_half_step=cstar_slope(.01),CSLOPE_double_step=cstar_slope(.05),CSLOPE_frozen=cstar_slope(mode='frozen'),
      source_gg='NASA SP-125 Table 6-4, linear fit within 0.075 of the F-1 mixture 0.415',source_cstar='shifting equilibrium at 982 psia, O/F 2.40')
if __name__=='__main__': r=main(); json.dump(r,open(H/'slopes.json','w'),indent=1); print(json.dumps(r,indent=1))
