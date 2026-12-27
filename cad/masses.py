"""python cad/masses.py -> cad/out/../masses.csv: volume, density and mass of every modelled part, beside published weights.
Run after f1.py. Volumes are computed from the solids; densities are handbook values for the material named in f1.py; wall thicknesses are mostly assumed."""
import os,sys,json,csv
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import f1
from f1 import PARTS,ROTOR,P
LB=.45359237; DRY=18619
# published component weights, lb: R-3896-1 fig 2-12 (PDF p137); groups marked * from fig 2-13 (p138)
PUB=[('gimbal',['gimbal'],426),('LOX dome',['lox-dome'],1573),('injector',['injector','injector-rings-lox','injector-rings-fuel','baffles'],1171),
 ('thrust chamber body with exhaust manifold and pump mounts',['fuel-manifold','primary-tubes','secondary-tubes','jacket','hatbands','return-manifold','exhaust-manifold','outrigger-gimbal','outrigger-pump'],5237),
 ('nozzle extension',['nozzle-extension'],1621),('LOX valves',['lox-valve-1','lox-valve-2'],336),('LOX lines',['lox-duct-1','lox-duct-2'],166),('fuel valves',['fuel-valve-1','fuel-valve-2'],180),('fuel lines',['fuel-duct-1','fuel-duct-2'],153),
 ('fuel inlet elbows',['fuel-inlet-elbow-1','fuel-inlet-elbow-2'],162),
 ('turbopump',['lox-inlet','lox-inducer','lox-impeller','lox-volute','fuel-inducer','fuel-impeller','fuel-volute','shaft','bearing-1-2','bearing-3','turbine-manifold','turbine-wheel-1','turbine-stator','turbine-wheel-2'],3150),
 ('gas generator with ball valve',['gas-generator','gg-valve'],218),('heat exchanger',['heat-exchanger'],823),('hypergol manifold',['hypergol-manifold'],40),('interface panel',['interface-panel'],413)]
def main():
    R=json.load(open(HERE+'/out/parts.json')); p=P(); vol={n:R[n]['vol']*1e-9 for n in PARTS}; m={n:vol[n]*PARTS[n][2] for n in PARTS}; rows=[(n,f'{vol[n]:.6f}',PARTS[n][2],f'{m[n]:.2f}','computed from solid; density handbook, walls partly assumed',PARTS[n][1]) for n in PARTS]
    I_=sum(R[n]['izz']*1e-15*PARTS[n][2] for n in ROTOR if 'izz' in R[n]); tot=sum(m.values()); seen=set(); out=[]
    for name,ids,lb in PUB: k=sum(m[i] for i in ids); seen|=set(ids); out.append((name,k/LB,lb,100*(k/LB/lb-1)))
    F=f1.jacket_fill(p); gal=264.172
    with open(HERE+'/masses.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['id','volume_m3','density_kg_m3','mass_kg','kind','note']); w.writerows(rows); w.writerow(['total-modelled',f'{sum(vol.values()):.6f}','',f'{tot:.1f}','computed',f'{tot/LB:.0f} lb of the published {DRY} lb dry'])
        w.writerow(['published-dry','','',f'{DRY*LB:.1f}','published','R-3896-1; includes insulation, controls, wiring and other items not modelled'])
        w.writerow(['rotor-inertia','','',f'{I_:.2f}','computed','kg m2, not a mass: polar moment of shaft, inducers, impellers, turbine wheels'])
        T=sum(F.values())
        for k,v,t in (('jacket-fill-tubes',F['tubes'],'the 178 + 356 round tubes'),('jacket-fill-return',F['return_manifold'],'return manifold'),('jacket-fill-inlet-ring',F['inlet_ring'],'inlet manifold ring, bore scaled from photographs'),('jacket-fill',T,f'all three, beside the published 103 to 105 gal prefill: {100*(T*gal/105-1):+.0f} % of 105')): w.writerow([k,f'{v:.4f}','','','computed',f'{v*gal:.1f} US gal, {t}'])
        w.writerow(['comparison-note','','','','','not independent for: LOX dome (material inferred from its weight), nozzle extension, heat exchanger, hatbands, LOX and fuel lines, inlet elbows, struts: their wall thickness was chosen with the published weight in view']); g=sum(x[2] for x in out); q=sum(x[1] for x in out); w.writerow(['comparison-total','','',f'{q*LB:.1f}','published comparison',f'groups with a published weight: model {q:.0f} lb, published {g} lb, {100*(q/g-1):+.0f} %'])
        for name,k,lb,e in out: w.writerow(['compare: '+name,'','',f'{k*LB:.1f}','published comparison',f'model {k:.0f} lb, published {lb} lb, {e:+.0f} %'])
    print(f'modelled {tot:.0f} kg = {tot/LB:.0f} lb of {DRY} lb dry ({100*tot/LB/DRY:.0f} %); rotor inertia {I_:.2f} kg m2; fill {F["tubes"]*gal:.1f} tubes + {F["return_manifold"]*gal:.1f} return + {F["inlet_ring"]*gal:.1f} inlet ring = {sum(F.values())*gal:.1f} gal; no published figure for',sorted(set(PARTS)-seen))
    for r in out: print(f'  {r[0]:58s} {r[1]:6.0f} lb  published {r[2]:5d}  {r[3]:+5.0f} %')
if __name__=='__main__': main()
