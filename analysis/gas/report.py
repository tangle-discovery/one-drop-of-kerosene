"""Writes RESULTS.md from the stored results, so the table cannot drift from the files."""
import json,os,numpy as np
from hand import hand
H=os.path.dirname(os.path.abspath(__file__)); V=H+'/../../validation/gas/'; J=lambda p:json.load(open(p)) if os.path.exists(p) else None
R=J(H+'/results.json'); C=J(H+'/combustion.json'); n=R['nozzle']; f=n['fv_shifting_180x58']; m=n['moc_160']; fz=n['fv_frozen_120x39']; h=hand(); from losses import friction; fr=friction()[0]
o=[]; w=o.append; pc=lambda a,b:f'{100*(a/b-1):+.1f} %'
F=J(V+'flight_check.json'); E=J(V+'exit_profile.json'); ff=F[[k for k in F if k.startswith('fv')][-1]]
def moving(L):
    """L: (shock, disc radius) every 1,000 steps. Rule set before the finer runs: stopped when over 3,000 steps the shock moves under 1 % and the disc radius under 3 %"""
    L=[q for q in L if q[1] is not None]
    if len(L)<4: return None,'too few records to judge, so it counts as still moving'
    a,b=L[-1],L[-4]; dx,dr=100*(a[0]/b[0]-1),(100*(a[1]/b[1]-1) if b[1] else (0. if a[1]==0 else float('inf'))); ok=abs(dx)<1 and abs(dr)<3
    return ok,('stopped' if ok else 'still moving')+f' (over the last 3,000 steps: shock {dx:+.1f} %'+(f', disc radius {dr:+.1f} %)' if a[1] or b[1] else ', no disc)')
w('# Gas dynamics of the F-1: results\n\nWritten by report.py from results.json, combustion.json and validation/gas. "Computed" means these scripts. The gas is ideal LOX/RP-1 at mixture ratio 2.40 in chemical equilibrium unless a line says frozen. The flow is inviscid.\n')
w('## Misses first\n')
_d=J(V+'dual_case.json'); _a=J(H+'/axis_refine.json')
_L=[v for k,v in _d.items() if 'refined_h0.005_' in k]; _ok,_s=moving([(v['axis_shock'],v['disc_radius']) for v in _L]); _v=_L[-1]
w(f"- Validation jet at Mach 2.5, pj/pa 4.08, flat shock measured at 4.28 diameters. On ordinary cells our solver can settle on a plain crossing at {_d['crossing_230x88']['axis_shock']:.2f}, {pc(_d['crossing_230x88']['axis_shock'],4.28)}. That is our grid's fault. With finer cells on the axis a flat shock grows, last at {_v['axis_shock']:.2f} diameters: {_s}"+(f", {pc(_v['axis_shock'],4.28)} against the measurement." if _ok else '.'))
_q=[v[1] for k,v in _a.items() if k.startswith('h0.005_')]; _s=moving([(v['shock_m'],v['disc_radius_m']) for v in _q])[1]
w(f"- The same fault hid a flat shock in the full-pressure plume, at its second shock: {_q[-1]['shock_m']:.1f} m below the exit, radius {_q[-1]['disc_radius_m']:.2f} m, {_s}. The flame drawn on the page does not show it.")
_j=[r for s in ('abrupt','eased') for r in (J(V+f'jets_230_{s}.json') or [])]; _o=[r for r in _j if r['pr']==.56]
if _o: w(f"- Overexpanded validation jet (Mach 2.5, pj/pa 0.56): Mach disc at {_o[0]['mean']:.2f} diameters, measured {_o[0]['measured']}, {pc(_o[0]['mean'],_o[0]['measured'])}. Refining from 130x50 to 230x88 did not help. Not explained. The F-1 at sea level is also overexpanded, so its first shock may be too far down as well.")
w(f"- Mean exit pressure {f['p_exit_mean_psia']:.1f} psia against 9.6 published, {pc(f['p_exit_mean_psia'],9.6)}; the wall value agrees. See below.")
w(f"- Exit temperature {C['shifting']['T_exit_F']-1922:+.0f} F against the published figure in equilibrium flow, {C['frozen']['T_exit_F']-1922:+.0f} F in frozen flow.")
w('- Last wall tap of the validation cone: 16 % low (finite volume), 18 % low (characteristics).')
w('- The start plumes at 15 and 40 % pressure are not converged, and no photograph was found to check any plume against.\n')
w('## Against published and measured values\n\n| Value | Ours | Theirs | Error | Kind of theirs |\n|---|---|---|---|---|')
row=lambda a,b,c,d,e:w(f'| {a} | {b} | {c} | {d} | {e} |')
row('Characteristic velocity c*, ideal',f"{C['shifting']['cstar_fts']:.0f} ft/s",'5,451 ft/s',pc(C['shifting']['cstar_fts'],5451),'published rating; the ratio 0.921 is the c* efficiency (0.942 against frozen flow)')
row('Exit temperature, equilibrium',f"{C['shifting']['T_exit_F']:.0f} F",'1,922 F',f"{C['shifting']['T_exit_F']-1922:+.0f} F",'published')
row('Exit temperature, frozen',f"{C['frozen']['T_exit_F']:.0f} F",'1,922 F',f"{C['frozen']['T_exit_F']-1922:+.0f} F",'published')
row('Throat temperature, equilibrium / frozen',f"{C['shifting']['T_throat_F']:.0f} / {C['frozen']['T_throat_F']:.0f} F",'5,328 F',f"{C['shifting']['T_throat_F']-5328:+.0f} / {C['frozen']['T_throat_F']-5328:+.0f} F",'published')
row('Chamber temperature',f"{C['chamber']['T_F']:.0f} F",'5,970 F',f"{C['chamber']['T_F']-5970:+.0f} F",'published')
row('Sea-level thrust, finite volume',f"{f['F_sl_lbf']:,.0f} lbf",'1,522,000 lbf',pc(f['F_sl_lbf'],1522000),'published rating')
row('Sea-level thrust, characteristics',f"{m['F_sl_lbf']:,.0f} lbf",'1,522,000 lbf',pc(m['F_sl_lbf'],1522000),'published rating')
row('Vacuum thrust, finite volume',f"{f['F_vac_lbf']:,.0f} lbf",'1,748,200 lbf',pc(f['F_vac_lbf'],1748200),'published (NTRS 20140011656)')
row('Vacuum thrust, characteristics',f"{m['F_vac_lbf']:,.0f} lbf",'1,748,200 lbf',pc(m['F_vac_lbf'],1748200),'published')
row('Exit pressure at the wall',f"{f['p_wall_exit_psia']:.2f} psia",'9.6 psia',pc(f['p_wall_exit_psia'],9.6),'published; which point it means is not stated')
row('Exit pressure, area mean of the core',f"{f['p_exit_mean_psia']:.2f} psia",'9.6 psia',pc(f['p_exit_mean_psia'],9.6),'published')
row('Apollo 15 thrust, mean of five engines, standard sea level',f"{1000*ff['sl_thrust_klbf']:,.0f} lbf",'1,512,000 lbf (sd 11,000)',f"{ff['err_thrust_pct']:+.1f} %",'reconstructed by NASA from flight data; not tuned to')
row('Apollo 15 acceleration at outboard cutoff',f"{ff['accel_pred']:.2f} m/s2",'38.97 m/s2',f"{ff['err_accel_pct']:+.1f} %",'measured in flight, not tuned to; uses the flight mass and flow')
w(f"\nThe thrust above leaves out wall friction. By flat-plate formula that costs about {fr:,.0f} lbf (losses.py), which would take sea-level thrust to about {f['F_sl_lbf']-fr:,.0f} lbf, {pc(f['F_sl_lbf']-fr,1522000)} against the rating.\n")
w('## Three ways to the same thrust (vacuum, no turbine exhaust)\n\n| Method | lbf | Exit pressure, psia |\n|---|---|---|')
w(f"| Hand formula, gamma {h['gamma']:.3f} from the published temperatures | {h['F_vac_lbf']:,.0f} | {h['p_exit_psia']:.1f} (uniform) |\n| One-dimensional, equilibrium gas | {n['q1d']['F_vac_nofilm_lbf']:,.0f} | {n['q1d']['p_exit_psia']:.1f} (uniform) |\n| Characteristics | {m['F_vac_nofilm_lbf']:,.0f} | {m['p_wall_exit_psia']:.1f} at the wall |\n| Finite volume Euler | {f['F_vac_nofilm_lbf']:,.0f} | {f['p_wall_exit_psia']:.1f} at the wall |\n| Finite volume, frozen gas | {fz['F_vac_nofilm_lbf']:,.0f} | {fz['p_wall_exit_psia']:.1f} at the wall |")
w(f"\nThey span 3 to 5 %. Turbine exhaust adds {f['F_film']/4.4482216:,.0f} lbf in vacuum: 167 lb/s leaving at {f['film_V']:.0f} m/s in a layer {1000*f['film_thickness']:.0f} mm thick, treated as a separate one-dimensional stream.\n")
w('## Grid convergence\n\n| Grid | Vacuum thrust, lbf | Wall exit pressure, psia |\n|---|---|---|')
for k in ('fv_shifting_80x26','fv_shifting_120x39','fv_shifting_180x58','moc_40','moc_80','moc_160'): w(f"| {k.replace('fv_shifting_','finite volume ').replace('moc_','characteristics, rays: ')} | {n[k]['F_vac_lbf']:,.0f} | {n[k]['p_wall_exit_psia']:.2f} |")
w(f"\nThe finest finite-volume run with exhaust film stopped with its residual level at about 6e-7, not at the 3e-8 the others reached.\n\nThe characteristics thrust is taken from wall pressure. Integrating its exit plane instead gives {m['F_exit_route_lbf']:,.0f} lbf, {100*(1-m['F_exit_route_lbf']/m['F_vac_nofilm_lbf']):.1f} % less, because the method cannot conserve momentum through the weak shocks the slot step makes.\n")
w('## Why 7.7 and not 9.6 psia at the exit\n')
w(f"The pressure is far from uniform across the exit: {f['p_exit_axis_psia']:.1f} psia on the axis, {f['p_wall_exit_psia']:.1f} at the wall. One-dimensional flow at 16:1 gives 7.2, so no uniform ideal flow at 982 psia and 16:1 gives 9.6; it would need an area ratio near 12.9. The manual prints \"thrust chamber exit pressure (16:1) 9.6 psia\" without saying where. Our wall value is within {abs(100*(f['p_wall_exit_psia']/9.6-1)):.0f} %, so a wall reading is a likely meaning, but that is our inference. NASA's own 1993 calculations (NTRS 19950017010 p1448) also average below 9.6:\n\n| psia | axis | 20 in | 40 in | 60 in | wall | area mean |\n|---|---|---|---|---|---|---|")
for k,v in E.items(): w(f"| {k.replace('_',' ')} | "+' | '.join(f'{v[q]:.1f}' for q in ('axis','r20','r40','r60','wall','area_mean'))+' |')
w('\nWe are below NASA on the axis and at the wall. A smaller assumed throat arc overexpands the core, and their Navier-Stokes run carries the exhaust in the flow; neither cause has been isolated.\n')
if 'nozzle_old_contour' in R:
    q=R['nozzle_old_contour']; w(f"## What the contour does\n\nThe first contour was scaled from photographs. The present one is digitised from NASA's 1993 mesh. Vacuum thrust moved from {q['fv_shifting_180x58']['F_vac_lbf']:,.0f} to {f['F_vac_lbf']:,.0f} lbf (finite volume) and from {q['moc_160']['F_vac_lbf']:,.0f} to {m['F_vac_lbf']:,.0f} (characteristics). Wall exit pressure moved from {q['fv_shifting_180x58']['p_wall_exit_psia']:.1f} to {f['p_wall_exit_psia']:.1f} psia.\n")
S=R.get('sensitivity',{}); 
if len(S)>3:
    w('| Change (no exhaust film) | Characteristics, lbf | Finite volume 80x26, lbf | Wall exit pressure, psia |\n|---|---|---|---|')
    for k,v in S.items(): w(f"| {k} | {v['d_moc']:+,.0f} | {v['d_fv']:+,.0f} | {v['p_wall_exit_psia_fv']:.1f} |")
    w('\nThree inches of nozzle length is worth about 1,500 lbf, under 0.1 %. It is worth about 1 psia of wall exit pressure, though, so our 2 % agreement with 9.6 psia is partly luck: the honest prediction is about 9.4 +/- 1.\n')
w('## Plume\n\n| Case and grid | Shock crossings on the axis, m below the exit | Necks, m | Largest radius, m |\n|---|---|---|---|')
for k,v in R.get('plumes',{}).items(): w(f"| {k} | {', '.join(str(x) for x in v['axis_shocks_m'] if x>1)} | {', '.join(str(x) for x in v['boundary_necks_m'][:4])} | {v['boundary_max_m']:.1f} |")
w('\nSea level, at rated pressure, on these ordinary grids: the first strong shock crossing is 4.4 m below the exit, then 9.2 m, 10.1 m and 10.2 m to the next three, with a spread of about 0.1 m at the first and 0.5 m at the fourth. The spread understates the error: with fine cells on the axis the second shock moves up from 13.7 to 13.2 m and becomes a flat shock (see below).\\n\\nMaximum dynamic pressure: the three grids agree on the shock near 17.7 m. On the finest the plume edge rolls up beyond about 25 m and does not settle, so web.json carries the medium grid and its far half is indicative.\n\nCutoff at 68 km: no recompression inside 170 m; the plume is still widening there, held only by the oncoming air.\n\nStart plumes (steady snapshots, no turbine exhaust; the jet leaves the wall by the rule in NASA SP-8120 p17):\n\n| Chamber pressure | Attached? | Leaves the wall at area ratio | Shock on the axis, m below the exit |\n|---|---|---|---|')
for k,v in R.get('start_plumes',{}).items():
    q=v.get('strongest_axis_shock_from_exit_m'); snap=', '.join(f'{x:.1f}' for x in v['axis_shocks_from_exit_m'] if v['separated'] or x>1)
    w(f"| {100*v['fraction']:.0f} % | {'no, separates' if v['separated'] else 'yes'} | {v['area_ratio_start']:.1f} | "+(f"strongest: mean {q['mean']:.1f}, range {q['lo']:.1f} to {q['hi']:.1f}" if q and v['separated'] else snap+(' (single snapshot, do not quote)' if v['separated'] else ''))+' |')
TS={k:J(H+f'/twostarts_{k}.json') for k in ('sea_level','start_15','start_40','start_75')}
w('\nEach plume was also run from a gentle and an abrupt start, because the validation jet below showed that the start can matter. It does at 75 %: the abrupt start gives a flat shock about 10 m down, the gentle one (drawn on the page) does not. All of this is on ordinary cells, which can hide a flat shock:\n\n| Plume | Shocks on the axis, gentle start, m below the exit | Abrupt start | Lowest axis Mach, gentle / abrupt |\n|---|---|---|---|')
for k,v in TS.items(): w(f"| {k} | "+(' | '.join(', '.join(f'{q:.2f}' for q in v[s]['axis_shocks_from_exit_m']) for s in ('eased','abrupt'))+f" | {v['eased']['M_axis_min']} / {v['abrupt']['M_axis_min']} |" if v else 'not run | not run | |'))
AR=J(H+'/axis_refine.json')
if AR:
    w('\n### Does the full-pressure plume have a flat shock?\n\nTwo starts agreeing does not answer it: the validation jet hid a disc until its axis cells were made small. So this plume is refined the same way, from its finest solution:\n\n| Run | Axis cell, mm | First shock, m | Disc radius, m | Lowest Mach behind | Second shock, m | Disc radius, m | Lowest Mach behind |\n|---|---|---|---|---|---|---|---|')
    for k,(p,q) in AR.items(): w(f"| {k.replace('_',' ')} | {1000*p['axis_cell_m']:.0f} | {p['shock_m']:.2f} | {p['disc_radius_m']:.2f} | {p['M_min_behind']:.2f} | {q['shock_m']:.2f} | {q['disc_radius_m']:.2f} | {q['M_min_behind']:.2f} |")
    for h in ('0.012','0.005'):
        L=[v for k,v in AR.items() if k.startswith(f'h{h}_')]
        for j,nm in ((0,'first'),(1,'second')):
            if L: v=L[-1][j]; w(f"\n{nm.capitalize()} shock, axis cells {1000*v['axis_cell_m']:.0f} mm: at {v['shock_m']:.2f} m, "+(f"flat shock of radius {v['disc_radius_m']:.2f} m" if v['disc_radius_m'] else f"no flat shock wider than a cell, lowest Mach behind {v['M_min_behind']:.2f}")+f"; {moving([(q[j]['shock_m'],q[j]['disc_radius_m']) for q in L])[1]}.")
    w('\nAt the first shock the lowest Mach number behind falls with every finer grid (2.02, 1.56, 1.04 on cells of 25, 12 and 5 mm), so a flat shock smaller than our cells is likely there. Radii are read to one row of cells, about 0.02 m here. "Stopped" is about steps on one grid: only this finest grid settled, so we have no grid error for the radius.')
    w('\nThe drawn flame (web.json) comes from ordinary cells and leaves this flat shock out. Not done: the same refinement at the third and fourth shocks, and for the three start plumes. Ordinary cells can hide a flat shock there too.')
L=R.get('light_gas_bias')
if L: w(f"\nStill air is replaced by a light co-moving gas at the same pressure, because an inviscid slip line against still air is unstable and never settles. Changing that gas's density fourfold moves the first shock crossing by {max(v['shocks'][0] for v in L.values())-min(v['shocks'][0] for v in L.values()):.2f} m, the second by {max(v['shocks'][1] for v in L.values())-min(v['shocks'][1] for v in L.values()):.2f} m and the neck radius by {max(v['neck_r'] for v in L.values())-min(v['neck_r'] for v in L.values()):.2f} m (run on the old contour).")
w('\n## What check_gas.py covers\n\nIt recomputes the headline numbers and then checks every number array in web.json, the file the page draws, against spec.py, a new small-grid solution, a new characteristics solution, the CEA isentrope, the energy equation, the standard atmosphere and results.json. With every number raised by 3 % it goes red; so does each array raised alone (check_gas.py --prove). Two limits:\n\n- Plume edges, shock positions and axis pressures are compared with results.json, which comes from the same plume solutions. Those lines catch a corrupted file, not a wrong solution.\n- Jet pressure at the nozzle exit is checked only to 8 %, because our two methods differ by up to about 4 % there.')
w('\n## The solvers on other people\'s hardware\n\nNASA TN D-3221 (NTRS 19660010301), wall pressure in a 30-15 degree cone, air. The values are printed in the report, so there is no digitising error.\n')
Z=J(V+'nozzle.json')
if Z:
    w('| Tap | x, in | Measured p/p0 | Finite volume 180x54 | Characteristics, 80 rays | One-dimensional |\n|---|---|---|---|---|---|')
    for i,t in enumerate(Z['tap']): d=lambda k:'' if Z[k][i] is None else f"{100*(Z[k][i]/Z['measured'][i]-1):+.1f} %"; w(f"| {t} | {Z['x_in'][i]} | {Z['measured'][i]} | {d('FV 180x54')} | {d('MOC 80')} | {d('1-D')} |")
    w('\nTaps 14 to 18 are 3 to 8 % below the measurement in both codes, and the last tap 17 %. A growing boundary layer raises real wall pressure and neither code has one. That is the likely reason; we did not test it. The last taps are also printed to two digits, so rounding alone is up to 2.3 %.\n')
w('NASA TR R-6 (NTRS 19980228067) figure 8: distance from exit to the first Mach disc or shock crossing, in jet diameters, read from the plot to about +/-0.05. Mean of 16 samples over steps 4,000 to 8,000.\n')
JJ={(k,s):{(r['M'],r['pr']):r for r in (J(V+f'jets_{k}_{s}.json') or [])} for k in (130,230) for s in ('abrupt','eased')}
w('| Jet Mach | pj/pa | Measured | 130x50, abrupt start | 130x50, gentle start | 230x88, abrupt start | 230x88, gentle start | Error, finer grid |\n|---|---|---|---|---|---|---|---|')
for key,r in JJ[130,'abrupt'].items():
    c=[JJ[g].get(key) for g in ((130,'abrupt'),(130,'eased'),(230,'abrupt'),(230,'eased'))]; f=lambda q:'not run' if q is None else f"{q['mean']:.2f}"+(f" ({q['lo']:.2f} to {q['hi']:.2f})" if q['hi']-q['lo']>.02 else '')
    er=[100*(q['mean']/q['measured']-1) for q in c[2:] if q]; w(f"| {r['M']} | {r['pr']} | {r['measured']} ({'Mach disc' if r['kind']=='disc' else 'crossing'}) | "+' | '.join(map(f,c))+' | '+' or '.join(sorted({f'{e:+.1f} %' for e in er}))+' |')
D=J(V+'dual_case.json')
if D:
    w('\n### The jet with two answers\n\nAt Mach 2.5 and pj/pa 4.08 the solver settles on a Mach disc or on a plain crossing, and the length of the gentle start decides which. We checked whether both could be right.\n')
    x,d=D['crossing_230x88'],D['disc_230x88']; s0=x['shock']; e=d['shock'][0]; near=[r for r in s0 if r['shock_angle']>=(r['von_neumann'] or 99)]
    w(f"- Plane-flow theory allows both patterns between the von Neumann and detachment angles. At the edge of the disc the oncoming flow is Mach {e['M1']:.1f} and the shock angle {e['shock_angle']:.0f} degrees, below the range of {e['von_neumann']:.0f} to {e['detachment']:.0f}. In the crossing answer the shock steepens towards the axis, up to {s0[0]['shock_angle']:.0f} degrees, and enters the range only within {near[-1]['r'] if near else 0:.2f} diameters of it. So plane theory does not settle a round jet. Our two limits agree with printed ones at Mach 4.5 (arXiv 2209.13453) and Mach 3 (arXiv 2302.14321).")
    w('- On the axis of a round inviscid jet a plain crossing cannot exist (Rylov, as cited in arXiv 2209.13453). A solver that shows one has a disc too small for its cells, or is wrong.')
    w('- So we made the cells at the axis smaller, starting from the crossing:\n\n| Run | Cell at the axis, diameters | Shock on the axis | Disc radius | Lowest Mach just behind |\n|---|---|---|---|---|')
    for k,v in D.items():
        if isinstance(v,dict): w(f"| {k.replace('_',' ')} | {v['axis_cell']:.4f} | {v['axis_shock']:.2f} | {'-' if v['disc_radius'] is None else format(v['disc_radius'],'.3f')} | {v['M_min_behind']:.2f} |")
    L=[v for k,v in D.items() if 'refined_h0.005_' in k]
    if L:
        ok,s=moving([(v['axis_shock'],v['disc_radius']) for v in L]); v=L[-1]
        JET=f"{v['axis_shock']:.2f} diameters, disc radius {v['disc_radius']:.2f}, {s}"+(f"; {pc(v['axis_shock'],4.28)} against 4.28 measured" if ok else '; measured 4.28')
        w(f"\nOn the finest grid (axis cells {v['axis_cell']:.4f} diameters): {JET}. The crossing did not survive finer cells: a disc grew. **The crossing, a 22 % miss, is a fault of our grid**, not a second real answer. A dash means the radius was measured with a window that failed on fine grids and the field was not kept. The earlier refined grid lost its shock out of its fine cells, so its last position is poor.")
    w('\nTwo steady patterns in one round underexpanded jet have been reported (Gribben, Badcock and Richards, Glasgow 1998). We know that report only from its abstract.')
w('''
## Known weaknesses

- The c* efficiency of 0.921 is a single measured-against-ideal ratio. We do not predict it. Thrust barely depends on it, because it is set by chamber pressure and throat area; gas speed does, so the ride's speeds are multiplied by 0.921. Gas temperatures are not corrected and are upper values.
- The published exit and throat temperatures match frozen flow, but the published thrust matches equilibrium flow better. The real expansion lies between the two; we headline equilibrium.
- No fuel film cooling or mixture stratification at the wall. The gas next to the tubes is cooler than shown.
- Throat arc radii (1.5 and 0.382 throat radii) are assumed. No published F-1 value was found.
- The exhaust film enters at three stations after NASA's 1993 simplification. The engine has 22 slots.
- Plumes have no mixing, no afterburning, no soot, one engine and no vehicle. The far shock cells would fade in a real plume, and at altitude five plumes merge.
- No photograph or film was found that shows the F-1's shock cells with a usable size reference, so their spacing is unchecked on this engine.
- Cutoff plume: on the axis, pressure is about 23 % below loss-free flow at the same Mach number. Much of that loss arises in the first 2 m and still changes with the grid.
- Start plumes are steady states at a fixed mixture ratio, and the separation rule has wide scatter.
''')
open(H+'/RESULTS.md','w').write('\n'.join(o)+'\n')
if __name__=='__main__': print('\n'.join(o))
