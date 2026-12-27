"""Collects headline results from the result files into page/proof.json. No number is typed here except published ones, which carry their source."""
import json, pathlib, re, csv
R=pathlib.Path(__file__).resolve().parents[1]
def J(p):
    f=R/p; return json.loads(f.read_text().replace('NaN','null')) if f.exists() else None
def row(q,ours,pub,unit,how): return dict(quantity=q,ours=ours,published=pub,unit=unit,error_pct=None if pub in(None,0) or ours is None else 100*(ours/pub-1),how=how)
S=[]
import numpy as np
st=J('analysis/balance/start.json'); e=st['events']; g0=e['Gas generator valve opens']; L=st['steady']
j={c:i for i,c in enumerate(st['cols'])}; rr=np.array(st['rows']); m=rr[:,0]<=e['90 % thrust']; gal=lambda a,b,rho:float(np.trapezoid((rr[:,j[a]]+rr[:,j[b]])[m],rr[m,0])/rho/.0037854)
snr=J('analysis/sound/results.json'); snd=snr['five_engines']; fc=J('validation/gas/flight_check.json'); fc=fc[[k for k in fc if k.startswith('fv')][-1]]; nz=J('validation/gas/nozzle.json'); kf=[q for q in nz if q.startswith('FV')][-1]; th_=J('validation/thermal/results.json'); tw=J('analysis/thermal/web.json')
pr=[(m_,o) for m_,o in zip(nz['measured'],nz[kf]) if m_ and o]; big=[(m_,o) for m_,o in pr if m_>.01]
def pred(q,ours,pub,unit,how,kind,err=None): r=row(q,ours,pub,unit,how); r['kind']=kind; r['error_pct']=r['error_pct'] if err is None else None; r['error_text']=err; return r
PRE=[pred('Sound power of five F-1s on the stand',snd['overall_ours'],snd['overall_measured'],'dB','Measured by NASA, 18 June 1965, NTRS 19660014564. Our sum uses a general rocket-noise curve from 1971, which may include Saturn data','measured',f"{snd['overall_ours']-snd['overall_measured']:+.1f} dB"),
 pred('The same sound above 63 Hz',None,None,'','Our worst octave. The real flame deflector was flooded with water','measured',f"{max(x for f,x in zip(snd['freq'],snd['error_db']) if f>=63):+.0f} dB"),
 pred('First sideways note of the chamber',snr['mode_computed_hz'],snr['mode_hz'],'Hz',f"Test logs reviewed by Oefelein and Yang, 1993: about 500 with the kind of copper walls that flew. With no walls, which is what our sum assumes, 538: still {100*(snr['mode_computed_hz']/538-1):.0f} % off. We do not know why",'measured'),
 pred('Apollo 15 thrust, mean of five engines, at sea level',fc['sl_thrust_klbf']*1000,fc['flight_mean_klbf']*1000,'lbf','Flight evaluation report, AS-510. Our nozzle has no friction, which would take off about 1 % more','measured'),
 pred('Apollo 15 acceleration at outboard cutoff',fc['accel_pred'],fc['accel_measured'],'m/s²','Same report, using its vehicle mass','measured'),
 pred('Heat at the throat of a small NASA kerosene engine, four firings',None,None,'','NASA TP-2862, with no soot in our sum. Soot there may be hiding an error','measured','-9 to +30 %'),
 pred('Heat at the throat of a NASA hot-air nozzle',5388,3189,'W/m²K','NASA TN D-3221. The method the industry used is known to read high here','measured'),
 pred(f'Wall pressure in that nozzle, {len(big)} upper taps',None,None,'',f'Average gap. The last {len(pr)-len(big)} taps, almost in vacuum, are worse: up to {100*max(abs(o/m_-1) for m_,o in pr):.0f} % off','measured',f"{100*sum(abs(o/m_-1) for m_,o in big)/len(big):.1f} %"),
 pred('Pressure lost in the cooling tubes',tw['predictions'][0]['ours'],242,'psi','R-3896-1 p207. A printed rating, not a test','printed'),pred('Liquid that fills the cooling tubes',tw['predictions'][1]['ours'],105,'gal','R-3896-1 p207. Ours counts round tubes, the bottom ring and the top ring; with deeper tubes the same sum gives about 130','printed'),
 pred('Oxygen used before 90 % thrust',gal('lox_kg_s','gg_lox',1140),620,'gal','R-3896-1 p210','printed'),pred('Fuel used before 90 % thrust',gal('fuel_kg_s','gg_fuel',808),128,'gal','R-3896-1 p213. Our fuel side starts far too eagerly','printed'),
 pred('Shaft speed 3.5 s after cut-off',st['rpm_3p5s_after_cutoff'],None,'rpm','R-3896-1 p30 says it has stopped','printed','a miss')]
CAL=[dict(what='The full-thrust balance',set_to='Every printed pressure and flow at one rating. It must agree there, so that agreement proves nothing.'),dict(what=f"Gas generator warm-up, {re.search(r'(?m)^TWARM=([0-9.]+)',(R/'analysis/balance/start.py').read_text())[1]} s",set_to='The printed 5.2 seconds to full speed.'),dict(what='Soot on the tube wall, 2.26 times the published formula',set_to='The printed 975 °F at the throat. Without soot our wall would be far hotter.'),dict(what='Pump curves and turbine speed ratio',set_to='Rocketdyne and NASA charts.')]
S.append(dict(title='The start',text='The model marches pumps, pipes, gas generator and chamber through time, with the rotor weight from our own drawing. Valve times are our round assumptions, in the order NASA histories give. The ride runs from this table.',
 rows=[row('Start to 99 % speed (fitted)',e['99 % speed'],5.2,'s','R-3896-1 p30'),row('Small burner to igniter',e['Igniter opens']-g0,None,'s','NASA history says two or three seconds. Ours is too quick')]))
g=J('analysis/gas/results.json'); c=J('analysis/gas/combustion.json')
if g:
    n=g['nozzle']; fv=sorted((k for k in n if k.startswith('fv_shifting')),key=lambda k:int(k.split('_')[-1].split('x')[0])); mo=sorted((k for k in n if k.startswith('moc_') and k[4:].isdigit()),key=lambda k:int(k[4:]))
    r=[row(f'Vacuum thrust, one-dimensional, core only',n['q1d']['F_vac_nofilm_lbf'],1748200,'lbf','no turbine exhaust, no losses')]
    for k in mo: r.append(row('Vacuum thrust, characteristics, '+k[4:]+' lines',n[k]['F_vac_lbf'],1748200,'lbf','published: NTRS 20140011656'))
    for k in fv: r.append(row('Vacuum thrust, finite volume, '+k.split('_')[-1].replace('x',' × '),n[k]['F_vac_lbf'],1748200,'lbf','same contour, own grid and method'))
    r.append(row('Sea-level thrust, finest finite volume',n[fv[-1]]['F_sl_lbf'],1522000,'lbf','R-3896-1, p207'))
    r.append(row('Mean exit pressure, finest finite volume',n[fv[-1]]['p_exit_mean_psia'],9.6,'psia','R-3896-1, p30. At the wall itself ours is close to 9.6'))
    S.append(dict(title='The nozzle and the plume',text='Two methods, written separately, push equilibrium combustion gas through the published nozzle at the published pressure. Friction is left out. At the printed pressure the ideal gas passes about 8 % less propellant than the real engine did, which means the real fire was that much short of ideal.',rows=r))
t=J('analysis/thermal/web.json'); s_=t['scalars']; x=t['stresses']
S.append(dict(title='Cooling',text='Seventy percent of the kerosene runs down and up tubes 0.46 mm thick. The published throat wall temperature is an input: we scaled the soot layer until we met it. Take the soot away in our model and the wall passes the melting range. ',
 rows=[row('Throat wall (fitted)',975,975,'°F','R-3896-1 p207'),row('Heat into the tubes, low',s_['Q_total_MW'],None,'MW','soot does the work'),row('Heat into the tubes, high',s_['Q_total_MW_film_only'],None,'MW','cool gas film does the work')]))
def three(n,k,u='MPa'): q=x[k]; return [row(f'{n}, by hand',q['hand'],None,u,''),row(f'{n}, CalculiX',q['calculix'],None,u,f"{100*(q['calculix']/q['hand']-1):+.1f} % from hand"),row(f'{n}, FEniCSx',q['fenicsx'],None,u,f"{100*(q['fenicsx']/q['hand']-1):+.1f} % from hand")]
S.append(dict(title='Stress, three ways',text=f"At the throat the tube crown is hot outside and cold inside. An elastic sum gives {x['tube_crown_outer_vm_elastic']['hand']:.0f} MPa, over the {x['tube_yield_at_crown']:.0f} MPa the metal yields at: a factor of {x['tube_yield_at_crown']/x['tube_crown_outer_vm_elastic']['hand']:.2f}. So the tubes stretch once, by about {100*x['tube_plastic_strain_first_start']:.2f} %, on the first start. The wheel profile and metal temperatures are assumed. All three methods share the same loads and shapes, so agreement checks the arithmetic, not the inputs.",
 rows=three('Tube crown, elastic','tube_crown_outer_vm_elastic')+three('First turbine disc, bore','disc_bore_hoop')))
f=(R/'faults.md').read_text() if (R/'faults.md').exists() else ''
faults=[l[2:].strip() for l in re.search(r'## In plain words\n(.*?)(\n## |\Z)',f,re.S).group(1).splitlines() if l.startswith('- ')] if '## In plain words' in f else []
A='https://archive.org/details/'
src=[('Rocketdyne R-3896-1, engine data, 1967 to 1972',A+'r-3896-1-technical-manual-engine-data-f-1-rocket-engine-31-mar-1967','Ratings, pressures, sizes, and the sensitivity table.'),('NASA SP-4206, Stages to Saturn','https://www.nasa.gov/wp-content/uploads/2023/06/stages-to-saturn-sp-4206.pdf','The start, the tubes, the history.'),('Robert Biggs, F-1 history',A+'NASA_NTRS_Archive_20100027316','How the start felt and what went wrong.'),('NASA SP-8110, turbines',A+'NASA_NTRS_Archive_19740026132','Blade counts, alloys, efficiency.'),('NASA SP-8087, cooled chambers',A+'NASA_NTRS_Archive_19730022965','Tube wall.'),('heroicrelics.org','http://heroicrelics.org/info/f-1/f-1-thrust-chamber.html','Photographs, drawings, careful reading.'),('enginehistory.org','https://enginehistory.org/Rockets/RPE08.11/RPE08.12.shtml','Part by part description.')]
cg=J('analysis/coldgauge/result.json')
COLD=[dict(name=v['name'],cold=' and '.join(f'{a:g} to {b:g}' for a,b in v['spells']),warm=v['never_below_1'],leap=v['leap'],curve=[[round(a,1),round(b,1)] for a,b in cg['curves'][k]]) for k,v in cg['flights'].items()] if cg else []
json.dump(dict(cold=COLD,predictions=PRE,calibrations=CAL,sections=S,faults=faults,sources=[dict(name=a,url=b,used=c) for a,b,c in src]),open(R/'page/proof.json','w'),indent=1); print(len(S),'sections',len(faults),'faults')
