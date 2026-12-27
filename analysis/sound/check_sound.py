"""Fails if the sound recipe has drifted from the engine numbers, or the rendered pitches are not where they should be. About 15 s."""
import os; os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import sys, json, hashlib, pathlib; HERE=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import sound as S, mode as M
old=json.load(open(HERE/'recipe.json')); R=S.recipe(); bad=0
def say(ok,m): global bad; bad+=not ok; print(('ok   ' if ok else 'FAIL ')+'sound: '+m)
near=lambda a,b,r: abs(a/b-1)<=r
say(near(R['jet']['hz_peak'],old['jet']['hz_peak'],.02) and near(R['mode']['computed_hz'],old['mode']['computed_hz'],.02) and near(R['full']['rpm'],old['full']['rpm'],.005) and near(R['full']['thrust_MN'],old['full']['thrust_MN'],.01),f"recipe.json still matches the engine: jet peak {R['jet']['hz_peak']:.1f} Hz")
say(R['mode']['hz']==old['mode']['hz']==500 and old['mode']['kind']=='published',f"the page plays the published chamber note, {old['mode']['hz']:.0f} Hz, not our {R['mode']['computed_hz']:.0f} ({100*(R['mode']['computed_hz']/R['mode']['hz']-1):+.0f} %, a known miss)")
m=json.load(open(HERE/'mode.json')); q=m['spray'][1]; g=M.spray(q['length_fitted_m'],q['burned_share_at_face']); say(near(M.solve(),R['mode']['computed_hz'],.002),'solver gives the textbook note for a plain cylinder')
a,b,c=M.solve(g),M.solve(g,baffle=M.LB),M.solve(M.spray(q['length_fitted_m'],q['burned_share_at_face'],M.GAP1)); say(near(a,538,.005) and near(b,q['baffled'],.01) and near(c,q['outer_rings_shut'],.01),f'spray fitted to 538 still gives {b:.0f} with baffles (record 460) and {c:.0f} with the outer rings shut (record 700): not the whole answer')
_,o,x,liq,fs=S.main(write=False)
for T in o['tones']: say(near(T['found_hz'],T['intended_hz'],.003) and T['above_floor_db']>20,f"{T['id']:10s} wanted {T['intended_hz']:8.1f} Hz, found {T['found_hz']:8.1f}")
f=o['five_engines']; low=max(abs(e) for e in f['error_db'][:6]); say(low<1.6 and abs(f['overall_ours']-f['overall_measured'])<1.6,f"five engines against NASA 1965: overall {f['overall_ours']:.1f} against {f['overall_measured']:.0f} dB, 1 to 31.5 Hz within {low:.1f} dB, worst band {max(f['error_db']):+.0f} dB (a known miss)")
say(max(abs(e) for e in o['noise_shape_error_db'])<.1,'roar follows the SP-8072 curve'); say(o['peak']<=.5 and -26<o['rms_dbfs']<-14,f"peak {o['peak']:.2f} of full scale, steady level {o['rms_dbfs']:.0f} dB before the page volume of 0.6")
k=S.fold(24.); say(k[1]==4 and .5<k[0]<=1,'octave folding')
b=json.load(open(HERE/'browser.json')) if (HERE/'browser.json').exists() else {}
if b.get('sound_js_sha256')!=hashlib.sha256((HERE.parents[1]/'page/src/sound.js').read_bytes()).hexdigest(): print('note sound: sound.js changed since it was last measured in a browser; run browser_render.py')
sys.exit(bad>0)
