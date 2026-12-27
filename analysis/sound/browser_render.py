"""Runs the page's own page/src/sound.js in a real browser, silently, into a buffer (OfflineAudioContext), and measures what came out.
   python analysis/sound/browser_render.py   needs playwright and a Chromium: env CHROMIUM=path, or CDP=http://127.0.0.1:9333 for one already open."""
import asyncio, base64, json, os, pathlib, shutil, sys
import numpy as np
from sound import ROOT, HERE, peak_near, bands
JS='''async ([src,D,C])=>{const b=URL.createObjectURL(new Blob([src],{type:'text/javascript'})),M=await import(b);
 const fs=44100,c=new OfflineAudioContext(1,Math.round(C.secs*fs),fs),S=M.createSound(D,{context:c}),K=D.start.cols,R=D.start.rows,h=R[1][0]-R[0][0];
 const at=t=>{const f=Math.min(Math.max(t/h,0),R.length-1.001),i=f|0,w=f-i,o={};K.forEach((k,j)=>o[k]=R[i][j]*(1-w)+R[i+1][j]*w);return o};
 let t=C.t0;const step=1/60,up=x=>{let slow=C.slow;if(C.freeze&&x>C.freeze)slow=Infinity;const s=at(t);s.t=t;s.slow=slow;s.where=C.where;s.stage='impeller';s.v=C.v;s.apart=0;S.update(s);if(isFinite(slow))t+=step/slow};
 S.on();up(0);for(let x=step;x<C.secs-.02;x+=step){const y=x;c.suspend(y).then(()=>{up(y);c.resume()})}
 const o=(await c.startRendering()).getChannelData(0),q=new Int16Array(o.length);for(let i=0;i<o.length;i++)q[i]=Math.max(-1,Math.min(1,o[i]))*32767;let r='';const u=new Uint8Array(q.buffer);for(let i=0;i<u.length;i+=32768)r+=String.fromCharCode(...u.subarray(i,i+32768));return btoa(r)}'''
async def run():
    from playwright.async_api import async_playwright
    src=(ROOT/'page/src/sound.js').read_text(); D=dict(start=json.load(open(ROOT/'analysis/balance/start.json')),sound=json.load(open(HERE/'recipe.json')),config=dict(sound=dict(volume=1.0)))
    cases=dict(outside=dict(secs=12,t0=0,slow=1,where='outside',v=0),liquid=dict(secs=12,t0=6,slow=24,where='liquid',v=15,freeze=9),fire=dict(secs=4,t0=6,slow=1800,where='fire',v=900)); out={}
    async with async_playwright() as pw:
        b=await (pw.chromium.connect_over_cdp(os.environ['CDP']) if os.environ.get('CDP') else pw.chromium.launch(executable_path=os.environ.get('CHROMIUM') or shutil.which('chromium') or shutil.which('google-chrome') or None))
        c=await b.new_context(); p=await c.new_page()
        for k,q in cases.items(): out[k]=np.frombuffer(base64.b64decode(await p.evaluate(JS,[src,D,q])),np.int16)/32767
        await c.close()
        if not os.environ.get('CDP'): await b.close()
    return D,out
if __name__=='__main__':
    D,o=asyncio.run(run()); fs=44100; from scipy.io import wavfile; wavfile.write(HERE/'browser.wav',fs,(np.concatenate(list(o.values()))*32767).astype(np.int16))
    st=D['start']; rp=lambda t:float(np.interp(t,[r[0] for r in st['rows']],[r[1] for r in st['rows']])); db=lambda x:float(20*np.log10(x.std()+1e-9)); res={}
    for k,x in o.items(): res[k]=dict(peak=float(abs(x).max()),rms_dbfs=db(x[fs*2:]))
    late=o['outside'][int(6.5*fs):int(8.9*fs)]; res['outside']['tones']=[dict(id=T['id'],want=T['per_turn']*rp(7.7)/60,got=peak_near(late,fs,T['per_turn']*rp(7.7)/60,.015)[0]) for T in D['sound']['tones'] if T['id'] in('impellers','splitters','turbine-1','turbine-2')]
    q=o['liquid']; r=16/24; run_=q[int(2*fs):int(8.8*fs)]; res['liquid']['impeller_folded']=dict(want=6*rp(6.1)/60*r,got=peak_near(run_,fs,6*rp(6.1)/60*r,.03)[0])
    e=np.sqrt(np.convolve(run_**2,np.ones(441)/441,'same'))[::100]; E=abs(np.fft.rfft((e-e.mean())*np.hanning(len(e)))); fq=np.fft.rfftfreq(len(e),100/fs); m=(fq>8)&(fq<40); res['liquid']['vane_pulse_hz']=dict(want=6*rp(6.1)/60/24,got=float(fq[m][np.argmax(E[m])]))
    fz=q[int(9*fs)-2000:int(9.6*fs)]; before=q[int(8*fs):int(9*fs)-2000]; res['liquid'].update(frozen_rms_dbfs=db(q[int(10.8*fs):int(11.9*fs)]),largest_step_at_freeze=float(abs(np.diff(fz)).max()),largest_step_before=float(abs(np.diff(before)).max()))
    x=o['outside']; res['clicks']=dict(largest_step=float(abs(np.diff(x)).max())); import hashlib; res['sound_js_sha256']=hashlib.sha256((ROOT/'page/src/sound.js').read_bytes()).hexdigest(); json.dump(res,open(HERE/'browser.json','w'),indent=1); print(json.dumps(res,indent=1))
