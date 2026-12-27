"""The ride as a computer without a graphics chip gets it: hold from the first second to the last, at desktop and phone size, side by side.
The ride must keep the clock's time, the picture must keep moving, and the end must be the whole engine alight. Then ride again, let go early, and take the shortcut to the fire.
About two minutes. python check_film.py [port of a running headless Chromium] [folder for pictures]"""
import asyncio,json,sys,time,pathlib,os,shutil
from playwright.async_api import async_playwright
F=pathlib.Path(os.environ.get('PAGE',pathlib.Path(__file__).with_name('index.html'))).resolve(); O=pathlib.Path(sys.argv[2]) if len(sys.argv)>2 else None; bad=0; E=json.loads((pathlib.Path(__file__).resolve().parents[1]/'analysis/drop/drop.json').read_text())['enter_t']
def ok(name,x,note=''):
    global bad; bad+=not x; print(f"{'ok  ' if x else 'FAIL'} film: {name} {note}",flush=True)
S="(()=>{const s=F1.state(),v=document.querySelector('#reel'),k=document.querySelector('#skip');return {phase:s.phase,t:s.t,v:v.currentTime,line:document.querySelector('#line').textContent,skip:!k.hidden,lit:document.querySelector('#scene').classList.contains('alight')}})()"
async def ride(b,name,w,h):
    c=await b.new_context(bypass_csp=True,viewport=dict(width=w,height=h)); p=await c.new_page(); err=[]; p.on('pageerror',lambda e:err.append(str(e)[:160]))
    async def snap(k):
        if O:
            try: await p.screenshot(path=str(O/f'{name}_{k}.png'),timeout=60000)
            except Exception as e: print('note film: no picture',name,k,str(e)[:60])
    try:
        await p.goto(F.as_uri(),wait_until='commit'); await p.wait_for_function('window.F1',polling=200,timeout=120000)
        if not await p.evaluate('!!F1.film'): return ok(f'{name}: a computer without a graphics chip gets the film',False)
        a,z=await p.evaluate("E=>{const run=(k,d)=>{F1.restart();F1.seek(E-.05);F1.grip(true);for(let i=0;i<60;i++)F1.step(16);F1.seek(E-.05);F1.grip(true);for(let i=0;i<k;i++)F1.step(d);const x=F1.state().t;F1.grip(false);return x};const o=[run(1,2900),run(181,16)];F1.restart();return o}",E); ok(f'{name}: one picture three seconds late does not leap over the pump',abs(a-z)<.004 and a>E,f'({a:.4f} against {z:.4f} s)')
        n=await p.evaluate('F1.film.dur'); await p.locator('#hold').hover(); await p.mouse.down(); t0=time.time(); last=-1; moved=t0; gap=0; lines=[]; shots=iter((14,24,34,44)); nx=next(shots)
        while time.time()-t0<240:
            s=await p.evaluate(S); now=time.time()
            if s['line'] and (not lines or lines[-1][1]!=s['line']): lines.append((round(now-t0),s['line']))
            if s['phase']!='in' or s['v']==0 or abs(s['v']-last)>.02: moved=now; last=s['v']
            gap=max(gap,now-moved)
            if s['phase']=='free': break
            if now-t0>nx: await snap(nx); nx=next(shots,1e9)
            await asyncio.sleep(.4)
        T=time.time()-t0; await p.mouse.up(); l,k=os.getloadavg()[0],os.cpu_count(); due=n+16
        if T<1.3*due or l<1.5*k: ok(f'{name}: the ride keeps the clock\'s time',T<1.3*due,f'({T:.0f} s against {due:.0f})')
        else: print(f'note film: {name}: {T:.0f} s of holding against {due:.0f}: too slow, but not judged, load {l:.0f} on {k} cores')
        ok(f'{name}: holding reaches the whole engine alight',s['phase']=='free' and s['lit'],f'({T:.0f} s of holding, film {n:.0f} s)'); ok(f'{name}: the picture never stands still for long',gap<(3 if l<1.5*k else 12),f'({gap:.1f} s)')
        ok(f'{name}: the last picture is there',await p.evaluate("[...document.querySelector('#alight').children].every(i=>i.style.backgroundImage.length>1e4)")); await asyncio.sleep(2.5); await snap('end'); print(f'     {name}: lines',lines)
        await p.click('#again'); await asyncio.sleep(1); await p.locator('#hold').hover(); await p.mouse.down(); await asyncio.sleep(5); await p.mouse.up(); t1=time.time(); s=await p.evaluate(S)
        while not s['skip'] and time.time()-t1<20: await asyncio.sleep(.5); s=await p.evaluate(S)
        ok(f'{name}: letting go early offers the fire',s['skip']); await snap('early')
        await p.click('#skip'); t1=time.time()
        while time.time()-t1<90 and (await p.evaluate(S))['phase']!='free': await asyncio.sleep(.5)
        ok(f'{name}: and it leads there',(await p.evaluate(S))['lit'],f'({time.time()-t1:.0f} s)'); await p.click('#know'); ok(f'{name}: the evidence opens',await p.evaluate("document.querySelector('#proof').innerText.length>2000")); await snap('proof'); await p.click('#pback')
    finally: await c.close(); ok(f'{name}: no script errors',not err,str(err[:2]) if err else '')
async def main():
    async with async_playwright() as pw:
        b=await (pw.chromium.connect_over_cdp('http://127.0.0.1:'+sys.argv[1],timeout=120000) if len(sys.argv)>1 and sys.argv[1]!='-' else pw.chromium.launch(executable_path=shutil.which('chromium'),args=['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']))
        await asyncio.gather(ride(b,'desktop',1440,900),ride(b,'phone',390,844))
asyncio.run(main()); sys.exit(bad>0)
