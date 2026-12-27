"""Films the ride from our own page at its best quality, a picture for every eighth or quarter of a second of holding, for computers that have no graphics chip.
python make_film.py page.html out-folder port width height first last      frames first..last-1; every worker steps the same ride, so parts can be made side by side"""
import os,asyncio,sys,base64,pathlib,json,time
from playwright.async_api import async_playwright
f,out,port,w,h,a,b=sys.argv[1],pathlib.Path(sys.argv[2]),sys.argv[3],*map(int,sys.argv[4:8]); N=int(os.environ.get("STEPS",8)); FR=f"for(let i=0;i<{N-1};i++)F1.step(16);"     # steps of 16 ms, the last one drawn: a picture every 128 ms, or 256 ms for the tall film
async def main():
    async with async_playwright() as pw:
        br=await pw.chromium.connect_over_cdp('http://127.0.0.1:'+port,timeout=240000); c=await br.new_context(bypass_csp=True,viewport=dict(width=w,height=h)); p=await c.new_page(); p.on('pageerror',lambda e:print('ERR',e,flush=True))
        try:
            await p.add_init_script("window.requestAnimationFrame=()=>0;window.STAGE_TIER=%s"%os.environ.get("TIER","2")); await p.goto(pathlib.Path(f).resolve().as_uri(),wait_until='commit'); await p.wait_for_function('window.F1',polling=300,timeout=300000)
            await p.evaluate("()=>{const e=F1.ride.stages.inlet;window.ENTER=F1.enter??%s;F1.seek(ENTER-.4);F1.grip(true);while(F1.state().t<ENTER)F1.step(16);window.row=()=>{const s=F1.state(),i=F1.ride.sample(s.t);return [s.phase,+s.t.toFixed(6),i.stage,+i.v.toPrecision(4),+(i.p||0).toPrecision(4),i.T?Math.round(i.T):0,Math.round(s.slow)]}}"%json.load(open(pathlib.Path(__file__).resolve().parents[1]/'analysis/drop/drop.json'))['enter_t'])
            await p.evaluate(f"()=>{{for(let k=0;k<{max(0,a-4)}*{N};k++)F1.step(16)}}")
            for k in range(max(0,a-4),b):
                t=time.time(); u,r=await p.evaluate(f"()=>{{{FR}F1.shot(1);return [{'null' if k<a else 'document.querySelector(`#gl`).toDataURL(`image/webp`,.95)'},row()]}}")
                if r[0]!='in': print('ride over at',k,flush=True); break
                if k<a: continue
                (out/f'{k:04d}.webp').write_bytes(base64.b64decode(u.split(',')[1])); (out/f'{k:04d}.json').write_text(json.dumps(r)); print(k,r,f'{time.time()-t:.1f} s',flush=True)
        finally: await c.close()
asyncio.run(main())
