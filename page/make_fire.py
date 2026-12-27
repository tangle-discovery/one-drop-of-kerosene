"""Two sharp pictures of the whole engine alight, a moment apart, for the end of the film. python make_fire.py page.html out-folder port land|port [tier]"""
import asyncio,sys,base64,pathlib
from playwright.async_api import async_playwright
f,out,port,k=sys.argv[1],pathlib.Path(sys.argv[2]),sys.argv[3],sys.argv[4]; tier=sys.argv[5] if len(sys.argv)>5 else '2'; W,H,w,h=(1600,1000,320,200) if k=='land' else (780,1688,156,338)
async def main():
    async with async_playwright() as pw:
        b=await pw.chromium.connect_over_cdp('http://127.0.0.1:'+port,timeout=240000); vw,vh=(1440,900) if k=='land' else (390,844); c=await b.new_context(bypass_csp=True,viewport=dict(width=vw,height=vh)); p=await c.new_page(); p.on('pageerror',lambda e:print('ERR',e,flush=True))
        try:
            await p.add_init_script(f"window.requestAnimationFrame=()=>0;window.STAGE_TIER={tier}"); await p.goto(pathlib.Path(f).resolve().as_uri(),wait_until='commit'); await p.wait_for_function('window.F1',polling=500,timeout=600000)
            await p.evaluate("F1.roar()")
            for i in range(14): await p.evaluate(f"(F1.step(60),F1.shot(1,{w},{h}),1)")          # the light and the vapour settle on a small picture
            for x in 'ab':
                await p.evaluate(f"(F1.shot(1,{W},{H}),1)"); d=await p.evaluate("(()=>{F1.shot(1);return document.querySelector('#gl').toDataURL('image/webp',.86)})()"); (out/f'{k}_{x}.webp').write_bytes(base64.b64decode(d.split(',')[1])); print(k,x,(out/f'{k}_{x}.webp').stat().st_size//1000,'kB',flush=True)
                for i in range(3): await p.evaluate(f"(F1.step(60),F1.shot(1,{w},{h}),1)")
        finally: await c.close()
asyncio.run(main())
