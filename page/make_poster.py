"""Photographs our own page's opening view, at full resolution, for the picture shown while the engine loads. python make_poster.py [port of a running headless Chromium] [land|port]"""
import asyncio,sys,base64,pathlib,io
from PIL import Image
from playwright.async_api import async_playwright
H=pathlib.Path(__file__).parent
async def main():
    async with async_playwright() as pw:
        b=await (pw.chromium.connect_over_cdp('http://127.0.0.1:'+sys.argv[1],timeout=240000) if len(sys.argv)>1 else pw.chromium.launch(args=['--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']))
        for name,W,H_,w,h in(('land',2560,1600,1280,800),('port',1170,2532,420,910)):
            if len(sys.argv)>2 and name!=sys.argv[2]: continue
            c=await b.new_context(bypass_csp=True,viewport=dict(width=w,height=h)); p=await c.new_page(); await p.add_init_script("window.requestAnimationFrame=()=>0;window.STAGE_TIER=2")
            await p.goto((H/'index.html').as_uri(),wait_until='commit'); await p.wait_for_function('window.F1',polling=500,timeout=600000)
            await p.evaluate(f'(F1.shot(5,{w},{h}),1)'); d=await p.evaluate(f'F1.shot(2,{W},{H_})');  # the eye settles on a small picture, then one frame at full size
            (H/f'poster_{name}.jpg').write_bytes(base64.b64decode(d.split(',')[1])); await c.close(); Image.open(H/f'poster_{name}.jpg').save(H/f'poster_{name}.webp',quality=82,method=6); print(name,flush=True)
asyncio.run(main())
