"""Steps the whole ride by the clock, without drawing, and asks at every instant: is the drop you are riding with still in the picture?
python check_view.py [port] [page.html]"""
import asyncio,json,pathlib,shutil,sys
from playwright.async_api import async_playwright
R=pathlib.Path(__file__).resolve().parents[1]; f=pathlib.Path(sys.argv[2] if len(sys.argv)>2 else R/'page/index.html').resolve(); E=json.loads((R/'analysis/drop/drop.json').read_text())['enter_t']; bad=0
JS="""E=>{const g=F1.ride.group.children.find(o=>o.material?.uniforms?.sh),v=g.position.clone(),out=[];F1.seek(E-.4);F1.grip(true);while(F1.state().t<E+.002)F1.step(16);
for(let k=0;k<9000;k++){F1.step(16);const s=F1.state();if(s.t>=F1.ride.fire)break;F1.cam.updateMatrixWorld();g.getWorldPosition(v).project(F1.cam);out.push([+s.t.toFixed(5),F1.ride.stageOf(s.t),+v.x.toFixed(2),+v.y.toFixed(2),v.z<1?1:0])}return out}"""
async def one(b,name,w,h):
    global bad
    c=await b.new_context(bypass_csp=True,viewport=dict(width=w,height=h)); p=await c.new_page(); p.set_default_timeout(280000)
    try:
        await p.add_init_script("window.FILM=false;window.requestAnimationFrame=()=>0;window.STAGE_TIER=0"); await p.goto(f.as_uri(),wait_until='commit'); await p.wait_for_function('window.F1',polling=300); a=await p.evaluate(JS,E)
    finally: await c.close()
    out=[r for r in a if not r[4] or abs(r[2])>.92 or abs(r[3])>.92]; runs=[]
    for i,r in enumerate(a):
        o=not r[4] or abs(r[2])>.92 or abs(r[3])>.92
        if o and runs and runs[-1][1]==i-1: runs[-1][1]=i
        elif o: runs.append([i,i])
    long=[(a[i][1],a[i][0],a[j][0],round((j-i+1)*.016,2)) for i,j in runs]; ok=len(a)>500 and not [q for q in long if q[3]>.25]; bad+=not ok
    print(('ok  ' if ok else 'FAIL'),f'view: {name}: the drop stays in the picture ({len(a)} instants, {100*len(out)/max(1,len(a)):.1f} % outside'+(f'; stage, from, to, seconds: {long}' if long else '')+')',flush=True)
async def main():
    async with async_playwright() as pw:
        b=await (pw.chromium.connect_over_cdp('http://127.0.0.1:'+sys.argv[1],timeout=120000) if len(sys.argv)>1 and sys.argv[1]!='-' else pw.chromium.launch(executable_path=shutil.which('chromium'),args=['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']))
        await asyncio.gather(one(b,'wide',1440,900),one(b,'tall',390,844))
asyncio.run(main()); sys.exit(bad>0)
