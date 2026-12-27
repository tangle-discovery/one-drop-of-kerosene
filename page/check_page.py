"""Opens page/index.html in a headless browser at phone size and checks what must stay true.
Budgets: file under 7 MiB, no network, no script errors, finished picture before the engine, at most 200,000 triangles and 120 draw calls,
holding moves time, letting go stops it, the ride reaches the fire, the evidence opens. Uses the cheapest drawing tier. About a minute.
python check_page.py [port of a running headless Chromium]"""
import asyncio,sys,json,time,pathlib,os,shutil
from playwright.async_api import async_playwright
F=pathlib.Path(os.environ["PAGE"]) if "PAGE" in os.environ else pathlib.Path(__file__).with_name("index.html"); bad=0
def ok(name,x,note=''):
    global bad; bad+=not x; print(f"{'ok  ' if x else 'FAIL'} page: {name} {note}",flush=True)
def timed(name,x,note=''):   # a time limit judges the page only when the machine is not swamped
    l,n=os.getloadavg()[0],os.cpu_count()
    if x or l<1.5*n: ok(name,x,note)
    else: print(f'note page: {name}: OVER THE LIMIT but not judged, load {l:.0f} on {n} cores {note}',flush=True)
async def main():
    f=pathlib.Path(__file__).parents[1]/'frontier.jsonl'; rows=[json.loads(l) for l in f.read_text().splitlines() if l.strip()] if f.exists() else []
    ok('size under 7 MiB',F.stat().st_size<7*2**20,f'({F.stat().st_size/1e6:.2f} MB)'); t=F.read_text(); ok('finished picture comes first',0<t.find('--land:url(data:image/')<t.find('id="glb"'))
    async with async_playwright() as pw:
        exe=shutil.which('chromium'); b=await (pw.chromium.connect_over_cdp('http://127.0.0.1:'+sys.argv[1]) if len(sys.argv)>1 else pw.chromium.launch(executable_path=exe,args=['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']))
        c=await b.new_context(bypass_csp=True,viewport=dict(width=390,height=844),has_touch=True); p=await c.new_page(); err=[];net=[]
        p.on('pageerror',lambda e:err.append(str(e)[:200])); p.on('request',lambda r:net.append(r.url[:80]) if not r.url.startswith(('file:','data:','blob:')) else None)
        await p.add_init_script("window.requestAnimationFrame=()=>0;window.STAGE_TIER=0")
        try:
            t0=time.time(); await p.goto(F.as_uri(),wait_until='commit'); await p.wait_for_function("document.documentElement.dataset.live",polling=100,timeout=80000); live=time.time()-t0
            fp=await p.evaluate("performance.getEntriesByName('first-contentful-paint')[0]?.startTime??1e9"); timed('finished picture on screen within 3 s',fp<3000,f'({fp/1000:.1f} s)'); timed('first live frame in software within 20 s',live<20,f'({live:.1f} s)'); await p.wait_for_function('window.F1',polling=100,timeout=60000)
            ok('the page is the historic engine, not a what-if','"whatif":{' not in F.read_text())
            ok('the finished picture stays until the live engine can match it',await p.evaluate("getComputedStyle(document.querySelector('#poster')).visibility==='visible'&&!document.querySelector('#gl').classList.contains('on')"))
            ms=await p.evaluate("()=>{const s=document.querySelector('#scene'),t=performance.now();F1.grip(true);const n=s.getAnimations().length,d=performance.now()-t;F1.grip(false);F1.restart();return n?d:-1}"); ok('pressing is answered within a tenth of a second',0<=ms<100,f'({ms:.0f} ms to start the tremor)')
            r=json.loads(await p.evaluate("""(()=>{const F=F1,o={},I=F.R.info;I.autoReset=false;const count=(k,f)=>{f();I.reset();F.shot(1,98,211);o[k]=[I.render.triangles,I.render.calls]};
              count('outside',()=>0);count('pump',()=>F.at('impeller',.5));count('chamber',()=>F.at('fire',.4));count('roar',()=>F.roar());
              F.roar();F.toBench('apart');o.moving=[0,0];for(let i=0;i<4;i++){F.step(33);I.reset();F.shot(1,98,211);o.moving=[Math.max(o.moving[0],I.render.triangles),Math.max(o.moving[1],I.render.calls)]}document.querySelector('#done').click();
              o.tales=PLACES.map(([id,k])=>{const got=new Set();for(let j=0;j<3&&!got.has(id);j++){F.at(k,.5);F.grip(true);for(let i=0;i<6;i++)F.step();F.grip(false);for(let i=0;i<45;i++)F.step();got.add(F.tale())}return got.has(id)?'':id}).filter(x=>x);
              F.roar();F.restart();F.roar();const out=new Set();for(let i=0;i<3900;i++){F.step(33);out.add(F.tale())}o.out=OUT.filter(x=>!out.has(x));
              const run=n=>{for(let i=0;i<n;i++)F.step()};F.restart();const t0=F.state().t;F.grip(true);run(40);const t1=F.state().t;F.grip(false);run(30);const t2=F.state().t;run(5);const t3=F.state().t;
              F.at('doublet',.9);F.grip(true);let n=0;const seen=new Set();while(F.state().phase!=='free'&&n++<900){F.step();seen.add(F.state().phase)}
              document.querySelector('#know').click();o.proof=document.querySelector('#proof').innerText.length;document.querySelector('#pback').click();
              o.t=[t0,t1,t2,t3];o.n=n;o.seen=[...seen];o.wide=document.documentElement.scrollWidth;return JSON.stringify(o)})()""".replace('PLACES',json.dumps([[q['id'],q['place']] for q in rows if q['place']!='outside'])).replace('OUT.filter',json.dumps([q['id'] for q in rows if q['place']=='outside'])+'.filter')))
            for k in('outside','pump','chamber','roar','moving'): ok(f'drawing budget, {k}',r[k][0]<=200000 and r[k][1]<=120,f'({r[k][0]:,} triangles, {r[k][1]} draws)')
            ok('holding runs time',r['t'][1]>r['t'][0]+.05,str([round(x,3) for x in r['t']])); ok('letting go stops time',abs(r['t'][3]-r['t'][2])<1e-4)
            ok('the ride ends at the whole engine','free' in r['seen'],f"({r['n']} steps, {r['seen']})"); ok('evidence opens',r['proof']>2000); ok(f'all {len(rows)} stories come up where they belong',rows and not r['tales'] and not r['out'],str(r['tales']+r['out']) if r['tales'] or r['out'] else ''); ok('no sideways scroll at 390 px',r['wide']<=390)
        finally: await c.close()
        ok('no script errors',not err,str(err[:2]) if err else ''); ok('no network',not net,str(net[:3]) if net else '')
asyncio.run(main()); sys.exit(bad>0)
