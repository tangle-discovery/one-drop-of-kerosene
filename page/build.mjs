// Gathers computed results + CAD into one self-contained page/index.html. Run: node build.mjs
import zlib from 'node:zlib'; import crypto from 'node:crypto';
import fs from 'fs'; import path from 'path'; import { fileURLToPath } from 'url'; import esbuild from 'esbuild';
const here = path.dirname(fileURLToPath(import.meta.url)), R = path.join(here, '..');
const has = p => fs.existsSync(path.join(R, p)), txt = p => fs.readFileSync(path.join(R, p), 'utf8');
const js = (p, d = null) => has(p) ? JSON.parse(txt(p).replace(/\bNaN\b/g, 'null')) : d;
const jsonl = p => { const f = path.isAbsolute(p) ? p : path.join(R, p); return fs.existsSync(f) ? fs.readFileSync(f, 'utf8').split('\n').filter(x => x.trim()).map(x => JSON.parse(x)) : []; };
function csv(p) {
  if (!has(p)) return [];
  const rows = []; let f = '', r = [], q = false; const s = txt(p).replace(/^#.*\n/gm, '');
  for (let i = 0; i < s.length; i++) { const c = s[i];
    if (q) { if (c === '"') { if (s[i + 1] === '"') { f += '"'; i++; } else q = false; } else f += c; }
    else if (c === '"') q = true; else if (c === ',') { r.push(f); f = ''; }
    else if (c === '\n') { r.push(f.replace(/\r$/, '')); rows.push(r); r = []; f = ''; } else f += c; }
  if (f || r.length) { r.push(f); rows.push(r); }
  const h = rows.shift(); return rows.filter(x => x.length > 1).map(x => Object.fromEntries(h.map((k, i) => [k.trim(), (x[i] ?? '').trim()])));
}
const bal = js('analysis/balance/results.json');
const data = {
  start: js('analysis/balance/start.json'), balance: bal, gas: js('analysis/gas/web.json'), thermal: js('analysis/thermal/web.json'),
  parts: csv('parts.csv'), masses: csv('cad/masses.csv'), build: js('build.json'), proof: js('page/proof.json'), drop: js('analysis/drop/drop.json'), config: js('page/ride.config.json'), sound: js('analysis/sound/recipe.json'), frontier: jsonl(process.env.FRONTIER || 'frontier.jsonl'),
};
for (const k in data.gas?.plumes || {}) if (data.gas.plumes[k].stale || data.gas.plumes[k].altitude_m > 0) delete data.gas.plumes[k];   // the page only fires on the ground
// remixes: the chosen traveller may bring its own slowdown, words and entry time; a what-if replaces the balance and the start, and says so on screen
{ const c = data.config, t = c?.travellers?.[c.traveller]; if (t) { c.slowdown = { ...c.slowdown, ...t.slowdown }; c.words = { ...t.words, ...c.words }; c.colour = t.colour; } const w = process.env.WHATIF ? js('remix/out/whatif.json') : null; /* only remix.sh asks for this: a leftover file must never turn the historic page into a what-if */ if (w) { data.start = w.start; data.whatif = { title: w.title, changes: w.changes, results: w.results }; } }
const out = await esbuild.build({ entryPoints: [path.join(here, 'src/main.js')], bundle: true, minify: !process.env.PLAIN, write: false, format: 'iife', target: 'es2020', legalComments: 'none', alias: { '#stage': './src/' + (has('page/src/stage.js') && process.env.STAGE !== 'basic' ? 'stage.js' : 'stage_basic.js'), '#sound': './src/' + (has('page/src/sound.js') ? 'sound.js' : 'sound_none.js') }, absWorkingDir: here });
const gz = f => has(f) ? zlib.gzipSync(fs.readFileSync(path.join(R, f)), { level: 9 }).toString('base64') : '';
const split = has('cad/out/f1_core.glb') && has('cad/out/f1_rest.glb'), glb = gz(split ? 'cad/out/f1_core.glb' : 'cad/out/f1_web.glb'), glbrest = split ? gz('cad/out/f1_rest.glb') : '', glbin = gz('cad/out/ride_web.glb');
const jpg = f => { const w = f.replace('.jpg', '.webp'); return has(w) ? `url(data:image/webp;base64,${fs.readFileSync(path.join(R, w)).toString('base64')})` : has(f) ? `url(data:image/jpeg;base64,${fs.readFileSync(path.join(R, f)).toString('base64')})` : 'none'; }, poster = `:root{--land:${jpg('page/poster_land.jpg')};--port:${jpg(has('page/poster_port.jpg') ? 'page/poster_port.jpg' : 'page/poster_land.jpg')};--fland:${jpg('page/first_land.jpg')};--fport:${jpg('page/first_port.jpg')}}`;
const css = fs.readFileSync(path.join(here, 'src/style.css'), 'utf8'), body = fs.readFileSync(path.join(here, 'src/body.html'), 'utf8');
// the film for computers without a graphics chip: only if it shows exactly this journey under exactly these lights
export const journey = () => crypto.createHash('sha256').update(txt('analysis/drop/drop.json') + JSON.stringify(data.config?.light ?? null) + JSON.stringify(data.config?.slowdown ?? null)).digest('hex').slice(0, 16);
let film = ''; if (has('page/film/track.json') && !data.whatif) { const M = js('page/film/track.json'); if (M.journey === journey()) { for (const k of ['land', 'port']) if (M[k]) { M[k].src = fs.readFileSync(path.join(R, `page/film/${k}.webm`)).toString('base64'); M[k].fire = ['a', 'b'].map(x => `page/film/${k}_${x}.webp`).filter(has).map(f => fs.readFileSync(path.join(R, f)).toString('base64')); } film = `<script type="application/json" id="film">${JSON.stringify(M)}</script>`; } else console.log('film left out: it was made for another journey'); }
if (process.argv.includes('--journey')) { console.log(journey()); process.exit(0); }
// The page also runs in a sealed frame: no network at all, it asks for its height, and links turn into plain text there.
const CSP = `<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data:; font-src data:; media-src data: blob:">`;
const FRAME = `<script>function noNetwork(){return Promise.reject(new Error("this page never uses the network"))}if(parent!==window){const h=()=>{const w=innerWidth;if(w)parent.postMessage({type:'disco-resize',height:Math.round(Math.max(200,Math.min(900,w<400?w*2.1:w<700?w*1.6:w*.64)))},'*')};h();addEventListener('load',h);addEventListener('resize',h);addEventListener('click',e=>{const a=e.target.closest&&e.target.closest('a[href]');if(a){e.preventDefault();a.replaceWith(a.textContent+' ('+a.getAttribute('href')+') ')}},true)}</script>`;
const still = s => s.replaceAll('fetch(', 'noNetwork(');
const NOTICE = `<!--
three.js 0.170.0 is inside this page.

The MIT License

Copyright (c) 2010-2024 three.js authors

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
-->`;
const safe = s => s.replace(/<\/(script)/gi, '<\\/$1');
const html = `<!doctype html><html lang="en"><head><meta charset="utf-8">${CSP}<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">
<meta name="description" content="The Saturn V F-1 engine, rebuilt from NASA and Rocketdyne documents and run from its own computed balance."><title>The F-1, running</title>
<style>${poster}${css}</style></head><body>${FRAME}${body}
<script type="application/json" id="data">${safe(JSON.stringify(data)).replace(/</g, '\\u003c')}</script>
${film}<script type="text/plain" id="glb">${glb}</script><script type="text/plain" id="glbrest">${glbrest}</script><script type="text/plain" id="glbin">${glbin}</script><script>${safe(still(out.outputFiles[0].text))}</script>${NOTICE}</body></html>`;
const dest = process.env.OUT || path.join(here, 'index.html'); fs.writeFileSync(dest, html);
console.log('index.html', (html.length / 1e6).toFixed(2), 'MB; have', Object.entries(data).filter(([, x]) => x && (x.length ?? 1)).map(x => x[0]).join(' '), 'glb', (glb.length / 1e6).toFixed(2));
if (html.length > 7 * 1024 * 1024) { console.error('over 7 MiB'); process.exit(1); }   // newer versions of Node pack the same model a little looser
