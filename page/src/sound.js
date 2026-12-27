// The engine's sound, made here from numbers (analysis/sound/recipe.json, written by sound.py). No recordings.
// Pitches are computed, except the chamber's note, which is published (our own sum missed it). Loudness, widths and envelopes are drawn: see analysis/sound/RESULTS.md and page/DRAWN.md.
const clamp = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x)), lerp = (a, b, t) => a + (b - a) * t, PI2 = 2 * Math.PI;
// Pitch falls with the slowdown, then rises by whole octaves to within one octave of the truth, as a musician would transpose it.
export const fold = slow => { if (!(slow > 1) || !isFinite(slow)) return [1, 0]; const k = Math.floor(Math.log2(slow)); return [2 ** k / slow, k]; };
const rng = a => () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
function ifft(re, im) { // in place, power of two
  const n = re.length; for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { [re[i], re[j]] = [re[j], re[i]]; [im[i], im[j]] = [im[j], im[i]]; } }
  for (let m = 2; m <= n; m <<= 1) { const h = m >> 1, w = PI2 / m, cr = new Float64Array(h), ci = new Float64Array(h); for (let k = 0; k < h; k++) { cr[k] = Math.cos(w * k); ci[k] = Math.sin(w * k); }
    for (let i = 0; i < n; i += m) for (let k = 0; k < h; k++) { const a = i + k, b = a + h, x = re[b] * cr[k] - im[b] * ci[k], y = re[b] * ci[k] + im[b] * cr[k]; re[b] = re[a] - x; im[b] = im[a] - y; re[a] += x; im[a] += y; } }
}
const unit = x => { let s = 0; for (const v of x) s += v * v; s = Math.sqrt(s / x.length) || 1; return x.map(v => v / s); };
export function createSound(D, opt = {}) {
  const Q = D.sound, cfg = D.config?.sound || {}, none = { on() {}, off() {}, update() {}, notes: [] }; if (!Q) return none;
  const LV = Q.level, LP = Q.lowpass, J = Q.jet, fuelFull = D.start?.steady?.fuel_kg_s || 740; let c = null, N = null, playing = false, lastT = null, lastCall = 0, tick = -1, rate = 1, timer = 0;
  const evs = [...Object.entries(D.start?.events || {}), ['Cut-off valve', Q.cutoff_t]].filter(([k]) => /valve|igniter|chamber lights/i.test(k));
  const jetDb = st => { const x = Math.log10(Math.max(st, 1e-6)), X = J.st.map(Math.log10), n = X.length; let i = 0; while (i < n - 2 && X[i + 1] < x) i++; return lerp(J.db[i], J.db[i + 1], (x - X[i]) / (X[i + 1] - X[i])); };
  function buffer(x) { const b = c.createBuffer(1, x.length, c.sampleRate); b.copyToChannel(Float32Array.from(x), 0); return b; }
  function jetNoise(seed) { const n = 2 ** 17, re = new Float64Array(n), im = new Float64Array(n), r = rng(seed); for (let k = 1; k < n / 2; k++) { const f = k * c.sampleRate / n; if (f < Q.highpass) continue; const a = 10 ** (jetDb(f * J.d / J.U) / 20), p = PI2 * r(); re[k] = re[n - k] = a * Math.cos(p); im[k] = a * Math.sin(p); im[n - k] = -im[k]; } ifft(re, im); return unit(re); }
  function crackle(seed) { const n = 2 ** 17, x = new Float64Array(n), r = rng(seed), C = Q.crackle; for (let q = 0; q < C.per_s * n / c.sampleRate; q++) { const T = lerp(C.fall_ms[0], C.fall_ms[1], r()) * c.sampleRate / 1e3, i = r() * n | 0, a = Math.min(3, -Math.log(1 - r() + 1e-9)), u = C.rise_ms * c.sampleRate / 1e3; for (let k = 0; k < 8 * T; k++) x[(i + k) % n] += a * (1 - k / T) * Math.exp(-k / T) * (1 - Math.exp(-k / u)); } return unit(x); }
  function white(seed) { const r = rng(seed), x = new Float64Array(2 ** 16); for (let i = 0; i < x.length; i++) x[i] = Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(PI2 * r()); return x; }
  const gain = (v, to) => { const g = c.createGain(); g.gain.value = v; g.connect(to); return g; }, filt = (type, f, q, to) => { const b = c.createBiquadFilter(); b.type = type; b.frequency.value = f; b.Q.value = q; b.connect(to); return b; };
  const loop = (buf, to, at = 0) => { const s = c.createBufferSource(); s.buffer = buf; s.loop = true; s.connect(to); s.start(0, at); return s; };
  function build() {
    const shape = c.createWaveShaper(), k = new Float32Array(2049); for (let i = 0; i < k.length; i++) { const x = (i / 1024 - 1) * 2; k[i] = Q.ceiling * Math.tanh(x / Q.ceiling); } shape.curve = k; // nothing can pass the ceiling
    const vol = gain(clamp(cfg.volume ?? .6), c.destination); shape.connect(vol); const pre = gain(.5, shape), lim = c.createDynamicsCompressor(); lim.threshold.value = -10; lim.knee.value = 6; lim.ratio.value = 12; lim.attack.value = .004; lim.release.value = .2; lim.connect(pre);
    const fade = gain(0, lim), hp = filt('highpass', Q.highpass, .7, fade), airG = gain(1, hp), airF = filt('lowpass', LP.outside, .7, airG), metF = filt('lowpass', LP.outside, .7, hp);
    const gJ = gain(0, airF), gC = gain(0, airF), gM = gain(0, airF), gT = gain(0, metF), gR = gain(0, metF), gP = gain(.55, gR), ev = gain(1, airF);
    const merge = c.createChannelMerger(2); merge.connect(gJ); const b1 = buffer(jetNoise(1)), b2 = buffer(jetNoise(2)), pan = (i, b) => { const g = c.createGain(); g.connect(merge, 0, i); return loop(b, g); };
    const srcs = [pan(0, b1), pan(1, b2), loop(buffer(crackle(3)), gC)], w = buffer(white(4)); const mode = filt('bandpass', Q.mode.hz, Q.mode.q, gM), rush = filt('bandpass', 400, 1, gP); loop(w, mode); loop(w, rush, .7);
    const tones = Q.tones.map(T => { const o = c.createOscillator(), g = gain(0, gT); o.frequency.value = 1; o.connect(g); o.start(); return { T, o, g }; });
    const puls = c.createOscillator(), depth = gain(0, gP.gain); puls.frequency.value = 0; puls.connect(depth); puls.start();
    return { fade, airG, airF, metF, gJ, gC, gM, gT, gR, gP, ev, srcs, mode, rush, tones, puls, depth, w };
  }
  const level = (f, q) => Math.sqrt(c.sampleRate / 2 / (1.57 * f / q)); // brings filtered white noise back to unit strength
  const to = (p, v, tau = .06) => p.setTargetAtTime(v, c.currentTime, tau);
  function thump(big, r) { const t = c.currentTime, d = .12 * big / r, o = c.createOscillator(), g = gain(0, N.ev), [a, b] = big > 1 ? [70, 34] : [95, 48]; o.frequency.setValueAtTime(a * r, t); o.frequency.setTargetAtTime(b * r, t, .4 * d); g.gain.setValueAtTime(0, t); g.gain.linearRampToValueAtTime(LV.event * big, t + .004); g.gain.setTargetAtTime(0, t + .004, d); o.connect(g); o.start(t); o.stop(t + 8 * d); }
  function burst(r) { thump(1, r); const t = c.currentTime, s = c.createBufferSource(), g = gain(0, N.ev); s.buffer = N.w; g.gain.setValueAtTime(0, t); g.gain.linearRampToValueAtTime(LV.event * 1.2, t + .002); g.gain.setTargetAtTime(0, t + .002, .03 / r); s.connect(filt('lowpass', 2500, .7, g)); s.start(t); s.stop(t + .4 / r); }
  function quiet(tau = .25) { if (N) for (const g of [N.gJ, N.gC, N.gM, N.gR]) to(g.gain, 0, tau); if (N) to(N.gT.gain, 0, tau); }
  const S = {
    notes: [`The pitches of the pump, the turbine and the roar are computed from the shaft speed, the blade counts and the size of the jet. Loudness is drawn, and kept moderate.`,
      ...(Q.mode.kind === 'published' ? [`The chamber's own note is not ours. It is the published one, about ${Math.round(Q.mode.hz)} hertz, from the 1960s test logs. Our sum gave ${Math.round(Q.mode.computed_hz)}, which is wrong.`] : []),
      'When time is slowed the pitch falls by the same factor. We then raise it by whole octaves until you can hear it, so the notes keep their places against each other.',
      `The roar of one engine is strongest near ${Math.round(J.hz_peak)} hertz, below what most speakers can play. What you hear is its upper part.`],
    on() {
      if (playing) return; playing = true; if (!c) { const A = opt.context || new (globalThis.AudioContext || globalThis.webkitAudioContext)(); c = A; N = build(); }
      if (!opt.context) { c.resume?.(); clearInterval(timer); timer = setInterval(() => { if (performance.now() - lastCall > 900) quiet(); }, 400); }
      N.fade.gain.cancelScheduledValues(c.currentTime); N.fade.gain.setTargetAtTime(1, c.currentTime, Q.soft_start_s / 3); lastT = null; tick = -1;
    },
    off() { if (!playing) return; playing = false; clearInterval(timer); N.fade.gain.cancelScheduledValues(c.currentTime); N.fade.gain.setTargetAtTime(0, c.currentTime, .08); if (!opt.context) setTimeout(() => { if (!playing) c.suspend(); }, 600); },
    press() { // the hand: a valve knocks over, then a breath of cold vapour. Drawn, not computed.
      if (!playing) return; thump(.8, 1); const t = c.currentTime, s = c.createBufferSource(), g = gain(0, N.ev), f = filt('bandpass', 1900, .6, g); s.buffer = N.w; f.frequency.setTargetAtTime(520, t, .3); g.gain.setValueAtTime(0, t); g.gain.linearRampToValueAtTime(LV.event * .5, t + .03); g.gain.setTargetAtTime(0, t + .06, .3); s.connect(f); s.start(t); s.stop(t + 2);
    },
    update(s) {
      if (!playing) return; if (!opt.context) lastCall = performance.now();
      if (lastT !== null && isFinite(s.slow) && s.t > lastT && s.t - lastT < .4) for (const [k, q] of evs) if (q > lastT && q <= s.t) /igniter/i.test(k) ? burst(rate) : thump(/lights/i.test(k) ? 2 : 1, rate); lastT = s.t;
      if (c.currentTime - tick < .04 && tick >= 0) return; tick = c.currentTime;
      const ice = !isFinite(s.slow) || s.slow > 2e5, liq = s.where === 'liquid', fire = s.where === 'fire'; if (!ice) rate = fold(s.slow)[0]; const z = ice ? LV.frozen : 1, tau = ice ? .3 : .07;
      const n = clamp(s.rpm / Q.full.rpm, 0, 1.1), th = clamp(s.thrust_MN / Q.full.thrust_MN, 0, 1.1), pc = clamp((s.pc_bar - 1.013) / Q.full.pc_bar, 0, 1.1), bench = s.apart > .5 ? 0 : 1;
      to(N.gJ.gain, bench * z * LV.jet * Math.sqrt(th), tau); to(N.gC.gain, ice || liq ? 0 : bench * LV.crackle * th, tau); to(N.gM.gain, bench * z * LV.mode * pc * (fire ? 3 : 1) * level(Q.mode.hz * rate, Q.mode.q), tau); to(N.gT.gain, bench * z * LV.tones * n * n, tau);
      for (const x of N.srcs) to(x.playbackRate, rate, .12); to(N.mode.frequency, Q.mode.hz * rate, .12);
      for (const { T, o, g } of N.tones) { const f = T.per_turn * s.rpm / 60 * rate; to(o.frequency, clamp(f, .5, 19000), .12); to(g.gain, f < 19000 && f > 20 ? T[liq ? 'liquid' : 'out'] : 0, tau); }
      to(N.airF.frequency, liq ? LP.liquid_air : LP.outside, .12); to(N.airG.gain, liq ? LV.air_in_liquid : 1, .12); to(N.metF.frequency, liq ? LP.liquid_metal : LP.outside, .12);
      // inside the liquid: rushing with the local speed; the vanes sweep past at the slowed rate itself, not folded
      const v = s.v ?? 12 * s.fuel_kg_s / fuelFull, R = Q.rush, pump = /inlet|inducer|impeller|volute/.test(s.stage || ''), fc = clamp(R.st * v / .018 * rate, R.min_hz, R.max_hz); to(N.gR.gain, liq ? z * LV.rush * Math.sqrt(clamp(v / 20, 0, 2)) * level(fc, 1) : 0, tau); to(N.rush.frequency, fc, .12);
      const beat = ice ? 0 : 6 * s.rpm / 60 / Math.max(1, s.slow); to(N.puls.frequency, Math.min(beat, 60), .12); to(N.depth.gain, liq && beat < 40 && !ice ? (pump ? .5 : .15) : 0, tau);
    },
  };
  if (!opt.context && globalThis.document) document.addEventListener('visibilitychange', () => { if (playing && c) document.hidden ? c.suspend() : c.resume(); });
  return S;
}
