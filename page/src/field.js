// The gas: our axisymmetric solution, resampled into one texture, ray-marched as a glow or shown as a section.
import * as THREE from 'three';
const STOPS = [[0, [12, 16, 40]], [.2, [62, 28, 110]], [.42, [168, 42, 92]], [.65, [238, 104, 44]], [.85, [255, 190, 70]], [1, [255, 246, 205]]];
export const ramp = x => { x = Math.min(1, Math.max(0, x)); let i = 1; while (i < STOPS.length - 1 && STOPS[i][0] < x) i++; const [a, A] = STOPS[i - 1], [b, B] = STOPS[i], w = (x - a) / (b - a); return A.map((c, j) => c + (B[j] - c) * w); };
const NZ = 768, NR = 96, ZT = 1.1;
export function sampler(gas) { return (gas && gas.sample) || null; }
const interp = (X, Y, x) => { if (x <= X[0]) return Y[0]; if (x >= X[X.length - 1]) return Y[Y.length - 1]; let a = 0, b = X.length - 1; while (b - a > 1) { const m = (a + b) >> 1; X[m] <= x ? a = m : b = m; } return Y[a] + (Y[b] - Y[a]) * (x - X[a]) / (X[b] - X[a]); };
// one field block: {z:[..] or z0,dz,nz ; r (normalised by local radius when "s") ; M,T,p with {scale,offset,data}}
function block(b) {
  if (!b) return null; const z = b.z, r = b.r || b.eta || b.s, eta = !b.r, get = k => { const q = b[k] || (b.fields && b.fields[k]); if (!q) return null; if (Array.isArray(q)) { const f = q.flat(); return i => f[i]; } const f = q.data.flat(), sc = q.scale ?? 1, o = q.offset ?? 0; return q.log ? i => Math.exp(f[i] * sc + o) : i => f[i] * sc + o; };
  const names = { M: ['M', 'Mach', 'mach'], T: ['T'], p: ['p', 'P'] }, G = {}; for (const k in names) for (const n of names[k]) G[k] = G[k] || get(n);
  const up = z[0] < z[z.length - 1], nr = r.length, nz = z.length, order = b.order || 'zr';
  return { z0: Math.min(z[0], z[nz - 1]), z1: Math.max(z[0], z[nz - 1]), rmax: r[nr - 1], eta, at(k, zz, rr) {
    let a = 0, c = nz - 1; while (c - a > 1) { const m = (a + c) >> 1; (up ? z[m] <= zz : z[m] >= zz) ? a = m : c = m; } const w = Math.min(1, Math.max(0, (zz - z[a]) / (z[c] - z[a])));
    let d = 0, e = nr - 1; while (e - d > 1) { const m = (d + e) >> 1; r[m] <= rr ? d = m : e = m; } const u = Math.min(1, Math.max(0, (rr - r[d]) / (r[e] - r[d]))), I = order === 'zr' ? (i, j) => i * nr + j : (i, j) => j * nz + i, g = G[k];
    return (g(I(a, d)) * (1 - u) + g(I(a, e)) * u) * (1 - w) + (g(I(c, d)) * (1 - u) + g(I(c, e)) * u) * w; } };
}
export function makeField(D, scene, clip) {
  const gas = D.gas, cz = gas?.contour?.z || [1.07, .5, 0, -.8, -1.6, -2.235, -3.73], cr = gas?.contour?.r || [.495, .495, .444, .77, 1.12, 1.405, 1.777];
  const Z = [...cz], Rr = [...cr]; if (Z[0] > Z.at(-1)) { Z.reverse(); Rr.reverse(); } const zex = Z[0], wall = z => interp(Z, Rr, z);
  const noz = block(gas?.nozzle_field || gas?.nozzle), KEYS = Object.keys(gas?.plumes || {}); let RMAX = 3.2, ZB = -26;
  const ax = gas?.wall || gas?.quasi1d; // fallback: wall arrays
  const LIM = { T: [300, 3600], M: [0, 4.5], p: [Math.log10(2e4), Math.log10(7e6)] };
  function bake(key) {
  const plR = gas?.plumes?.[key], pl = block(plR), pb = plR?.boundary; RMAX = pl ? Math.min(pl.rmax, 9) : 3.2; ZB = pl ? Math.max(-34, pl.z0 - 6) : -26;
  const tex = new Float32Array(NZ * NR * 4), edge = z => pb ? interp([...pb.z].reverse()[0] < pb.z[0] ? [...pb.z].reverse() : pb.z, [...pb.z].reverse()[0] < pb.z[0] ? [...pb.r].reverse() : pb.r, z) : wall(zex) * (1 + .02 * (zex - z));
  for (let i = 0; i < NZ; i++) { const z = ZT + (ZB - ZT) * i / (NZ - 1); for (let j = 0; j < NR; j++) {
    const r = RMAX * j / (NR - 1), o = (i * NR + j) * 4; let T = 290, M = 0, p = 101325, inside = 0;
    if (z >= zex) { const w = wall(z); if (r <= w + .02) { inside = 1; const e = Math.min(1, r / w); if (noz) { T = noz.at('T', z, noz.eta ? e : r); M = noz.at('M', z, noz.eta ? e : r); p = noz.at('p', z, noz.eta ? e : r); } else if (ax) { T = interp([...ax.z], ax.T, z); M = interp([...ax.z], ax.M || ax.Mach, z); p = interp([...ax.z], ax.p, z); } } }
    else { const E = edge(z); inside = r < E ? 1 : Math.exp(-(((r - E) / (.05 + .035 * (zex - z))) ** 2)); if (pl && r <= pl.rmax && z >= pl.z0) { T = pl.at('T', z, r); M = pl.at('M', z, r); p = pl.at('p', z, r); } else if (pl) { const q = pl.z0 + .02; T = pl.at('T', q, Math.min(r, pl.rmax)); M = pl.at('M', q, Math.min(r, pl.rmax)); p = pl.at('p', q, Math.min(r, pl.rmax)); } else { T = 1500; M = 3; p = 9e4; } }
    tex[o] = (T - LIM.T[0]) / (LIM.T[1] - LIM.T[0]); tex[o + 1] = M / LIM.M[1]; tex[o + 2] = (Math.log10(Math.max(p, 1e3)) - LIM.p[0]) / (LIM.p[1] - LIM.p[0]); tex[o + 3] = inside; } }
  const half = new Uint16Array(tex.length); for (let i = 0; i < tex.length; i++) half[i] = THREE.DataUtils.toHalfFloat(Number.isFinite(tex[i]) ? tex[i] : 0); return half; }
  const key0 = KEYS.includes('sea_level') ? 'sea_level' : KEYS[0], X = new THREE.DataTexture(bake(key0), NR, NZ, THREE.RGBAFormat, THREE.HalfFloatType); X.minFilter = X.magFilter = THREE.LinearFilter; X.needsUpdate = true;
  const RB = new Uint8Array(256 * 4); for (let i = 0; i < 256; i++) RB.set([...ramp(i / 255), 255], i * 4); const RT = new THREE.DataTexture(RB, 256, 1); RT.minFilter = RT.magFilter = THREE.LinearFilter; RT.needsUpdate = true;
  const U = { RM: { value: RMAX }, ZB: { value: ZB }, X: { value: X }, RT: { value: RT }, pw: { value: 0 }, tm: { value: 0 }, sel: { value: new THREE.Vector3(1, 0, 0) }, cut: { value: 0 }, zex: { value: zex }, rex: { value: wall(zex) }, cam: { value: new THREE.Vector3() }, n: { value: innerWidth < 761 ? 36 : 64 } };
  const common = `uniform sampler2D X,RT;uniform float pw,tm,cut,zex,rex;uniform vec3 sel;uniform float RM,ZB;const float ZT=${ZT.toFixed(2)};
   vec4 fld(float r,float z){float k=z>zex?1.:max(.12,sqrt(pw));float zz=z>zex?z:zex+(z-zex)/k;return texture2D(X,vec2(r/RM,(zz-ZT)/(ZB-ZT)));}
   float h31(vec3 p){p=fract(p*.3183+.1);p*=17.;return fract(p.x*p.y*p.z*(p.x+p.y+p.z));}
   float ns(vec3 x){vec3 i=floor(x),f=fract(x);f=f*f*(3.-2.*f);return mix(mix(mix(h31(i),h31(i+vec3(1,0,0)),f.x),mix(h31(i+vec3(0,1,0)),h31(i+vec3(1,1,0)),f.x),f.y),mix(mix(h31(i+vec3(0,0,1)),h31(i+vec3(1,0,1)),f.x),mix(h31(i+vec3(0,1,1)),h31(i+vec3(1,1,1)),f.x),f.y),f.z);}`;
  const vol = new THREE.Mesh(new THREE.CylinderGeometry(1.03, 1.03, 1, 24, 1), new THREE.ShaderMaterial({ uniforms: U, transparent: true, depthWrite: false, side: THREE.BackSide, depthTest: false, blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneMinusSrcAlphaFactor,
    vertexShader: 'varying vec3 w;void main(){w=(modelMatrix*vec4(position,1.)).xyz;gl_Position=projectionMatrix*viewMatrix*vec4(w,1.);}',
    fragmentShader: common + `varying vec3 w;uniform vec3 cam;uniform float n;void main(){if(pw<.004)discard;vec3 d=normalize(w-cam);float a=dot(d.xz,d.xz),b=dot(cam.xz,d.xz),c=dot(cam.xz,cam.xz)-RM*RM;float q=b*b-a*c;if(q<0.)discard;q=sqrt(q);float t0=max(0.,(-b-q)/a),t1=(-b+q)/a;
     float yt=zex,yb=ZB;float ta=(yt-cam.y)/d.y,tb=(yb-cam.y)/d.y;t0=max(t0,min(ta,tb));t1=min(t1,max(ta,tb));if(cut>.5){float tc=-cam.z/d.z;if(d.z<0.)t0=max(t0,tc);else t1=min(t1,tc);}if(t1<=t0)discard;
     float s=(t1-t0)/n,j=h31(vec3(gl_FragCoord.xy,fract(tm*7.)*50.));vec3 col=vec3(0.);float tr=1.;
     for(float i=0.;i<n;i++){vec3 p=cam+d*(t0+s*(i+j));float r=length(p.xz),z=p.y,dn=zex-z;vec4 f=fld(r,z);float in_=f.a;if(in_<.01)continue;
       float turb=ns(vec3(p.x*3.,z*1.6+tm*60.,p.z*3.))*.6+ns(vec3(p.x*8.,z*4.+tm*150.,p.z*8.))*.4;float T=f.r;
       float mixl=smoothstep(.8,3.5,dn)*smoothstep(.45,1.05,r/rex);                       // mixing-layer afterburning: drawn, not solved
       float film=smoothstep(.80,.97,r/rex)*(1.-smoothstep(1.2,4.2,dn));                   // fuel-rich turbine exhaust, 3 % of the flow
       float e=pow(max(T,0.),1.6)*(.45+.9*f.b)*4.+mixl*2.2*turb*turb;e*=in_*(1.-.93*film)*exp(-dn*.055);float k=in_*(film*2.6+.25+mixl*.5);
       vec3 c=mix(vec3(1.,.24,.035),vec3(1.,.66,.24),clamp(T*1.5+mixl*.5*(turb-.2),0.,1.));col+=tr*c*e*s*.62*pw*(.6+.8*turb);tr*=exp(-k*s*pw*.7);if(tr<.02)break;}
     gl_FragColor=vec4(col,(1.-tr)*.96);
     #include <tonemapping_fragment>
     #include <colorspace_fragment>
    }` }));
  vol.frustumCulled = false; vol.renderOrder = 5; scene.add(vol);
  const sec = new THREE.Mesh(new THREE.PlaneGeometry(2, 1), new THREE.ShaderMaterial({ uniforms: U, transparent: true, side: THREE.DoubleSide, vertexShader: 'varying vec3 w;void main(){w=(modelMatrix*vec4(position,1.)).xyz;gl_Position=projectionMatrix*viewMatrix*vec4(w,1.);}',
    fragmentShader: common + `varying vec3 w;void main(){if(pw<.004||cut<.5)discard;vec4 f=fld(abs(w.x),w.y);float a=smoothstep(.45,.55,f.a);if(a<.02)discard;float x=dot(sel,f.rgb);if(sel.x>.5)x*=min(1.,pw*3.);gl_FragColor=vec4(texture2D(RT,vec2(clamp(x,.002,.998),.5)).rgb*1.,a*exp(-max(0.,zex-w.y-9.)*.25));gl_FragColor.rgb=pow(gl_FragColor.rgb,vec3(1.));}` }));
  sec.renderOrder = 2; scene.add(sec);
  const fit = () => { vol.scale.set(RMAX, zex - ZB + 1, RMAX); vol.position.y = (zex + ZB) / 2; sec.scale.set(RMAX, ZT - ZB, 1); sec.position.set(0, (ZT + ZB) / 2, -.004); U.RM.value = RMAX; U.ZB.value = ZB; }; fit();
  const throat = new THREE.Mesh(new THREE.SphereGeometry(.1), new THREE.MeshBasicMaterial({ color: 0xffb060 })); throat.visible = false; scene.add(throat);
  const cv = document.querySelector('#scale canvas')?.getContext('2d'); if (cv) for (let i = 0; i < 160; i++) { cv.fillStyle = `rgb(${ramp(i / 159).map(Math.round)})`; cv.fillRect(i, 0, 1, 8); }
  const L = { T: ['27 °C', 'gas temperature', '3,330 °C'], M: ['0', 'Mach number', '4.5'], p: ['0.2 bar', 'pressure, log scale', '70 bar'], W: ['27 °C', 'tube wall, hot face', '577 °C'] };
  let wallOnly = false;
  return { keys: KEYS, plume(k) { X.image.data = bake(k); X.needsUpdate = true; fit(); }, reach: () => RMAX, setVar(k) { wallOnly = k === 'W'; U.sel.value.set(+(k === 'T'), +(k === 'M'), +(k === 'p')); ['s0', 'st', 's1'].forEach((e, i) => document.getElementById(e).textContent = L[k][i]); },
    update(cam, pw, t, cut) { U.pw.value = pw; U.tm.value = t; U.cut.value = cut > .6 ? 1 : 0; U.cam.value.copy(cam.position); vol.visible = pw > .004 && cut <= .6; sec.visible = pw > .004 && cut > .6 && !wallOnly; } };
}
