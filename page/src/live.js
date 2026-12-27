// What a part is doing at this instant, from the start calculation; steady losses scale with flow squared.
const n = (x, d = 0) => x.toLocaleString('en', { maximumFractionDigits: d, minimumFractionDigits: d }), bar = x => n(Math.max(0, x), x < 10 ? 1 : 0) + ' bar', C = K => n(K - 273) + ' °C', PSI = .0689476;
export function liveFor(id, s, f, D) {
  const lox = s.lox_kg_s, rp = s.fuel_kg_s, q = lox / f.lox_kg_s, w = rp / f.fuel_kg_s, gg = s.gg_lox + s.gg_fuel, sp = ['Shaft speed', n(s.rpm) + ' rpm'], a = [], st = D.thermal || {};
  const share = s.turb_MW;
  if (/^lox-(inlet)/.test(id)) a.push(['LOX passing', n(lox + s.gg_lox) + ' kg/s'], ['Inlet pressure', '4.5 bar'], ['Temperature', '−183 °C']);
  else if (/^lox-(inducer|impeller|volute)/.test(id)) a.push(sp, ['LOX passing', n(lox + s.gg_lox) + ' kg/s'], ['Discharge', bar(s.po_bar)]);
  else if (/^lox-(duct|valve)/.test(id)) a.push(['LOX passing', n(lox / 2) + ' kg/s'], ['Pressure', bar(s.po_bar)], ...(/valve/.test(id) ? [['Open', n(s.yLOX * 100) + ' %']] : []));
  else if (/^fuel-(inducer|impeller|volute)/.test(id)) a.push(sp, ['Kerosene passing', n(rp + s.gg_fuel) + ' kg/s'], ['Discharge', bar(s.pf_bar)]);
  else if (/^fuel-inlet/.test(id)) a.push(['Kerosene passing', n((rp + s.gg_fuel) / 2) + ' kg/s'], ['Inlet pressure', '3.1 bar']);
  else if (/^fuel-(duct|valve)/.test(id)) a.push([s.glycol > .02 && rp > 1 ? 'Kerosene, pushing glycol ahead' : 'Kerosene passing', n(rp / 2) + ' kg/s'], ['Pressure', bar(s.pf_bar)], ...(/valve/.test(id) ? [['Open', n(s.yFUEL * 100) + ' %']] : []));
  else if (/turbine-wheel|stator|turbine-manifold/.test(id)) a.push(...(/wheel/.test(id) ? [sp, ['Mean blade speed', n(Math.PI * .8865 * s.rpm / 60) + ' m/s']] : []), ['Hot gas', n(gg) + ' kg/s'], ['Turbine power', n(s.turb_MW, 1) + ' MW'], ['Gas arriving', C(s.tgg_K)]);
  else if (/^shaft|bearing/.test(id)) a.push(sp, ['Power carried', n(s.turb_MW, 1) + ' MW'], ['Torque', n(s.rpm > 50 ? s.turb_MW * 1e3 / (s.rpm * Math.PI / 30) : 0, 1) + ' kN·m']);
  else if (/^gas-gen|gg-/.test(id)) a.push(['LOX in', n(s.gg_lox, 1) + ' kg/s'], ['Kerosene in', n(s.gg_fuel, 1) + ' kg/s'], ['Pressure', bar(s.pgg_bar)], ['Gas temperature', C(s.tgg_K)]);
  else if (/heat-ex|exhaust-man/.test(id)) a.push(['Turbine exhaust', n(gg) + ' kg/s'], ['Pressure, our estimate', bar(1 + 3 * gg / (f.gg_lox + f.gg_fuel))]);
  else if (/nozzle-ext/.test(id)) a.push(['Exhaust film', n(gg) + ' kg/s'], ['Thrust', n(s.thrust_MN, 2) + ' MN']);
  else if (/tubes|jacket|hatband|return|fuel-man/.test(id)) a.push(['Kerosene in tubes', n(rp * .7) + ' kg/s'], ['Bypass straight to injector', n(rp * .3) + ' kg/s'], ['Chamber behind it', bar(s.pc_bar)]);
  else if (/inject|baffle|dome/.test(id)) a.push(['LOX through', n(lox) + ' kg/s'], ['Kerosene through', n(rp) + ' kg/s'], ['LOX pressure drop', bar(312 * PSI * q * q)], ['Fuel pressure drop', bar(96 * PSI * w * w)], ['Chamber', bar(s.pc_bar)]);
  else if (/gimbal|outrigger/.test(id)) a.push(['Thrust', n(s.thrust_MN, 2) + ' MN'], ['That is', n(s.thrust_MN * 1e6 / 9.81 / 1000) + ' tonnes']);
  else if (/hypergol/.test(id)) a.push(['Fuel pump discharge', bar(s.pf_bar)], ['State', s.t > (D.start?.events?.['Igniter opens'] ?? 9) ? 'used' : 'waiting']);
  return a;
}
