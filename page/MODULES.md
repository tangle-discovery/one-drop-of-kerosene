# Page modules

One file is published (`index.html`), built by `node build.mjs` from `src/`. World axes: y up, engine axis is y, throat at y = 0, turbopump at +x, GG side is +z (CAD -y). Metres, seconds, kelvin.

| File | Job |
|---|---|
| `main.js` | load CAD, clock, state, wiring |
| `ride.js` | the drop: path, camera, tunnel, words |
| `stage.js` | place, light, materials, frost, heat, plume, bloom, grain, exposure |
| `sound.js` | Web Audio synthesis from the computed state |
| `proof.js`, `live.js` | evidence page, what a part is doing now |

`createStage({ THREE, renderer, scene, camera, parts, D, small, clip })` returns
- `material(id)`: a material for that part (main.js assigns it; honours `clippingPlanes:[clip]`),
- `update(s)`: called every frame,
- `render()`: draws the frame, including post-processing,
- `resize(w, h, pixelRatio)`, `quality(q)` with q 0..1, lowered by main.js on slow devices.

`createSound(D)` returns `{ on(), off(), update(s) }`. No sound until `on()` is called from a click.

The state `s` handed to both, every frame:
`t` engine time in s; `dt` screen seconds since last frame; `slow` how many times slower than life (Infinity when frozen); `rpm, pc_bar, pgg_bar, po_bar, pf_bar, thrust_MN, lox_kg_s, fuel_kg_s, gg_lox, gg_fuel, tgg_K, glycol` from the start table; `power` = chamber pressure / full (0..1); `where` = 'outside' | 'liquid' | 'fire'; `stage` name of the passage; `cut` 0..1; `apart` 0..1; `wall` true for the tube-wall heat view.
Everything that moves or glows is a function of `s` and of files in `analysis/`. Anything only drawn is listed in `page/DRAWN.md`, one line each, with the reason.
