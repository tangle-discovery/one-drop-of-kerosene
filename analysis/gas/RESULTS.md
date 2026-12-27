# Gas dynamics of the F-1: results

Written by report.py from results.json, combustion.json and validation/gas. "Computed" means these scripts. The gas is ideal LOX/RP-1 at mixture ratio 2.40 in chemical equilibrium unless a line says frozen. The flow is inviscid.

## Misses first

- Validation jet at Mach 2.5, pj/pa 4.08, flat shock measured at 4.28 diameters. On ordinary cells our solver can settle on a plain crossing at 5.22, +22.1 %. That is our grid's fault. With finer cells on the axis a flat shock grows, last at 4.23 diameters: stopped (over the last 3,000 steps: shock +0.5 %, disc radius +0.0 %), -1.2 % against the measurement.
- The same fault hid a flat shock in the full-pressure plume, at its second shock: 13.2 m below the exit, radius 0.31 m, stopped (over the last 3,000 steps: shock +0.3 %, disc radius +0.0 %). The flame drawn on the page does not show it.
- Overexpanded validation jet (Mach 2.5, pj/pa 0.56): Mach disc at 0.72 diameters, measured 0.61, +18.0 %. Refining from 130x50 to 230x88 did not help. Not explained. The F-1 at sea level is also overexpanded, so its first shock may be too far down as well.
- Mean exit pressure 7.7 psia against 9.6 published, -19.5 %; the wall value agrees. See below.
- Exit temperature +1022 F against the published figure in equilibrium flow, +101 F in frozen flow.
- Last wall tap of the validation cone: 16 % low (finite volume), 18 % low (characteristics).
- The start plumes at 15 and 40 % pressure are not converged, and no photograph was found to check any plume against.

## Against published and measured values

| Value | Ours | Theirs | Error | Kind of theirs |
|---|---|---|---|---|
| Characteristic velocity c*, ideal | 5921 ft/s | 5,451 ft/s | +8.6 % | published rating; the ratio 0.921 is the c* efficiency (0.942 against frozen flow) |
| Exit temperature, equilibrium | 2944 F | 1,922 F | +1022 F | published |
| Exit temperature, frozen | 2023 F | 1,922 F | +101 F | published |
| Throat temperature, equilibrium / frozen | 5690 / 5411 F | 5,328 F | +362 / +83 F | published |
| Chamber temperature | 6046 F | 5,970 F | +76 F | published |
| Sea-level thrust, finite volume | 1,492,112 lbf | 1,522,000 lbf | -2.0 % | published rating |
| Sea-level thrust, characteristics | 1,483,159 lbf | 1,522,000 lbf | -2.6 % | published rating |
| Vacuum thrust, finite volume | 1,718,172 lbf | 1,748,200 lbf | -1.7 % | published (NTRS 20140011656) |
| Vacuum thrust, characteristics | 1,709,219 lbf | 1,748,200 lbf | -2.2 % | published |
| Exit pressure at the wall | 9.37 psia | 9.6 psia | -2.3 % | published; which point it means is not stated |
| Exit pressure, area mean of the core | 7.73 psia | 9.6 psia | -19.5 % | published |
| Apollo 15 thrust, mean of five engines, standard sea level | 1,492,112 lbf | 1,512,000 lbf (sd 11,000) | -1.3 % | reconstructed by NASA from flight data; not tuned to |
| Apollo 15 acceleration at outboard cutoff | 38.26 m/s2 | 38.97 m/s2 | -1.8 % | measured in flight, not tuned to; uses the flight mass and flow |

The thrust above leaves out wall friction. By flat-plate formula that costs about 15,214 lbf (losses.py), which would take sea-level thrust to about 1,476,898 lbf, -3.0 % against the rating.

## Three ways to the same thrust (vacuum, no turbine exhaust)

| Method | lbf | Exit pressure, psia |
|---|---|---|
| Hand formula, gamma 1.222 from the published temperatures | 1,681,400 | 6.2 (uniform) |
| One-dimensional, equilibrium gas | 1,727,662 | 7.2 (uniform) |
| Characteristics | 1,692,307 | 9.4 at the wall |
| Finite volume Euler | 1,700,647 | 9.4 at the wall |
| Finite volume, frozen gas | 1,647,093 | 8.5 at the wall |

They span 3 to 5 %. Turbine exhaust adds 19,136 lbf in vacuum: 167 lb/s leaving at 900 m/s in a layer 24 mm thick, treated as a separate one-dimensional stream.

## Grid convergence

| Grid | Vacuum thrust, lbf | Wall exit pressure, psia |
|---|---|---|
| finite volume 80x26 | 1,716,696 | 9.78 |
| finite volume 120x39 | 1,717,931 | 9.45 |
| finite volume 180x58 | 1,718,172 | 9.37 |
| characteristics, rays: 40 | 1,708,979 | 9.36 |
| characteristics, rays: 80 | 1,709,306 | 9.43 |
| characteristics, rays: 160 | 1,709,219 | 9.44 |

The finest finite-volume run with exhaust film stopped with its residual level at about 6e-7, not at the 3e-8 the others reached.

The characteristics thrust is taken from wall pressure. Integrating its exit plane instead gives 1,665,310 lbf, 1.6 % less, because the method cannot conserve momentum through the weak shocks the slot step makes.

## Why 7.7 and not 9.6 psia at the exit

The pressure is far from uniform across the exit: 1.3 psia on the axis, 9.4 at the wall. One-dimensional flow at 16:1 gives 7.2, so no uniform ideal flow at 982 psia and 16:1 gives 9.6; it would need an area ratio near 12.9. The manual prints "thrust chamber exit pressure (16:1) 9.6 psia" without saying where. Our wall value is within 2 %, so a wall reading is a likely meaning, but that is our inference. NASA's own 1993 calculations (NTRS 19950017010 p1448) also average below 9.6:

| psia | axis | 20 in | 40 in | 60 in | wall | area mean |
|---|---|---|---|---|---|---|
| ours | 1.3 | 4.1 | 5.9 | 10.5 | 9.5 | 7.8 |
| NASA FDNS finite rate | 3.3 | 4.1 | 6.2 | 12.0 | 12.0 | 8.8 |
| NASA RAMP finite rate | 2.2 | 4.5 | 6.5 | 11.0 | 14.5 | 8.6 |

We are below NASA on the axis and at the wall. A smaller assumed throat arc overexpands the core, and their Navier-Stokes run carries the exhaust in the flow; neither cause has been isolated.

## What the contour does

The first contour was scaled from photographs. The present one is digitised from NASA's 1993 mesh. Vacuum thrust moved from 1,720,163 to 1,718,172 lbf (finite volume) and from 1,708,937 to 1,709,219 (characteristics). Wall exit pressure moved from 13.4 to 9.4 psia.

| Change (no exhaust film) | Characteristics, lbf | Finite volume 80x26, lbf | Wall exit pressure, psia |
|---|---|---|---|
| base | +0 | +0 | 9.3 |
| z_exit -3 in | -1,649 | -1,519 | 8.2 |
| z_exit +3 in | +1,451 | +1,378 | 10.2 |
| wall radius +0.5 in | +388 | +317 | 9.3 |
| wall radius -0.5 in | -742 | -654 | 9.4 |
| throat arc 0.6 Rt | -27,361 | -3,288 | 9.5 |
| throat arc 0.25 Rt | +1,171 | +768 | 9.3 |

Three inches of nozzle length is worth about 1,500 lbf, under 0.1 %. It is worth about 1 psia of wall exit pressure, though, so our 2 % agreement with 9.6 psia is partly luck: the honest prediction is about 9.4 +/- 1.

## Plume

| Case and grid | Shock crossings on the axis, m below the exit | Necks, m | Largest radius, m |
|---|---|---|---|
| sea_level_170x64 | 3.45, 4.4, 13.83, 23.95, 34.11 | 6.2, 16.84, 27.2, 37.78 | 1.8 |
| sea_level_255x96 | 3.48, 4.37, 13.54, 23.62, 33.62 | 6.37, 16.71, 27.15, 37.61 | 1.8 |
| sea_level_380x144 | 3.61, 4.47, 13.68, 23.78, 33.96 | 6.53, 16.93, 27.35, 37.83 | 1.8 |
| max_q_115x43 | 3.09, 17.6 | 31.86 | 4.1 |
| max_q_170x64 | 3.3, 17.86 | 31.59, 56.37 | 4.0 |
| max_q_255x96 | 3.41, 17.69 | 25.98, 28.3, 30.97, 34.59 | 6.5 |
| cutoff_115x43 | 2.36 |  | 75.5 |
| cutoff_170x64 | 3.24 |  | 76.0 |
| cutoff_255x96 | 3.18 |  | 75.6 |

Sea level, at rated pressure, on these ordinary grids: the first strong shock crossing is 4.4 m below the exit, then 9.2 m, 10.1 m and 10.2 m to the next three, with a spread of about 0.1 m at the first and 0.5 m at the fourth. The spread understates the error: with fine cells on the axis the second shock moves up from 13.7 to 13.2 m and becomes a flat shock (see below).

Maximum dynamic pressure: the three grids agree on the shock near 17.7 m. On the finest the plume edge rolls up beyond about 25 m and does not settle, so web.json carries the medium grid and its far half is indicative.

Cutoff at 68 km: no recompression inside 170 m; the plume is still widening there, held only by the oncoming air.

Start plumes (steady snapshots, no turbine exhaust; the jet leaves the wall by the rule in NASA SP-8120 p17):

| Chamber pressure | Attached? | Leaves the wall at area ratio | Shock on the axis, m below the exit |
|---|---|---|---|
| 15 % | no, separates | 6.1 | strongest: mean -1.9, range -1.9 to -1.8 |
| 40 % | no, separates | 15.0 | strongest: mean 0.9, range 0.8 to 0.9 |
| 75 % | yes | 15.5 | 3.4, 11.3, 19.8, 28.4 |

Each plume was also run from a gentle and an abrupt start, because the validation jet below showed that the start can matter. It does at 75 %: the abrupt start gives a flat shock about 10 m down, the gentle one (drawn on the page) does not. All of this is on ordinary cells, which can hide a flat shock:

| Plume | Shocks on the axis, gentle start, m below the exit | Abrupt start | Lowest axis Mach, gentle / abrupt |
|---|---|---|---|
| sea_level | 0.42, 3.45, 4.40, 13.83, 23.95, 34.11 | 0.42, 3.45, 4.40, 13.83, 23.95, 34.11 | 2.17 / 2.17 |
| start_15 | -1.90 | -1.90 | 0.25 / 0.07 |
| start_40 | 0.45, 0.92 | 0.45, 0.92 | 1.09 / 1.13 |
| start_75 | 0.41, 3.37, 11.27, 19.75, 28.33 | 0.41, 3.37, 10.07 | 1.38 / 0.01 |

### Does the full-pressure plume have a flat shock?

Two starts agreeing does not answer it: the validation jet hid a disc until its axis cells were made small. So this plume is refined the same way, from its finest solution:

| Run | Axis cell, mm | First shock, m | Disc radius, m | Lowest Mach behind | Second shock, m | Disc radius, m | Lowest Mach behind |
|---|---|---|---|---|---|---|---|
| start 380x144 | 25 | 4.47 | 0.00 | 2.02 | 13.68 | 0.00 | 1.93 |
| h0.012 323x152 step1000 | 12 | 4.52 | 0.00 | 1.56 | 13.78 | 0.00 | 1.35 |
| h0.012 323x152 step2000 | 12 | 4.50 | 0.00 | 1.57 | 13.69 | 0.11 | 0.17 |
| h0.012 323x152 step3000 | 12 | 4.50 | 0.00 | 1.54 | 13.59 | 0.14 | 0.08 |
| h0.012 323x152 step4000 | 12 | 4.50 | 0.00 | 1.56 | 13.51 | 0.17 | 0.08 |
| h0.012 323x152 step5000 | 12 | 4.50 | 0.00 | 1.56 | 13.42 | 0.21 | 0.10 |
| h0.012 323x152 step6000 | 12 | 4.50 | 0.00 | 1.56 | 13.39 | 0.24 | 0.05 |
| h0.012 323x152 step7000 | 12 | 4.50 | 0.00 | 1.56 | 13.31 | 0.26 | 0.05 |
| h0.012 323x152 step8000 | 12 | 4.50 | 0.00 | 1.56 | 13.29 | 0.29 | 0.02 |
| h0.005 508x171 step1000 | 5 | 4.48 | 0.00 | 1.03 | 13.28 | 0.28 | 0.01 |
| h0.005 508x171 step2000 | 5 | 4.48 | 0.00 | 1.04 | 13.20 | 0.28 | 0.02 |
| h0.005 508x171 step3000 | 5 | 4.48 | 0.00 | 1.01 | 13.12 | 0.31 | 0.06 |
| h0.005 508x171 step4000 | 5 | 4.48 | 0.00 | 1.05 | 13.15 | 0.31 | 0.09 |
| h0.005 508x171 step5000 | 5 | 4.48 | 0.00 | 1.03 | 13.15 | 0.31 | 0.04 |
| h0.005 508x171 step6000 | 5 | 4.48 | 0.00 | 1.04 | 13.16 | 0.31 | 0.01 |

First shock, axis cells 12 mm: at 4.50 m, no flat shock wider than a cell, lowest Mach behind 1.56; stopped (over the last 3,000 steps: shock +0.0 %, no disc).

Second shock, axis cells 12 mm: at 13.29 m, flat shock of radius 0.29 m; still moving (over the last 3,000 steps: shock -1.0 %, disc radius +34.7 %).

First shock, axis cells 5 mm: at 4.48 m, no flat shock wider than a cell, lowest Mach behind 1.04; stopped (over the last 3,000 steps: shock +0.0 %, no disc).

Second shock, axis cells 5 mm: at 13.16 m, flat shock of radius 0.31 m; stopped (over the last 3,000 steps: shock +0.3 %, disc radius +0.0 %).

At the first shock the lowest Mach number behind falls with every finer grid (2.02, 1.56, 1.04 on cells of 25, 12 and 5 mm), so a flat shock smaller than our cells is likely there. Radii are read to one row of cells, about 0.02 m here. "Stopped" is about steps on one grid: only this finest grid settled, so we have no grid error for the radius.

The drawn flame (web.json) comes from ordinary cells and leaves this flat shock out. Not done: the same refinement at the third and fourth shocks, and for the three start plumes. Ordinary cells can hide a flat shock there too.

Still air is replaced by a light co-moving gas at the same pressure, because an inviscid slip line against still air is unstable and never settles. Changing that gas's density fourfold moves the first shock crossing by 0.00 m, the second by 0.19 m and the neck radius by 0.05 m (run on the old contour).

## What check_gas.py covers

It recomputes the headline numbers and then checks every number array in web.json, the file the page draws, against spec.py, a new small-grid solution, a new characteristics solution, the CEA isentrope, the energy equation, the standard atmosphere and results.json. With every number raised by 3 % it goes red; so does each array raised alone (check_gas.py --prove). Two limits:

- Plume edges, shock positions and axis pressures are compared with results.json, which comes from the same plume solutions. Those lines catch a corrupted file, not a wrong solution.
- Jet pressure at the nozzle exit is checked only to 8 %, because our two methods differ by up to about 4 % there.

## The solvers on other people's hardware

NASA TN D-3221 (NTRS 19660010301), wall pressure in a 30-15 degree cone, air. The values are printed in the report, so there is no digitising error.

| Tap | x, in | Measured p/p0 | Finite volume 180x54 | Characteristics, 80 rays | One-dimensional |
|---|---|---|---|---|---|
| 1 | -4.515 | 0.9999 | +0.1 % |  | -0.4 % |
| 2 | -3.515 | 0.9992 | +0.1 % |  | -0.6 % |
| 3 | -2.512 | 0.9963 | +0.2 % |  | -0.8 % |
| 4 | -2.158 | 0.9939 | +0.2 % |  | -0.8 % |
| 5 | -1.812 | 0.9895 | +0.1 % |  | -0.8 % |
| 6 | -1.46 | 0.9812 | +0.0 % |  | -0.5 % |
| 7 | -1.11 | 0.9633 | -0.2 % |  | -0.7 % |
| 8 | -0.613 | 0.8413 | -0.2 % |  | +1.6 % |
| 8a | -0.36 | 0.7101 | -1.2 % |  | +4.6 % |
| 9 | -0.175 | 0.5723 | +1.1 % |  | +11.4 % |
| 10 | 0 | 0.4585 | -1.2 % | -5.1 % | +14.6 % |
| 11 | 0.13 | 0.3731 | -3.3 % | -6.5 % | +19.4 % |
| 12 | 0.255 | 0.2778 | -0.0 % | -2.4 % | +32.8 % |
| 13 | 0.392 | 0.2044 | -0.5 % | -3.4 % | +42.7 % |
| 14 | 0.634 | 0.1822 | -7.0 % | -7.4 % | +10.9 % |
| 15 | 1.221 | 0.1108 | -3.2 % | -3.8 % | -4.6 % |
| 16 | 2.736 | 0.0374 | -5.1 % | -5.9 % | -8.1 % |
| 17 | 5.468 | 0.0092 | -4.9 % | -5.0 % | +3.7 % |
| 18 | 8.201 | 0.0038 | -7.9 % | -7.6 % | +5.0 % |
| 19 | 11.032 | 0.0022 | -16.4 % | -18.2 % | -8.6 % |

Taps 14 to 18 are 3 to 8 % below the measurement in both codes, and the last tap 17 %. A growing boundary layer raises real wall pressure and neither code has one. That is the likely reason; we did not test it. The last taps are also printed to two digits, so rounding alone is up to 2.3 %.

NASA TR R-6 (NTRS 19980228067) figure 8: distance from exit to the first Mach disc or shock crossing, in jet diameters, read from the plot to about +/-0.05. Mean of 16 samples over steps 4,000 to 8,000.

| Jet Mach | pj/pa | Measured | 130x50, abrupt start | 130x50, gentle start | 230x88, abrupt start | 230x88, gentle start | Error, finer grid |
|---|---|---|---|---|---|---|---|
| 1.0 | 15.96 | 3.68 (Mach disc) | 3.86 | 3.86 | 3.81 (3.79 to 3.84) | 3.80 (3.79 to 3.84) | +3.3 % or +3.4 % |
| 1.0 | 5.8 | 2.2 (Mach disc) | 2.21 | 2.21 | 2.20 | 2.20 | +0.0 % |
| 2.5 | 4.08 | 4.28 (Mach disc) | 4.37 (4.28 to 4.40) | 5.17 | 4.24 (4.18 to 4.31) | 5.22 | +22.1 % or -0.9 % |
| 2.5 | 1.43 | 2.18 (crossing) | 2.11 | 2.11 | 2.05 | not run | -5.9 % |
| 2.5 | 0.56 | 0.61 (Mach disc) | 0.70 | 0.70 | 0.72 | not run | +18.0 % |

### The jet with two answers

At Mach 2.5 and pj/pa 4.08 the solver settles on a Mach disc or on a plain crossing, and the length of the gentle start decides which. We checked whether both could be right.

- Plane-flow theory allows both patterns between the von Neumann and detachment angles. At the edge of the disc the oncoming flow is Mach 5.8 and the shock angle 20 degrees, below the range of 29 to 39. In the crossing answer the shock steepens towards the axis, up to 36 degrees, and enters the range only within 0.12 diameters of it. So plane theory does not settle a round jet. Our two limits agree with printed ones at Mach 4.5 (arXiv 2209.13453) and Mach 3 (arXiv 2302.14321).
- On the axis of a round inviscid jet a plain crossing cannot exist (Rylov, as cited in arXiv 2209.13453). A solver that shows one has a disc too small for its cells, or is wrong.
- So we made the cells at the axis smaller, starting from the crossing:

| Run | Cell at the axis, diameters | Shock on the axis | Disc radius | Lowest Mach just behind |
|---|---|---|---|---|
| crossing 230x88 | 0.0167 | 5.22 | 0.000 | 1.57 |
| disc 230x88 | 0.0167 | 4.28 | 0.450 | 0.01 |
| crossing refined h0.012 307x103 step2500 | 0.0060 | 4.75 | - | 0.24 |
| crossing refined h0.012 307x103 step5000 | 0.0060 | 4.34 | - | 0.49 |
| crossing refined h0.012 307x103 step7500 | 0.0060 | 4.10 | - | 0.10 |
| crossing refined h0.012 307x103 step10000 | 0.0060 | 4.04 | 0.465 | 0.16 |
| crossing refined h0.005 502x132 step1000 | 0.0025 | 4.11 | - | 0.32 |
| crossing refined h0.005 502x132 step2000 | 0.0025 | 4.21 | - | 0.40 |
| crossing refined h0.005 502x132 step3000 | 0.0025 | 4.21 | - | 0.33 |
| crossing refined h0.005 502x132 step4000 | 0.0025 | 4.22 | - | 0.28 |
| crossing refined h0.005 502x132 step5000 | 0.0025 | 4.20 | - | 0.20 |
| crossing refined h0.005 502x132 step6000 | 0.0025 | 4.19 | - | 0.29 |
| crossing refined h0.005 502x132 step7000 | 0.0025 | 4.19 | - | 0.34 |
| crossing refined h0.005 502x132 step8000 | 0.0025 | 4.21 | 0.447 | 0.34 |
| crossing refined h0.005 502x132 step9000 | 0.0025 | 4.22 | 0.447 | 0.35 |
| crossing refined h0.005 502x132 step10000 | 0.0025 | 4.23 | 0.447 | 0.31 |
| crossing refined h0.005 502x132 step11000 | 0.0025 | 4.23 | 0.447 | 0.31 |

On the finest grid (axis cells 0.0025 diameters): 4.23 diameters, disc radius 0.45, stopped (over the last 3,000 steps: shock +0.5 %, disc radius +0.0 %); -1.2 % against 4.28 measured. The crossing did not survive finer cells: a disc grew. **The crossing, a 22 % miss, is a fault of our grid**, not a second real answer. A dash means the radius was measured with a window that failed on fine grids and the field was not kept. The earlier refined grid lost its shock out of its fine cells, so its last position is poor.

Two steady patterns in one round underexpanded jet have been reported (Gribben, Badcock and Richards, Glasgow 1998). We know that report only from its abstract.

## Known weaknesses

- The c* efficiency of 0.921 is a single measured-against-ideal ratio. We do not predict it. Thrust barely depends on it, because it is set by chamber pressure and throat area; gas speed does, so the ride's speeds are multiplied by 0.921. Gas temperatures are not corrected and are upper values.
- The published exit and throat temperatures match frozen flow, but the published thrust matches equilibrium flow better. The real expansion lies between the two; we headline equilibrium.
- No fuel film cooling or mixture stratification at the wall. The gas next to the tubes is cooler than shown.
- Throat arc radii (1.5 and 0.382 throat radii) are assumed. No published F-1 value was found.
- The exhaust film enters at three stations after NASA's 1993 simplification. The engine has 22 slots.
- Plumes have no mixing, no afterburning, no soot, one engine and no vehicle. The far shock cells would fade in a real plume, and at altitude five plumes merge.
- No photograph or film was found that shows the F-1's shock cells with a usable size reference, so their spacing is unchecked on this engine.
- Cutoff plume: on the axis, pressure is about 23 % below loss-free flow at the same Mach number. Much of that loss arises in the first 2 m and still changes with the grid.
- Start plumes are steady states at a fixed mixture ratio, and the separation rule has wide scatter.

