# What the metal feels: tube crown, turbine disc, blade, jacket

`python analysis/structure/run_all.py` (2 to 5 min) writes `results.json`. `check_structure.py` reruns the middle meshes in about 20 s; `--full` adds the plastic run.

## Weak points first
- **The tube crown is far past yield if treated as elastic: 1,243 MPa against 792 MPa yield, factor 0.64.** It survives because heat, not load, does the straining.
- **The disc profile, metal temperatures and blade section are assumed** from proportions in one NASA cut-away drawing. The three methods agreeing says the sums are right, not that the shapes are.
- All three routes use the same load values, taken from the thermal march. An error there moves all three together.
- Nothing here has been compared with an F-1 stress, strain or burst measurement. We found none. The burst ratio is a calculation, not a prediction that has been tested.
- Rerun on the NASA 1993 wall contour: no value moved by more than 1 %. The tube case is taken at the throat, whose radius did not change.
- Tube heat treatment is assumed: X-750 equalised and aged, bar properties, not thin brazed tube.

## Tube crown at the throat, elastic (MPa)
Plane strain half ring; 9.45 MPa fuel inside, 3.79 MPa gas outside; jacket holds the length fixed.

| Quantity | Hand | CalculiX | FEniCSx |
|---|---|---|---|
| Hot-face temperature, K | 798.8 | 797.8 | 797.9 |
| Hoop, membrane (pressure alone) | 90 | 89 | 88 |
| Hoop, inner face | 370 | 362 | 360 |
| Hoop, outer face | -190 | -155 | -154 |
| Von Mises, outer face | 1,241 | 1,242 | 1,242 |

**The one gap over 10 %** is outer-face hoop, 23 %. It is the small remainder of a tensile 90 and a compressive 280. The hand formula uses one mid-wall stiffness, while the hot face is softer. Using the full wall temperature drop would give 367 of bending in place of 280; the drop has to be averaged over the exposed quarter because a ring cannot bend in one spot alone. That average was added after the first finite-element run showed the gap.

Convergence, outer von Mises: CalculiX 1,245 / 1,243 / 1,242 / 1,243 (48 to 1,536 elements); FEniCSx 1,243 / 1,242 / 1,242 (2,596 to 34,764 unknowns).

## Does it last 20 starts?
CalculiX, heat, cool, heat again, kinematic hardening:
- First start: 0.27 % plastic strain at the crown. Pressure stress alone is 11 % of yield.
- Later starts: 0.62 % total strain range, almost all elastic (0.004 % plastic per cycle). The crown shakes down.
- Manson's universal slopes gives about 100,000 cycles from data-sheet strength and ductility. **Do not quote that as tube life.** It is for smooth laboratory bars. It leaves out braze joints, sulphur and carbon attack, start-up overshoot and flaked-off carbon. With the carbon gone our march puts the wall near 1,700 K, where the tube fails at once. The fair statement: plain thermal cycling does not limit 20 starts; losing the carbon or cooling locally would.
- Plastic mesh check: first-start strain 0.268 / 0.267 / 0.267 %. The plastic result has one code only.

## First-stage disc at 5,492 rpm (MPa)
Rene 41 disc, Alloy 713C blades, 119 blades, 34.90 in pitch: **published**, NASA SP-8110 Tables II and IV (archive.org NASA_NTRS_Archive_19740026132). Shape, temperatures and 25 % shroud and 90 % root mass shares: **assumed**.

| Quantity | Hand | CalculiX | FEniCSx |
|---|---|---|---|
| Bore hoop | 711 | 708 | 708 |
| Average hoop | 233 | 237 | 233 |
| Rim growth, mm | 2.21 | 2.22 | 2.22 |

- Bore margin to yield: 1.37 (974 MPa near 500 K, Haynes R-41 sheet, 1,400 F age). About half the bore stress is thermal: without the gradient it is 372.
- Burst at about 2.1 times running speed, 11,650 rpm, using 85 % of ultimate on average hoop (assumed factor).
- Each blade pulls with 44.6 kN, about 10,000 lbf.
- With the 109 blades some web pages give, bore hoop falls about 1 %.
- Convergence, bore hoop: CalculiX and FEniCSx both within 0.5 % across their three meshes.

## First-row blade (MPa)
Compared at 35 % of span, clear of the clamp: hand 81, CalculiX 78.7, FEniCSx 79.1. Nominal root stress by hand 132, against 690 assumed yield for cast 713C. **The stress at the clamped root corner does not converge** (187, 220, 286 as the mesh is refined): the model has a sharp corner and the real blade has a fillet we cannot size, so no peak root stress is claimed. Fir-tree necks, hand only: blade 114, disc post 154, with assumed widths.

NIST's 2024 study of recovered Apollo 16 blades found no matching production alloy. Two NASA texts name it as 713C: SP-8110 (1974) and a materials chapter of 2016 (NTRS 20160008869, p. 42).

## Jacket and bands, hand only
- Jacket hoop 392 MPa (57 ksi) at 1,125 psia, on a wall of 0.40 in found by subtracting measured diameters. The error on that wall is about +/-0.35 in, so the stress is only an indication. Yield would need at least 0.18 in of aged X-750. Jacket alloy assumed.
- A hatband near the 3:1 plane carries about 8,800 lbf and needs 0.07 in2 of metal at yield. Its real section is not known to us.
