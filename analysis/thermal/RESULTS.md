# Keeping the wall alive: F-1 regenerative cooling

Run `python analysis/thermal/regen.py` (march), `export_web.py` (all cases and the page data), `check_thermal.py` (drift check, about 40 s).

## Misses first
- **We do not predict the 975 F throat wall. We fit it.** Bartz with the published carbon formula gives 1,038 K (1,409 F). The carbon must be 2.26 times thicker than that formula to give 975 F.
- **The gas side is unexplained by a factor of about 5.** NASA's calorimeter, scaled to F-1 size and pressure, gives about 33 MW/m2. The published wall temperature allows only 6.6. That 6.6 depends on the wall and the fuel side, not on the gas model. Thick carbon, a cool fuel-rich layer from the outer injector rings, or both must make up the difference. We found no F-1 measurement that separates them.
- **Jacket pressure drop: 332 psi against 242 published (+37 %)** with ordinary manifold loss coefficients. Of that, 215 psi is tube friction.
- **Jacket fill: 85 gallons against 105 published (-19 %).** Both misses point the same way: the real tubes are somewhat deeper than round. The tube section at the throat is not in any source we found.
- **The fuel-side correlation has not been checked against RP-1 data.** Sieder-Tate and Dittus-Boelter differ by 78 K at the crown.

## What we fitted, and what we did not
**Fitted, one number:** the carbon layer is 2.26 times the published formula, set so the throat wall reads 975 F. The wall temperature, throat heat flux and heat into the fuel all lean on it.

**Assumed, not fitted:** round tubes; manifold loss coefficients 0.5, 1.0 and 1.0; roughness 1.5 microns; 300 K fuel inlet; heated area 1.2 times projected.

**Predicted, then compared with the engine manual (R-3896-1 p207):**

| Tube shape | Drop, psi (published 242) | Fill, gal (published 105) |
|---|---|---|
| **Round: our baseline, nothing fitted** | **332, +37 %** | **85, -19 %** |
| 2.2 mm deeper at the throat: depth fitted to 242 psi | 242, fitted | 90, -14 % |
| Stock perimeter kept, deep tubes | 64, -74 % | 128, +22 % |

- The page uses the round-tube row. Fitting the depth as well would need carbon at 2.51 times and would slow the fuel at the throat from 41 to 35 m/s.
- The manual's values are Rocketdyne nominals. It does not say how they were measured.
- We chose round tubes partly because fully deep ones gave a drop near 65 psi, so the drop had some say in the shape. The fill had none: we worked it out afterwards.
- Fill counts the tubes (69.7 gal) and two manifold rings (15.5 gal) scaled from pictures. The rings are good to about +/-3.5 gal. We assume the 105 gallons fill the jacket to the top and go nowhere else; the manual does not say.

## Results
| Quantity | Ours | Published | Error | Kind |
|---|---|---|---|---|
| Throat crown, gas side | 797 K (975 F) | 975 F (R-3896-1 p207) | none: fitted | input |
| Same, carbon formula as printed | 1,038 K (1,409 F) | 975 F | +434 F | computed |
| Same, no carbon, hottest point | 1,705 K | none | just above the X-750 melting range, 1,666 to 1,700 K (SMC-067) | computed |
| Jacket drop, with assumed manifold losses | 332 psi | 242 (p207), 244 (p34) | +37 % | computed |
| Of which tube friction | 215 psi | not printed | | computed |
| Jacket fill | 85 gal | 105 (p207), 103 to 105 (p34) | -19 % | computed |
| Throat heat flux | 6.6 MW/m2 (4.0 Btu/in2 s) | not found | | computed from fitted wall |
| Heat into the fuel | 34 MW all carbon, 51 MW all cool film | not found | | computed |
| Fuel temperature rise | 32 K, or 47 K all cool film | not found | | computed, inlet 300 K assumed |
| Fuel speed at throat | 41 m/s | below 61 m/s advised (SP-8087) | inside | computed |
| Hottest fuel-side wall | 621 K | below 728 K to avoid coking (SP-8087) | inside | computed |

## Inputs
- Wall contour: digitised from a NASA 1993 plot, `spec.contour()`, +/-0.5 in: **measured**. Cut at 10:1, where the tubes end.
- Tube wall 0.018 in, Inconel X, F-1: **published**, NASA SP-8087 Table III, printed p11 (archive.org NASA_NTRS_Archive_19730022965). Read from the page image; the scanned text of that table is unreadable.
- Tube counts, 1-3/32 in and 1 in stock, 70 % of the fuel, two passes: **published**, R-3896-1 p34.
- Tube width is the pitch, tubes round: **assumed**. The stock sizes match the pitch within 2 % at 3:1 and at 10:1, which supports round tubes there. At the throat it is a guess.
- X-750 conductivity: **published**, Special Metals SMC-067.
- RP-1 density and conductivity: **published**, NISTIR 6646 (2007). Viscosity: the same report to 333 K, then the n-dodecane curve times 1.145, **assumed**. Heat capacity: n-dodecane times 0.91, **assumed**.
- Gas: Cantera equilibrium for transport properties, published 5,970 F stagnation temperature and 5,451 ft/s c*.
- Carbon: NASA TP-2862 eq. 10, then scaled. Heated area 1.2 times projected, **assumed**; the 2-D section gives 1.23.
- Radiation and tube curvature are left out.

## Sensitivity (carbon held at the fitted value)
| Change | Crown K | Total drop psi |
|---|---|---|
| Wall 0.012 / 0.0162 / 0.0198 in | 751 / 785 / 813 | 304 / 324 / 341 |
| Dittus-Boelter in place of Sieder-Tate | 877 | 332 |
| Tubes half flattened / fully flattened | 923 / 1,043 | 116 / 64 |
| Smooth / 5 micron roughness | 799 / 799 | 321 / 356 |
| Throat curved twice as tightly | 803 | 332 |

## Convergence
Stations 120 / 240 / 480 / 960: crown 799 K in all four; total drop 332 psi in all four; heat 33.7 / 33.9 / 33.9 / 33.9 MW.

## What the NASA contour changed
- Moved: total drop 342 to 332 psi, friction 225 to 215, heat 34.9 to 33.9 MW, fuel outlet 333 to 332 K.
- Did not move: throat wall, throat heat flux, fuel speed at the throat, carbon multiplier. They depend on the throat radius, which is the same.

What would settle it: a drawing of the tube section at the throat, or a measured F-1 heat load.
