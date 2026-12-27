# Tolerances you can feel

`python tolerances/stack.py`; `check_stack.py` checks for drift. The NASA wall contour moved nothing here by 1 %. Monte Carlo 400,000 draws. **Every individual tolerance below is assumed**; no F-1 drawing tolerances were found.

## 1. Thrust: how far apart are two engines?
**The flight record comes first.** 40 engines on AS-501 to AS-508 averaged 1,512,600 lbf, 0.6 % under the 1,522,000 rating, with a standard deviation of 9,200 lbf (0.6 %; 3 sigma is 1.8 %). Two fell below the published band: 1,486,000, which the report calls a temporary minimum, and 1,499,000. Read by eye off Figure 1, p7, of NASA's Saturn V Flight Evaluation Trend Report, +/-1,000 lbf.

Our stack, for comparison:

| Source | 3-sigma | Thrust |
|---|---|---|
| Turbine efficiency | +/-1 % | 18,700 lbf |
| LOX density | +/-0.3 % | 9,600 |
| c* | +/-0.5 % | 9,000 |
| Gas generator LOX orifice resistance | +/-2 % | 7,800 |
| Fuel density | +/-0.5 % | 6,900 |
| Turbine nozzle area | +/-1 % | 1,900 |
| Main fuel orifice resistance | +/-2 % | 800 |
| Throat radius | +/-0.030 in | 650 |

- **Worst case +/-55,200 lbf (3.6 %). RSS and Monte Carlo +/-25,200 lbf (1.7 %).**
- Published band: 1,522,000 lbf +/-1.5 %, or 22,800 lbf (Biggs, NASA F-1 oral history chapter). Our 1.7 % lies near both figures, but we chose every tolerance and knew the band. **It is an illustration, not a prediction.**
- Influence factors are Rocketdyne's own (R-3896-1 p245, engines F-2066 on), except the throat, which comes from our engine balance. The table prints no row for a main LOX orifice, so that one is missing here.
- At staging, one engine off by 3 sigma changes the stage's speed by about 7 m/s. All five off the same way: 33 m/s. Gravity loss of 1,220 m/s and mass ratio 3.5 are assumed round numbers.

## 2. First turbine wheel: will the tips rub?
Published clearance 0.030 in (NASA SP-8110 Table V). It does not say hot or cold; we take it as running hot.

- The wheel grows 0.117 in from cold: 0.077 disc heat, 0.030 blade heat, 0.010 spin. That is four times the gap. The casing has to grow with it.
- Worst case: **0.015 in of rub**. RSS: 0.011 to 0.049 in left. Monte Carlo: no rubs in 400,000 draws.
- The largest term is casing temperature: +/-60 K moves the gap 0.016 in, more than any machining tolerance.
- **Start-up is the tight moment.** If blades were fully hot and the casing still cold, the tips would rub by 0.019 in; with the casing 20 % warmed the gap is 0.002 in. The warming fractions are assumed, and no thermal transient was run.
- If 0.030 in is instead the cold gap, the running gap at the same temperatures would be about 0.039 in.
