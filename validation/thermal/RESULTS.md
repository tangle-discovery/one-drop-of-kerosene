# Does the heat-transfer method work on somebody else's hardware?

`python validation/thermal/validate.py` calls the same `bartz()` routine as the F-1 march. Nothing is tuned to these data.

## A. Hot-air nozzle, NASA TN D-3221 (1966), Table V, 19 stations
Boldman, Schmidt and Fortini, 1.492 in throat, 300 psia, 960 R. archive.org NASA_NTRS_Archive_19660010301. Measured values are tabulated in the report, so there is no reading error.

| Place | Measured W/m2K | Bartz | Error |
|---|---|---|---|
| Inlet, A/At 17 | 704 | 472 | -33 % |
| A/At 3.3, converging | 1,998 | 2,010 | +1 % |
| **Throat** | 3,189 | 5,388 | **+69 %** |
| A/At 1.87, diverging | 1,859 | 2,526 | +36 % |
| A/At 24 | 163 | 156 | -5 % |

Mean absolute error 34 %; 7 of 19 stations within 20 %. **This is a miss at the throat.** The report's own pipe-type correlation is 67 % high at the same place, so our coding matches theirs and the fault is in this class of formula: fast acceleration thins the turbulence, and Bartz does not know that.

## B. LOX/RP-1 calorimeter, NASA TP-2862 (1988), figures 8 and 9
Masters, Armstrong and Price, 2.595 in throat. archive.org NASA_NTRS_Archive_19890006608. Curves read by eye, about +/-4 %. Hot wall taken as 600 K, assumed. The converging shape is read off a sketch, so mid-chamber rows are weaker than the throat rows.

| Throat heat flux, kW/cm2 | Measured | Clean Bartz | With the report's carbon formula |
|---|---|---|---|
| 4.29 MPa, O/F 2.63 | 3.84 | 4.17 (**+9 %**) | 0.51 (**-87 %**) |
| 8.87 MPa, O/F 3.32 | 7.92 | 7.36 (**-7 %**) | 2.65 (**-67 %**) |
| 4.32 MPa, O/F 2.39 | 3.25 | 4.24 (+30 %) | |
| 4.32 MPa, O/F 3.00 | 4.55 | 4.12 (-9 %) | |

Along the chamber clean Bartz runs from -21 % to +61 %, worst next to the injector where burning is incomplete.

## What this does and does not support
- Bartz without carbon is good to roughly 10 to 30 % at a LOX/RP-1 throat of this size. The authors say the wall was sooted and that soot cut the coefficient by about 40 %, so part of that agreement is two errors cancelling.
- The carbon formula, eq. 10, fails badly against the heat fluxes in the report that prints it. The F-1 march still uses its shape along the wall, with a fitted size. Treat the F-1 heat flux away from the throat as an estimate.
- The runs lasted 1 to 6 s in a cold copper chamber. The F-1 burned for about 160 s. The carbon may differ for that reason; this data cannot say.
- The Back and Massier JPL report could not be fetched, so it is not claimed. The RP-1 coolant side has no validation here.
