# What the engine sounds like

`python analysis/sound/sound.py` writes the recipe the page plays, a WAV and `sound.png`. `check_sound.py` checks it in under a minute. `browser_render.py` runs the page's own `sound.js` in a browser and measures the result (`browser.json`).

## Misses first
- **The chamber's first sideways note is wrong: 727 Hz against about 500 on record.** That is 45 % high. Against the one like-for-like case, an injector with no baffles, it is 538, so 35 % high. We cannot explain it (see below). The page plays the published note.
- **Above 63 Hz we predict 5 to 12 dB too much sound power.** NASA's stand fired into a water-cooled deflector. The report says the water took off about 3 dB overall. Whether it also explains the missing high notes is our guess, not shown.
- **No recording was compared.** We found no NASA recording of an F-1 firing with a clear public status on archive.org or NASA's image library. The one film we found is a Rocketdyne promotion, released by an archive under a no-derivatives licence, so we did not use it. We compare with NASA's printed measurement instead.
- **The inducers' three blades are assumed.** No source we read gives the count.
- **Loudness between the parts is drawn.** From outside a real F-1 the roar would bury the pump. Here you can still pick the pump out.
- The strongest part of the real sound, near 15 Hz, is cut below 28 Hz. Most speakers cannot play it and small ones can be hurt by it.

## A prediction, compared with a measurement of real F-1s
Five F-1s in one stage, on the test stand, run S-IC-08, 18 June 1965. Measured sound power: F. Kramer, NASA MSFC, 1966, figure 1, report p7 ([archive.org](https://archive.org/details/NASA_NTRS_Archive_19660014564)). We read the graph by eye, to about 0.5 dB.
Predicted from published thrust, flow, exit pressure and exit area, with the general rocket-noise curve in NASA SP-8072 (figure 5, p8; "0.5 percent as the most probable value" for efficiency, p7; five nozzles treated as one of equal area, p9) ([archive.org](https://archive.org/details/NASA_NTRS_Archive_19710023719)). Nothing was fitted.

| Octave band, Hz | 1 | 2 | 4 | 8 | 16 | 31.5 | 63 | 125 | 250 | 500 | 1000 | 2000 | 4000 | 8000 | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ours less measured, dB | -0.9 | -0.1 | -0.6 | -1.1 | -0.6 | +1.1 | +5.6 | +7.6 | +6.7 | +5.6 | +7.7 | +8.4 | +11.9 | +12.3 | +0.9 |

Be careful with it. SP-8072 is a 1971 fit to many rockets, up to 7,000,000 lbf, so this very stage may be among its points. SP-8072 gives 0.2 to 1.0 percent as the usual range of efficiency, which is -4 to +3 dB on the total.
The overall level agrees partly because the low bands carry nearly all of it.

## Every frequency, at rated speed (5,492 rpm)

| Sound | Hz | From | Kind |
|---|---|---|---|
| Shaft, once a turn | 91.5 | R-3896-1 p207 | computed |
| Both inducers, 3 blades | 275 | blade count from SP-8052 section 2.1.14, "preferred" | computed from an assumed count |
| Both impellers, 6 vanes | 549 | SP-8109, pump table | computed |
| Fuel impeller, with its 6 splitters | 1,098 | SP-8109 figure 18, an experimental F-1 impeller | computed |
| Second turbine wheel, 109 blades | 9,977 | SP-8110 Table IV p31 | computed |
| First turbine wheel, 119 blades | 10,891 | SP-8110 Table IV p31 | computed |
| Roar, strongest at | 15.4 | Strouhal number 0.02 (SP-8072 p8), exit speed 2,736 m/s, exit 3.555 m | computed |
| Chamber, first sideways mode | about 500 | Oefelein and Yang 1993, printed 667 and 671 | **published**, rounded in the paper. Ours was 727. A steady engine does not ring, so its level is drawn |
| Crackle, valve thumps, igniter burst | wide | times from `start.json` | timing computed, sound drawn |

Both turbine notes are inside human hearing (to about 20,000 Hz) but near the top of it. Many older listeners will not hear them, and small speakers play them weakly.

## The chamber's note: the record, and what we tried
Record: J. C. Oefelein and V. Yang, *Journal of Propulsion and Power* 9(5), 1993, read from the page images and text.

| Hardware | Hz | Printed page |
|---|---|---|
| Flat injector, no baffles (unit 005) | 538 in Table 4, "approximately 540" in the text | 663 |
| Early injector with the 13-compartment, 7.62 cm baffle (unit 076) | 460 in Table 4, "approximately 440" in the text | 663 |
| Double-row injector, same baffle (unit 067) | 454 in Table 4, about 450 in the text | 663 |
| Flat injector with outer rings of holes shut (unit X038) | 700; its wall gap is not given | 669 |
| Preliminary flight-rating injector, 13 compartments | "the typical 500 Hz" | 667 |
| Flight-rating injector, 13 compartments | 500, a faint "buzz" | 671 |

The engine that flew had the 13-compartment baffle on a modified form of these last two. The paper gives no separate figure for it, so we use about 500. The 460 has the right baffle but belongs to an early injector with other holes. The authors also doubt that the buzz was simply this mode (printed 671).

Our 727 assumes gas that is fully burned, still, and the same everywhere, in a plain cylinder 39 inches wide. `mode.py` changes one thing at a time. We wrote what we expected first (`mode_expected.json`, committed before the first run).

| Change | Note, Hz | Change | Expected |
|---|---|---|---|
| None | 727 | | |
| Chamber half an inch wider | 718 | -1.3 % | -1 to -2 % |
| Real shape, narrowing to the throat | 739 | +1.7 % | 0 to +3 % |
| Burning 94.6 % complete, evenly | 688 | -5.4 % | -5 % |
| Baffle, 13 compartments, 7.62 cm | 709 to 711 | -2.4 % | less than 6 % down |
| Gas moving at Mach 0.57, the most it could do | 600 | -17.5 % | at most -17 % |
| All the downward ones together, each at its largest | 560 flat, 546 baffled | -23 %, -25 % | not predicted |

Then an unburned spray, thinning in a straight line away from the injector, with its length set to match 538. This is one fitted number, so the 538 proves nothing. The other two columns are the test.

| Burned share at the face (assumed) | Length fitted | Flat | With baffle (record 460) | Outer rings shut (record 700) |
|---|---|---|---|---|
| 2 % | 0.53 m | 538 | 529 | 585 |
| 5 % | 0.57 m | 538 | 528 | 584 |
| 15 % | 0.73 m | 538 | 524 | 581 |

**It fails the test.** We expected the baffled note to come out near 460, and were wrong. The fitted length is also more than half the chamber. We assumed the mist moves fully with the sound, which slows it the most, hot gas in the gap by the wall, and a 90 mm gap for the shut rings.

What is left unexplained:
- **The step from 538 to 460.** The authors put it down to the longer path round the baffles. Our baffle does that, but gives a sixth of the drop. Even if the wave filled only the first 30 cm of the chamber, it would give half.
- **700.** Anything that acts on every injector alike, such as width, shape or flow, cannot lower one flat injector to 538 and leave another at 700.
- Not in the model: flow, burning that pushes on the wave, and waves as large as the chamber pressure itself. Any of them may matter. We have not shown that one does.

## When time is slowed
Pitch falls by the slowdown, then goes up by whole octaves to within one octave of the truth. At 24 times slower, 549 Hz becomes 22.9 Hz, then four octaves up, 366 Hz. All parts move together, so they keep their places. In the liquid the vanes also pass as a pulse at the slowed rate itself, 22.9 a second, not raised. When time stops, a quiet drone is held at the last pitch.
Inside the liquid the low-pass filters (300 Hz for the roar, 1,400 Hz for the pump) and the rushing noise are drawn.

## Measured in the browser
Tones land within 0.02 % of the intended pitch and the vane pulse at 22.8 for 22.8 Hz. Peak is under half of full scale, before the page's own volume of 0.6. Freezing time makes no step larger than the sound already had, so it does not click.

![Rendered start, and the comparison](sound.png)
