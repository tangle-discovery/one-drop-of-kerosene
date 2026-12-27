# The gauge that went cold: thirteen flights, four clocks, no winner

Heat gauge C26-106 sat on the flat base of the Saturn V, between engines 1, 2 and 5. Bets: PREDICTION.md (8c31262), written after a first look, before any measuring. Numbers and script: result.json, coldgauge.py. Picture: thirteen.png.

**Answer.** Neither the fall nor the leap keeps time with anything we could test. Over all 13 flights the leap comes anywhere from 11.2 to 24.9 km up, where the outside air presses 22 kPa on one flight and 2.6 on another. The guess that it marks one outside pressure is broken.

**Read by a second person.** Four flights were read again before looking at these numbers: they differ by 0.2 km at most. The review found that **Apollo 4 is not a fair example**: it alone flew with flow deflectors on its base, and the Apollo 6 report (PDF p465 to 466) says that taking them off let exhaust "recirculate into the base at a lower altitude". Without Apollo 4 the leap still runs from 11.2 to 23.5 km, and height beats seconds in 89 of 100 redraws by ordinary spread, 73 by the middle half; the bar was 95. The answer stands. The review's other points are worked into the text below.

| Flight | Falls below 1 W/cm2 | Leaps through 5 | Lowest | At 17 km, W/cm2 |
|---|---|---|---|---|
| Apollo 4 | 11.7 km, 74 s | 24.9 km, 103 s | 0.0 | 0.2 |
| Apollo 6 | 13.6 km, 79 s | 22.4 km, 98 s | -0.2 | 0.8 |
| Apollo 8 | 5.6 km, 55 s | 11.2 km, 73 s | -0.5 | **13.3** |
| Apollo 9 | 4.8 km, 56 s | 23.5 km, 106 s | 0.2 | 1.8 |
| Apollo 10 | 11.4 km, 78 s | 19.8 km, 98 s | 0.1 | 1.5 |
| Apollo 11 | 15.5 km, 88 s (never below 1.3) | 18.4 km, 94 s | 1.3 | 1.5 |
| Apollo 12 | 15.2 km, 87 s | 18.2 km, 94 s | 0.1 | 0.3 |
| Apollo 13 | 8.4 km, 69 s | 20.5 km, 100 s | 0.5 | 2.3 |
| Apollo 14 | 5.0 km, 56 s | 12.5 km, 82 s | -1.2 | **15.0** |
| Apollo 15 | 15.6 km, 87 s | 18.4 km, 93 s | -0.2 | 0.4 |
| Apollo 16 | 15.3 km, 88 s | 18.8 km, 96 s | -0.1 | 0.5 |
| Apollo 17 | 16.9 km, 92 s | 19.4 km, 97 s | 0.7 | 1.0 |
| Skylab | 15.2 km, 81 s | 17.8 km, 86 s | 0.2 | 1.4 |

**Reading error.** Twelve second readings, of six flights drawn on more than one chart, agree to 0.2 to 0.3 km typically; the two largest gaps are 0.6 and 0.5 km. The handbook prints Apollo 4 and Apollo 6 with the same dashes; Boeing's figure 4-19 (printed 4-37) tells them apart. The charts' own height scales, checked where the centre engine stops, are off by about 0.8 km. Both are small beside a spread of 14 km. Times between published points are interpolated, good to about 2 s; Mach is rough, to about 0.1.

**The clocks**, as the typical miss in seconds (ordinary spread / middle half). Leap: height 8.3 / 3.5, seconds 8.9 / 4.2, Mach 8.5 / 2.6. Fall: height 13.5 / 14.0, seconds 13.2 / 13.1, Mach 14.1 / 16.3. **The leap is a firm reading:** moving the limit from 3 to 9 W/cm2 shifts most flights by less than 1 km (Apollo 8 over 10.4 to 13.4 km, Apollo 9 over 23.1 to 25.9). **The fall is not:** calling "cold" 2 instead of 1 W/cm2 moves Apollo 10 from 11.4 to 16.6 km, Apollo 17 from 16.9 to 8.6 and Apollo 13 from 8.4 to 3.0. Mach number does best for the leap by the middle half, winning about 60 of 100 redraws, far under the bar. Height beats seconds for the leap in only 57 to 76 of 100 redraws; the bar was 95. Height and pressure cannot be parted here at all, since our pressure is worked out from height.

**After the fact, so only a new guess.** Seven flights share one shape: a spike, a second drop near 14.6 km, then the leap (Apollo 10, 11, 12, 13, 15, 16, Skylab). Among those the leap misses by 2.0 s in height and 4.3 s in seconds. We picked the seven after seeing them.

**The five flames.** One flame of ours, alone, is as wide as half the engine spacing (2.31 m, from TN D-3612 fig 5) about 1.3 m behind the exit at 11.5 km and 1.0 m at 19 km; at 5 km it just fails to be. So by that sum neighbours would touch from just above 5 km, well before any flight leaped; nothing was computed between 5 and 11.5 km. Our flame knows nothing of five flames meeting, or of gas thrown forward. On Apollo 8 the gauge leaped at 11.2 km, before television saw the first hot gas at the base at 12.7 (D5-15796-1, printed 4-2).

**What looks more likely: the gauge wakes, rather than the heat arriving.** On Apollo 6, 9 and 10 the glow gauge beside it read about 19 to 22 W/cm2 at 19 to 20 km while this one read under 3. On those and Apollo 11, 12, 15 and 16 the gas probe beside it read about 600 K or more by then. If the probe is right, hotter gas cannot chill a cooler gauge; we know this gauge's own temperature only on Apollo 8, about 330 K at its edge. This does not hold for Apollo 4, where the probe read only about 400 K. This reading is ours. The 1969 Boeing report also found the gas warmer than the gauge on Apollo 8, but took it that the sensor "was suddenly cooled", and called that "presently unexplainable" (printed 4-6).

The Apollo 9 report had already said the hot gas returns to the base chiefly by height (printed 17-2). That may well be so; the leap of this gauge does not show it.

**Ruled out:** one bad instrument, one loose connector, chance: it is on all 13 vehicles. (Below 1 W/cm2 is met by 12 of the 13. A rule chosen after seeing the data fits all: below 1.5 and under a fifth of the earlier peak, then up past 5. The early returns on Apollo 8 and 14 may be the same event as the spike at 12 to 15 km that died away on other flights, so "the last climb" may mix two events.) A second gauge across the base, C149-106, also went cold on six of the seven flights we could read (Apollo 16 only just), but it came back, timed at 2.5 W/cm2 rather than 5, at another height, from 2 km lower to 11 km higher. **Not ruled out:** something the gas or soot does to this kind of gauge, a weakness common to its wiring or mounting, or the way the records were cleaned.

**Bets.** Right: height and pressure inseparable (95 %, but true by how we did it); height better than seconds by the middle half (65 %, barely); one flame wide enough (80 %). Did not happen, as I leaned: a 95-in-100 win (25 %), one height for all (3 %), fall within 5 s (7 %), C149 cold over the same heights (20 %).

**Plotted together before?** Not found. The Skylab report (fig 12-1) lays that flight over a shaded band for ten earlier ones, Apollo 4 and 17 left out, and the 1972 handbook (CR-61390, fig 4.5-9) draws five curves in two panels. A 1992 contractor went through all the Saturn flight data, found the heat-transfer part "for the most part, inconclusive", and promised a technical note (CR-192454, PDF p88 to 89). We did not find that note; whether it holds such a plot is a guess. Looked: the 13 flight reports, D5-15796-1, the handbook, CR-192454, CR-192455, NTRS title search, four web searches (no log of the last two was kept).
