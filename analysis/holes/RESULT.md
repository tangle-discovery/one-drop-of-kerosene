# The injector in the 1965 photograph has about 2,860 holes, not 6,300

A program straightened the plate, found 29 rings and counted the holes over the whole visible face. The picture is Rocketdyne 1DB21-8/12/65/C1A,
[on this page](http://heroicrelics.org/info/f-1/f-1-injector.html); it is linked, not copied. Written before the program: [PREDICTION.md](PREDICTION.md). Run: `holes.py`. Numbers: `result.json`.

| | holes |
|---|---|
| Counted by the program, as it came out | 2,906 |
| Corrected by eye in 12 random patches (201 marks: 4 false, 1 hole missed) | 2,863 +/- 65 (two standard deviations) |
| If the strips hidden by the radial baffles were as full of holes as the rest | 3,311 |
| Published table (1,404 fuel, 1,428 oxygen) | 2,832 |
| NASA's history, SP-4206 (3,700 fuel, 2,600 oxygen) | 6,300 |

**Can the picture tell them apart? Yes.** Moving the threshold by a quarter either way gives 2,872 to 2,934. Every knob shaken in turn, hard: 2,774 to 3,024.
Planted false holes 0.2 inch wide were found every time. For 6,300, holes would have to sit about 0.3 inch apart on average all the way round every ring (my sum);
in the ring I calibrated on, the two holes of one *pair* are 0.35 inch apart, and a wide gap follows each pair.

**Ring by ring** is the stronger test, because a total can come right by luck. I compared only after counting. Of 29 rings, 16 match the published number exactly and 24 are
within two. The other five are too high, by 3 to 18, together 38. I looked at why: 22 are slotted screws taken for holes, and 14 are holes marked twice. The program also made
a false thirtieth "ring" of 31 shadows on the wall of the large baffle. All these faults are still in the 2,906.

**What the picture cannot show.**
- What is behind the baffles. But rings match the published numbers from the visible part alone, so the hidden strips probably hold few holes or none.
- Spots of 0.05 inch or less. At 0.075 inch a finer template finds 81% of planted ones; it finds 87 unexplained small spots on the whole face (dirt, screws or holes), and 6,300 would need about 3,400.
- Other injectors. This is one plate. SP-4206 may describe another one, or count something else; I do not know where its number comes from.

**How far to trust me.** I knew both totals and the published list before I began. The threshold, hole size and spacing were set in one ring in one compartment, as promised.
The method was not right first time. Three earlier versions gave 4,863, 4,116 and 3,064 marks inside the rim, because they also marked shadows, groove edges and dots on the baffles.
I removed those by rules about shape and place (dark lines along a ring are grooves; a mark's dark area must be at least half that of the smallest hole in the calibration ring; it must lie on a ring).
Each rule was added after I saw false marks in the picture, but I also saw the totals fall. The finer template was added last. The eye check is mine too; someone else should repeat it.

**Against my prediction.** I expected 2,650 to 2,850 seen and at most about 3,100 filled. Both came out higher: 2,906 (2,863 corrected) and 3,311. I had thought the baffles would hide some of the holes.
