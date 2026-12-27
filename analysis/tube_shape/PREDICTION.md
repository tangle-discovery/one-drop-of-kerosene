# What shape were the F-1's cooling tubes at the throat?

Written before any run in this folder, and committed alone. We are asking what the record says about an engine that flew in 1967. No public source we have opened prints the answer.

## The question
Two printed numbers depend on the shape of the tubes. The jacket held 105 gallons of prefill (R-3896-1, PDF p207; "103-105 gal" on p34). The fuel lost 242 psi in it (p207; 244 on p34). **Does one shape satisfy both?**

## The family of shapes
One number: **D, the depth of a tube over its width at the throat, measured outside.** The width is fixed by the spacing of 178 tubes round a throat of 961.4 square inches: about 0.63 in.

- D = 1: round. The metal's perimeter shrinks to fit the spacing.
- D = about 2.2: the full perimeter of the 1.093 in stock tube is kept, so the tube is deep and narrow. This is the ceiling.
- In between, each station along the tube keeps the same share of its spare perimeter. Below the 3:1 split and at the tube ends the stock size nearly equals the spacing, so every member of the family is nearly round there.

## What we already know: this is only partly blind
We have run three members of this family before (`analysis/thermal/RESULTS.md`), with one set of assumed losses:

| D | Fill, gal | Drop, psi |
|---|---|---|
| 1 | 85 | 332 |
| 1.14 | 90 | 242, fitted |
| 2.2 | 128 | 64 |

So we know the two central answers differ: near 1.14 from the drop, and, by reading between the rows, near 1.5 from the fill. **What we do not know is how wide each band is once every uncertainty is carried, and so whether they overlap.**

We also know that the manual says the tubes were hydraulically formed from 1-3/32 in stock (p34), that the engine had a prefill level detector (R-3896-3), and that the countdown topped the jacket up. The last two suggest a fill to a level, perhaps not to the brim. Search results have shown us a few lines of NASA SP-8087 saying that tapered tubes were made from one straight tube. We stopped reading there. We have not looked for, or been shown, a cut tube, a section drawing or a throat dimension.

## What we expect
| | Middle | 90 % band |
|---|---|---|
| D from the drop alone | 1.15 | 1.0 to 1.5 |
| D from the fill alone, both manifold rings counted | 1.5 | 1.25 to 1.8 |
| D from the fill alone, rings not counted | 1.95 | 1.7 to above the ceiling |

- **We expect the first two bands to overlap, between about 1.25 and 1.5.** One shape near 1.35 would then serve both. We give this about 65 %.
- We expect no overlap if the rings are left out.
- We expect the unknown losses at the ends of the tubes to be the largest uncertainty in the drop, and the volume of the manifold rings to be the largest in the fill.
- For the wall: a deeper tube carries slower fuel, so more soot is needed to hold the printed 975 F. We expect 2.5 to 3.5 times the published formula at D = 1.35, against 2.26 for round.

## What would make us wrong
- The two bands do not overlap with the rings counted. Then the numbers contradict each other inside this family, and we say so.
- They overlap over more than half of the range from 1 to 2.2. Then the answer is "cannot tell".
- The common value lies outside 1.2 to 1.5.
- The largest uncertainties are not the two we named.

## Rules for the run
- Bands are 90 %, from one joint random draw of all uncertain inputs.
- The ranges are written in `tubes.py` before the first run. If we change one afterwards, RESULT.md says which and why.
- Nobody working on this opens `SEALED.md` or looks for a picture of a cut tube until RESULT.md is committed.
