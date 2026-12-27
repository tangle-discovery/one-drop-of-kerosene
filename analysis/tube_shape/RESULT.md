> **After review, 24 December 2026: weaker than it says below.** Our reviewer reran this with ranges an outsider might fairly choose, and the gap closed: up to 10 gallons lying elsewhere gives -0.10, doubled end losses -0.20, a freely unknown loss at the feed slots -0.24 to -0.34. The fill still asks for the deeper tube, in 69 to 99.7 % of draws. So the two numbers **lean different ways; they do not contradict each other**. The text below is left as it was committed, before any evidence was opened (F36 in `faults.md`; the run is `outsider.py`).

# The two numbers disagree, narrowly

**No single shape in our family satisfies both printed numbers.** The jacket's pressure drop says the tubes were nearly round at the throat. The jacket's fill says they were half as deep again as they were wide. The two 90 % bands miss each other by 0.05. In 99.7 % of 6,000 joint draws the fill asks for the deeper tube.

We predicted, at 65 %, that they would overlap. **We were wrong.**

## The bands
D is depth over width at the throat. 1 is round; 2.16 is the ceiling, with all of the stock tube's perimeter kept.

| Evidence | Middle | 90 % band | We predicted |
|---|---|---|---|
| Drop, 242 to 244 psi | 1.18 | 1.07 to 1.31 | 1.0 to 1.5 |
| Fill, 103 to 105 gal, manifold rings counted | 1.53 | 1.36 to 1.70 | 1.25 to 1.8 |
| Fill, rings not counted | 2.04 | 1.89 to above the ceiling | 1.7 to above the ceiling |

A second run with other random numbers, half the draws and twice the stations moved no edge by more than 0.02. The hydraulics agree with the earlier cooling march to 0.1 % on drop, and to 0.5 % on tube volume.

## How the prediction did
- **Wrong:** the overlap, and so the shared value near 1.35.
- **Right:** no overlap without the rings; end losses as the largest doubt in the drop; the soot range.
- **Half right:** we expected the manifold rings to be the largest doubt in the fill. The height of the tube ends matters just as much.

## How strong is this?
Not very. The gap is small, and we set the input ranges ourselves. Two things we do not know could close it:
- **If the fill is right (D near 1.53),** the drop needs about 100 psi more (63 to 131) lost somewhere other than we allowed. That is about three times our end losses. The fuel entered each down tube through a slot, and the slot's size is not in any source we have. An opening equal to about 0.27 square inch per tube would do it. We inferred that number; nobody printed it.
- **If the drop is right (D near 1.18),** about 12 gallons (6 to 17) of the 105 sat somewhere other than the tubes, the two rings and our small allowance for passages.

Two limits on what each number can show:
- **The drop is mainly a floor.** Any loss we missed makes the real tubes deeper than we say.
- **The fill can err either way.** Liquid elsewhere makes the tubes rounder; a jacket not filled to the top makes them deeper.

## Afterwards: what might reconcile them
We did this after seeing the result, so it is exploration, not a test.

The two numbers do not look at the same part of the engine. About 80 % of the drop's response to depth comes from above the 3:1 split, where the throat is. About 58 % of the fill's response comes from below it. So we let the tubes below the split have their own share of spare perimeter.

Then 90 % of draws can meet both numbers. The throat comes out **nearly round, D = 1.12 (1.02 to 1.27)**, and the tubes just below the split deep, keeping about 70 % of their spare perimeter (45 to 92 %). Two unknowns fitted to two numbers will usually succeed, so this shows only that such an engine is possible.

## What each shape would mean for the wall
| D | Depth, in | Fuel speed at throat, m/s | Soot needed for the printed 975 F, times NASA's formula | Heat into fuel, MW | Yield over elastic crown stress |
|---|---|---|---|---|---|
| 1.00 | 0.63 | 41 | 2.26 | 33.9 | 0.64 |
| 1.18 | 0.74 | 33 | 2.59 | 30.1 | 0.64 |
| 1.35 | 0.85 | 28 | 2.89 | 27.3 | 0.63 |
| 1.53 | 0.96 | 24 | 3.20 | 24.9 | 0.63 |
| 2.16 | 1.36 | 16 | 4.24 | 19.3 | 0.63 |

- Crown stress cannot tell the shapes apart. The crown keeps the same radius in this family, and the wall is held at 975 F in every row.
- **The fully deep tube barely fits.** In the chamber barrel it would be 1.32 in deep inside a jacket measured at 20.6 +/-0.35 in radius. The chance that it leaves room for the metal is about 1 %. For D = 1.53 it is about 36 %, for 1.18 about 76 %. The jacket radius was scaled from photographs, so this is a hint. It applies only if the barrel follows the same rule as the throat.

## What would settle it
A cut tube at the throat, or the section on a tube drawing. Failing that, the slot dimensions, or a statement of what the 105 gallons filled.

## Record
- Prediction: `PREDICTION.md`, commit 5aa79e2, before any run. Model and input ranges: committed next, before the first run. No range was changed afterwards. The only later edit to `tubes.py` lets the lower tubes have their own share, for `followup.py`.
- A combined estimate stored as `joint_D` in `results.json` is not quoted: only about 11 draws carry its weight.
- We have not opened `SEALED.md`, or looked for a picture, section or dimension of a cut tube. This file was committed first.
