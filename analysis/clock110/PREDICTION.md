# Prediction, written before any sum was run

**Question, about the record only.** Four F-1 oxygen-pump vanes broke 110.2, 110.5, 107.7 and 109.0 seconds into their runs (Biggs, NASA SP-2009-4545, slide 14). The spread is 2.8 s. Which kinds of clock could keep time that sharply, and which could not?

## What I knew when I wrote this
I had searched for sources, and in doing so did rough sums in my head: the fourth break falling among the first three by luck is about 1 in 50; pump speed moves about 2 rpm for each psi at the inlet; the four times scatter by about 1.2 %. So those three are not blind. No program had been written or run.

Facts found while searching, before this was written:
- By 31 March 1966 the F-1 had made 1,416 development tests lasting 103,504 s. 489 of them ran the full 150 s or more. In the last three months of that, 249 tests, 14,045 s and 77 full runs (MPR-SAT-V-66-1, printed 30).
- The first three numbers (423, 424, 423) and the fourth (421) suggest three test positions. That is my reading of the numbering, not a printed fact.
- After the April 1964 explosion the makers worked to lower the pump's speed (Marshall history MHM-9, printed 141).

## The rule, set now
Each clock gets a spread in seconds and a chance of putting four breaks within 2.8 s.
- **Sharp enough:** at least 1 in 10 for a middling choice of inputs.
- **Not sharp enough:** below 1 in 100 for at least 95 % of the choices a stranger would accept.
- Anything between is "cannot say".

## Odds
| Clock | My odds that it is sharp enough | What I expect |
|---|---|---|
| 1. Chance | not applicable | Four within 2.8 s: 1 in 10,000 to 40,000 with real run lengths. The fourth alone, judged against the first three: 1 in 30 to 1 in 80. After a fair look-elsewhere allowance: 1 in 100 to 1 in 3,000 |
| 2. Fatigue over a whole life | 3 % | No better than chance, within a factor of two. The wheel forgets where in a run it is |
| 3. Heat soaking in | 7 % | Some part of the pump will have a soak time near 110 s (80 %), but the scatter will be ten seconds or more |
| 4. Drift through a resonance | 3 % | The drift in 2.8 s is a rpm or two; a resonance is tens of rpm wide |
| 5a. Something switched at a set time | 95 % for the timer itself | It also needs a large jolt. I expect 20 % extra load or more, or most breaks would miss it |
| 5b. Runs planned to end near 110 s | 25 % | The published counts will not leave room for enough such runs, unless the runs of early 1964 were unusual |
| 6. A measured quantity of propellant running out (added by me) | 55 % | Its scatter is the scatter of the flow, 1 or 2 %, which is what the four times show |

**The end of it:** 75 % that we cannot separate luck from a jolt that comes at the same point of every run, because no source we have describes the tests second by second. If I had to bet on the history: luck 50 %, something in the run 35 %, anything else 15 %.
