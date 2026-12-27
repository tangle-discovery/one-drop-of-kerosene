# Wear that simply adds up could not keep that time, nor could a resonance tied to pump speed. Several things that happen during a run might. We cannot tell them from luck

**What would settle it.** The records of tests 423058A, 424015, 423027 and 421118: how long each run was planned to last, when each vane really broke, what was switched or changed near 110 seconds, and whether pump load or vibration jumped then. Hundreds of full runs passed 110 seconds safely and would show the difference. Marshall's own history (MHM-9, printed 141) cites the reports to open first: its engine office's monthly report for February 1964, page 3, and quarterly report for April to June 1964, pages 6 to 10. We did not find either online.

## The four times
110.2, 110.5, 107.7 and 109.0 s (Biggs, NASA SP-2009-4545, slide 14), a spread of 2.8 s. Four numbers like these allow a clock whose own scatter is 0.8 to 3.7 s (90 % range).

**Caution:** 110.2 s may be when that run was stopped, not when the vane broke. An enthusiast history (enginehistory.org) says the engine of 18 November 1963 "failed but did not catch fire", without a source. The other three alone still spread over 2.8 s.

## The clocks
The rule was set first, in `PREDICTION.md`. Sharp enough: at least 1 chance in 10 for middling inputs. Not sharp enough: under 1 in 100 for 95 % of the inputs a stranger would accept.

| Clock | Chance of four within 2.8 s | Verdict |
|---|---|---|
| **Damage adding up over many runs** | 1 in 22,000, the same as luck. Still only 1 in 560 if damage ran 1,000 times faster by the end of a run | **Not sharp enough** |
| **A crack begun by the start itself, then grown by steady running** | 1 in 14 if growth repeats to 3 %, 1 in 61 at 5 %, 1 in 470 at 10 %, 1 in 3,700 at 20 % | Cannot say, but poor |
| **A resonance tied to pump speed** | about none | **Not sharp enough.** Speed drifts only 0.2 to 2.3 rpm in 2.8 s. Even a resonance with no width fails: the wheels' tones would have to match to 0.02 to 0.04 % |
| **A tone in the liquid that follows inlet pressure** | middle 1 in 14 to 1 in 170 | Cannot say |
| **Falling inlet pressure crossing a limit** | middle 1 in 2,000 | Cannot say, but poor |
| **Heat soaking in** | middle 1 in 130 | Cannot say, but poor. The shaft at the wheel soaks through in 50 to 420 s, so 110 s is possible, but the scatter is 4 to 14 s |
| **Runs planned to end near 110 s** | at best 1 in 64 | Cannot say. The one test list we hold shows none: of 16 runs in spring 1963, eleven were planned for 150 s, three for 10, one for 15 and one for 30. One was ended by the program timer |
| **Something switched at a set time** | near certain | **Sharp enough.** By itself a timer is sharper than the four times. A short delay before the break would fit |
| **A measured quantity of propellant used up** | middle 2 in 5 | **Sharp enough**, if every stand used the same quantity. In the 1963 list one run ended for shortage of LOX, but at 147.2 s |

The 1963 list (with a memo of 25 April 1963) is seven months older than the first break, and parts of its pages are blanked.

## The last two also need a jolt, and its size is not settled
A cracked vane is ready to break at any time, and such a jolt would come about once in 200 seconds of running. To catch all four wheels even one time in ten, the load must rise to about 1.5 to 1.9 times normal in the middle of our ranges, and 1.1 to 2.9 across them. A few per cent is enough only if the crack was already about half its final size early in the wheel's life. We do not know which. No source we found reports a jolt.

## Luck, counted fairly
- Any four breaks within 2.8 s, using the engine's real run lengths: 1 in 12,000 to 1 in 39,000.
- With at most five wheel failures to choose from (Bostwick 1968), and 3 to 30 other coincidences people would have noticed as gladly: **roughly 1 in 150 to 1 in 8,000.** The 3 to 30 is a guess.
- The fourth break alone: **1 in 20 to 1 in 200**, depending on how near counts as the same. Falling inside the first three is 1 in 54 to 1 in 73. This helps only if the pattern was noticed before December 1965, and Biggs does not say.

## How the prediction did
- **Right:** adding up is no better than luck, a resonance tied to speed fails, and we cannot separate luck from a jolt. The jolt must usually be 20 % or more.
- **Wrong:** I expected heat to scatter by ten seconds or more; the middle is seven.
- **Missed:** the crack begun by the start, and the tone in the liquid. Our reviewer found both.
- Git shows the prediction came first (ca6ed60). The ranges and the first result went in together (bfa1b93), so git cannot show that the ranges came before the sums.

## What this rests on
- **Published:** the four times. 1,416 development tests, 103,504 s and 489 full-duration runs to 31 March 1966, less 249, 14,045 and 77 in the last quarter (MPR-SAT-V-66-1, printed 30). That leaves about 412 full development runs by the end of 1965, by subtraction. "150 seconds or more" is printed for the quarter's 77, not for the 489. Speed response (R-3896-1, fig 3-43) and blade damping in water (NTRS 20200001004). NACA TN 3019 gives fatigue scatter of 3 and 4 % for steels and calls aluminium comparable.
- **Measured:** the soak lengths, on our own model; the thrust trend, off R-3896-1 fig 3-44B. **Assumed:** drifts on the stand, part-to-part scatter, crack growth and jolt length. All ranges are in `result.json`.
- One hint, not proof: in the first half of 1964 the makers worked to lower the pump's speed (MHM-9). If the fourth engine had that change, its break at the same second counts against anything tuned to speed.

**Searched for an earlier answer:** NTRS, archive.org, the Huntsville university archive, Marshall's histories for 1963 to 1965, Bostwick 1968, SP-8107, SP-8109, SP-8052, enginehistory.org and the web. Nobody offers a cause. Not read: Young's book on the F-1, and Rocketdyne's own reports.
