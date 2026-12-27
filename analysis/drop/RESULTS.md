# One drop's journey

`python drop.py` writes `drop.json`, which the page plays back.

| Question | Answer | Kind |
|---|---|---|
| Where does it go? | 16.4 m of pipe, pump, wall and injector, then out through the fire | path from our CAD; some inner shapes assumed |
| How fast at each place? | flow at that instant, divided by the open area there | computed |
| In the wall tubes | speed from the cooling analysis | computed |
| In the turning wheel | it follows the space between two blades while the shaft turns about 2.7 times | computed from assumed blade shapes |
| In the fire | speed from our gas field, reduced 8 % for the real engine's incomplete burning | computed; the 0.35 m over which the drop burns is assumed |
| When does it burn? | 3.6 s after the start; halving the time step changes nothing in the fourth figure | computed |

The launch moment is chosen so that this drop reaches the injector just after the glycol in the tubes has gone, so it is among the first kerosene to burn.

The page slows it: about 24 times in the liquid, 72 in the pump, 1,800 in the fire and 9,000 at the throat. The number on screen is the one in use.

Weak points: the start uses up fuel faster than the real engine did (see the predictions table), so the real drop would arrive later. We do not model the drop breaking into spray.
