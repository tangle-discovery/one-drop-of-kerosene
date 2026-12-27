# Drawn, not computed

- Sound: every loudness, the crackle, the valve thumps, the knock and breath when you press, the igniter burst and the muffling inside the liquid. Pitches and times are computed, except the chamber's note (about 500 Hz), which is published: our own sum gave 727 and missed. A healthy engine does not ring, so hearing it at all is drawn. How loud a pump sounds from the camera is not in any source.

## The film of the ride (make_film.py, cut_film.py, make_fire.py)
- A computer with no graphics chip cannot draw this engine fast enough. It gets a film of the ride instead, drawn beforehand by this same page, picture by picture, from the same numbers. Your hand still runs the time: the film moves while you hold and stops when you let go, and the readings beside it are the computed ones.
- The film shows one path of the camera, so you cannot look round in it, and its pictures are 960 by 600, softer than the live page. In the fire every second picture is a blend of its neighbours.
- Its ending is two still pictures of the engine alight, fading into each other. Their flicker and shaking are drawn by the page, with no computed rhythm.
- "Walk round it" loads the real model there too, slowly. Any other device gets the live engine, and gets the film only if four pictures running take more than a third of a second each.

## The place and the light (src/stage.js, src/glsl.js)
- Test stand (beams, columns, catwalk, ladder, concrete piers, floor, flame bucket, feed pipes above the inlets): real-sized but invented, because an engine needs somewhere to stand and something to catch its light.
- Three work lamps, their haze and the small bulbs: light to see by. They set no number.
- The walkway beside the engine, its caged ladder and the glove: there to show the size of the engine, which is taller than three people. We chose their place ourselves; it is not taken from a photograph or a drawing of the stand. The sizes are ordinary ones: top rail 1.07 m above the deck, rungs 0.30 m apart, glove about 0.27 m long.
- Surface wear (each tube's oxide tint, braze lines, rust, casting grain, wet concrete): from photographs of real F-1 parts, placed by noise. The bands are the CAD. So are the tubes when you are near them.
- The tubes from far away: a smooth wall on the outline of the CAD tubes, with 178 and 356 tubes drawn on it in the right places. At that distance a tube is thinner than a pixel, so we draw its average shine instead of sparks.
- A thin warm edge on the lower bell: it keeps the outline clear against the haze.
- Two tall strip lights that only the tubes see, one cold and one warm: they make the two bright streaks. They light nothing else and set no number.
- Frost and its pattern: grows with time on screen before the start and is lost as chamber pressure builds. Which parts carry it follows from which parts hold liquid oxygen; how thick it is, we did not compute.
- Cold vapour and falling ice: ice falls under gravity in engine time; where and when each piece lets go is drawn. The unlit oxygen cloud under the bell scales with the computed oxygen flow.
- Green flash: its colour comes from the public histories of this engine and its timing from our start table; its brightness and length on screen (about 0.3 s) are drawn.
- Flame brightness: the glow follows our computed temperature and pressure, so the bright and dark cells are where we computed them, with two exceptions. Finer cells grow a small flat shock on the centre line, 13.2 m below the exit and about 0.3 m in radius, and the picture leaves it out. At 75 % pressure our sums give two answers, one with a flat shock at 10 m and one without; the picture shows the one without (faults.md, F46). The range of brightness is compressed. A real flame is some hundred thousand times brighter than a lamp-lit wall.
- Dark sleeve and burning edge: the turbine exhaust film and its flow are computed; the opacity, the tongues, and where the edge catches fire (1 to 4 m below the exit) are drawn from firing photographs. Our gas solution has no burning in the mixing layer.
- Turbulent eddies: drawn. They move at the gas speed divided by the slowdown on screen, capped at 26 m/s on screen, and stop when time stops.
- Smoke and fire in the bucket below: drawn. They grow with time since ignition.
- Heat shimmer, bloom, grain, vignette and the eye's adaptation: how a camera and an eye behave.
- Glow of hot metal: black-body light for the computed gas temperature with an assumed lag (0.9 s thin skin, 2.6 s thick shell) and skin at 93 % and 80 % of the gas rise above 300 K. It is dimmed while the flame burns, as an eye stopped down for the flame would see it.
- Throat glow seen from inside the chamber: placed and shaped by the computed wall temperature (peak 797 K, barely visible in the dark), brightened so it can be seen beside the fire.
- Clear air near the eye and a bright line along the axis inside the engine: drawn so that depth can be seen. The gas really fills the bell and would be a bright fog. How the light falls toward the exit follows our computed temperature, made steeper than it is.
- Streaks below the injector: drawn; there are too many jets to solve.

## Inside the passages (src/ride.js)
- The light: a real drop carries no lamp. Ours glows so you can see where you are.
- Red on the fire side of the tube: heat shown as colour. Its place and strength follow the computed temperature of the flame-side face (up to 797 K). From inside you would see the liquid side, about 620 K, which does not glow.
- The other drops and the streaks: placed at random, carried at the local speed, slower near the wall by the usual turbulent profile.
- Shine and grain of the metal: drawn. Shapes are the CAD, with blade, valve and slot shapes assumed.
- Flame during the start: computed at 15, 40, 75 and 100 % chamber pressure and blended between. These are steady pictures at each pressure, not a computed transient. At 15 and 40 % the jet has left the wall inside the bell; those two are faded out 6 m and 11 m below the exit, where they are not converged, and only the drawn burning edge goes on.
- The shaking at full thrust: the trembling view, the rattling walkway, the glove that jumps off the rail and the second fall of frost. We have no computed vibration for the stand, so the size and rhythm are chosen by eye. People who ask their device for less motion get about an eighth of it.
- How much of the hall the flame lights: brighter than our simple light sum gives, so that beams and walkway can be seen beside a flame.
- The last hand's breadth before the fire (through the injector): a smooth round passage along our computed path and width, in place of the CAD plate, whose holes are too small to follow. The orange light that grows ahead of you there is drawn.
- The glow of the drop as it bursts into flame, for the first hand's breadth of the fire: a drawn light at the computed place. Its size and flicker are chosen by eye; we did not compute how one drop burns.
