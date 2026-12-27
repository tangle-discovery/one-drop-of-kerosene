# One drop of kerosene, through the Saturn V's engine

![The Saturn V's F-1 engine hanging in a test stand, with its pipes, its pump and its split exhaust pipe](renders/hero.jpg)

**Open [`page/index.html`](page/index.html) in a browser.** It is one file and needs no network.

Five F-1 engines lifted the Saturn V off the ground in the years of the Moon flights. This is a model of one. Hold the button on the page and you ride with a drop of kerosene through the pump, down and up inside the wall, and out into the fire; let go and time stops, and the place you are in tells you what somebody learned there.

**Calculated from published documents, never built or tested.** We drew it from printed NASA and Rocketdyne reports and from photographs. It was made by a team of AI agents, and the readers who checked it were AI agents too. No engineer has reviewed it. This is history: nothing here says how to make, fuel, light or run an engine.

<table>
<tr><td width="33%"><img src="renders/cutaway.jpg" alt="The engine with a quarter cut away: ribbed chamber wall, copper injector, pump and shaft"><br>A quarter taken away. The dark ribs are the cooling tubes, seen from the fire's side</td><td width="33%"><img src="renders/close_pump.jpg" alt="Pipes, valves and red caps around the pump"><br>Beside the pump. Most of the thin pipes are our guess</td><td width="33%"><img src="renders/firing.jpg" alt="The engine firing in the stand with an orange flame"><br>Firing. The flame is drawn by hand, and this picture lacks the bands round the tubes</td></tr>
</table>

## There are two models in here

This matters, because the better one is on the page only as its opening picture.

| | thin model | dense model |
|---|---|---|
| Pieces | 47 parts | 77,068 solid pieces: 68,400 in the engine, 8,668 in the test stand |
| Where you see it | **on the page** | in the pictures in `renders/`, one of which opens the page, and in the files below |
| Files to open | [`cad/out/f1.step.gz`](cad/out/f1.step.gz) (STEP, mm, 47 named parts), `cad/out/*.glb` | [`models/dense/`](models/dense), 15 GLB files, 87 MB: 14 for the engine, one for the stand |
| Drawn by | `cad/f1.py` | `cad2/mods/`, one script for each of those 15 files |
| Checked | sizes and overlaps, see the faults | sizes against one shared table; overlaps known and not mended |

The thin model came first and is what all the sums use. It was marked 2.5 out of 10: right in outline, thin in detail. The dense one was made afterwards in about an hour, and nobody got round to putting it on the page.

## What came out

- **What probably kept the wall alive was dirt.** Seventy percent of the kerosene runs through the tubes that form the wall, before it burns. In our sum that alone is not enough: with clean metal the hottest spot reaches 1,432 °C, and this alloy melts between 1,393 and 1,427. The engine's data book prints 975 °F, about 524 °C. To get there we had to lay a coat of soot on the wall, 2.26 times as thick as the published formula gives. A film of cooler gas along the wall would do the same job, and we cannot tell the two apart.
- **Three forecasts of real F-1s came close.** We tuned nothing to them. Thrust on Apollo 15: 1.3 % low. Its acceleration when the outer engines stopped: 1.8 % low. The sound power of five engines on the stand: 213.9 dB against 213 measured, though above 63 Hz ours is up to 12 dB too loud.
- **Others missed, some badly.** The chamber's own note: 727 Hz against about 500. Fuel used during the start: 94 % too much. Pressure lost in the tubes: 37 % too much. The page has the whole table, hits and misses together.
- **Two printed numbers about the tubes lean different ways.** How much liquid the tubes held says they were deep; how much pressure they cost says they were nearly round. One photograph of a cut tube at the throat, with a ruler in it, would settle it. We found none.
- **How many holes the injector has.** NASA's history says 6,300, NASA's injector book 2,832. A program counted 2,906 in a 1965 photograph, and about 2,863 after its mistakes were taken out by eye. So the book, not the history.
- **A heat gauge on the rocket's flat base went cold on all thirteen flights,** right above the fire, and then came back. We compared the charts and could not say why.

## The main sizes

| | | | where from |
|---|---|---|---|
| Thrust at sea level | 1,522,000 lbf | 6.77 MN | printed |
| Length, pump inlets to the end of the bell | 230 in | 5.84 m | printed |
| Width of the bell at its end | 147 in at most | 3.73 m | printed envelope |
| Weight, dry | 18,619 lb | 8,445 kg | printed |
| Propellants, every second | 5,737 lb | 2,602 kg | printed |
| Pressure in the chamber | 982 psia | 67.7 bar | printed |
| Throat | 34.99 in across | 889 mm | from the printed area |
| Cooling tubes | 178, then 356 below the split | wall 0.018 in, 0.46 mm | printed |
| Shaft speed | 5,492 rpm | | printed |
| Turbine power | 53,146 hp | 39.6 MW | printed |

[`SIZES.csv`](SIZES.csv) is the one table: 201 rows, each with its unit, its source, and whether it is published, measured by us off a drawing or photograph, calculated, fitted or assumed.

## What is calculated, and what is assumed

**Calculated:** the balance of pumps, turbine and chamber at full thrust; the start, step by step in time; the gas in the bell and the flame below it, by two methods; the heat in the tube wall; the stress in a tube, a turbine wheel and a blade, by three methods; the scatter between engines; the pitches of the sound.

**Fitted, so their agreement proves nothing:** the full-thrust balance, the soot, and the warm-up time of the small burner that drives the turbine.

**Assumed:** the shape of the tubes at the throat, the valve times (round numbers of ours), the insides of the pump wheels and valves, the profile of the turbine discs, most small pipes, wires and brackets, the steering actuators, and every tolerance.

**Drawn, not calculated:** the stand, the light, the frost, the churning in the flame, how loud things are. [`page/DRAWN.md`](page/DRAWN.md) lists it all.

## What is wrong with it

The machine

- You ride through the thin model and take it apart. The dense one is on the page only as a picture.
- **The dense model has parts inside other parts.** Known, listed in `cad2/fit/`, not mended. The worst by far is the foot of the bracket that carries the control valve: three fifths of that plate sit inside the foot of a strut, about 224,000 mm³. Then come wiring boxes and plugs sunk into their neighbours, up to 35,000 mm³; valve stubs in the oxygen valves, 28,000; and foot welds in the chamber's bands, 16,000. Those lists are samples: up to ten places of each part, and some were cut off after 70 seconds. The lists for the chamber and the small pipes are from an earlier build: they count 301 and 149 pieces more than we publish.
- Some of its small tubes, wires and brackets touch nothing, and 83 of 359 wire clamps found nothing to hold.
- Beside photographs an agent gave its picture 50 out of 100: the thicket of thin pipes is too even, where the real engine has a few very big smooth ducts with dark gaps between them.
- The thin model has one solid that a strict CAD program may refuse, the oxygen dome. The jacket digs up to 1.9 mm into the tubes, the heat exchanger 1.6 mm. 110 of 125 neighbouring pairs were tested for overlap; the other 15 were not.
- Whether the thin model rebuilds cleanly when its sizes change was never tested.
- Its parts add up to 6,513 kg of the published 8,445. Some wall thicknesses were chosen with the published weights in view. For six of the 47 parts the weight was worked out with another metal than [`parts.csv`](parts.csv) names. The largest is the exhaust ring: weighed as Hastelloy C, listed as 347 stainless steel, which would make it 44 kg lighter.

The sums

- The wall temperature at the throat is fitted, not predicted.
- The start is too eager. By 90 % thrust ours has used nearly twice the fuel the data book gives, and 14 % more oxygen. Oxygen alone spins our pump to 107 rpm where a man who was there remembers 700 to 1,000. After cut-off ours still turns at 839 rpm when the real one had stopped.
- Raise one input by 1 % and compare with the maker's own table: only 8 of 37 large effects come within a fifth of theirs.
- The gas has no friction and no soot of its own, and the average pressure at the exit is 20 % low.
- The heat formula reads 69 % high on a NASA hot-air nozzle. On a small NASA kerosene engine it was between 9 % low and 30 % high.
- The flame on the page leaves out a small flat shock that finer sums found 13 m below the bell.
- Treated as elastic, the hot side of a tube is stressed to 1,241 MPa where the metal yields at 792. It gives way once, by about 0.27 %, and then holds, in our sum. We have no measurement to compare with.

The pictures and the page

- `renders/stand.jpg` and `renders/firing.jpg` were made without the bands round the tubes and before the exhaust pipe was split. `renders/exploded.jpg` cuts parts off at the edge. `renders/cutaway.jpg` shows a small stray piece inside the chamber near the throat.
- On a computer without a graphics chip the page plays a film of the ride instead, and walking round the engine is slow.
- After the ride, six stories about places outside the engine come up by themselves, one every 21 seconds. Whoever leaves before the second minute is up misses the last ones. They are all in the list under "What people learned".

[`faults.md`](faults.md) is the reviewers' list, 64 entries, each marked mended or open. The last three were found on the day of publication.

## Who checked what

Second readers, all of them AI agents, did the following:

- opened the source of every story on the page again. An independent reader of the first twelve found nine as written and three that claimed too much; those were corrected;
- recomputed the balance, the units and the tables, and found that one early score rested on a number taken from the very table it was scored on. The score fell from 33 of 37 to 8 of 37;
- read four of the thirteen heat gauge charts again without seeing our figures, and agreed within 0.2 km.

The team itself read the STEP file back and compared all 47 parts by volume and size, and rebuilt the dense model once from a fresh copy: 77,085 pieces, against 77,068 in the build we publish.

One more reader, who had no part in the engine or in packing this folder, read it before it went out and worked these numbers out again from the files:

| Number | From | It came out as |
|---|---|---|
| Pieces of the dense model | counting them in the 15 GLB files | 77,068, of them 8,668 in the stand |
| Weight of the 47 parts | volume times density, `cad/masses.csv` | 6,513 kg, 77 % of the published weight |
| Fuel and oxygen used before 90 % thrust | adding up the start table, `analysis/balance/start.json` | 249 gallons against 128 (+94 %), 705 against 620 (+14 %) |
| Thrust and acceleration on Apollo 15 | `validation/gas/flight_check.json` | 1.29 % and 1.83 % low |
| Hottest clean metal at the wall | `analysis/thermal/results.json` | 1,705 K, which is 1,432 °C |
| Heat formula on the NASA hot-air nozzle | 5,388 against 3,189 W/m²K | 69 % high |
| The worst overlap in the dense model | 20,000 random points in the two solids | 224,000 mm³; the list says 229,000 |

That reader found and mended these: the worst overlap was missing from this page; the three checks of the page could no longer open it, because the page we publish is locked against outside scripts; the check of the stories stopped watching before the last two came up; `./remix.sh` stopped at the end with newer versions of Node.

Run again from this copy on a Linux computer: the start, the balance, the drop's journey, the tolerances, the sound, the stored shape of the thin model, the page and the ride. All gave the stored numbers. The page here is what [`page/build.mjs`](page/build.mjs) makes of these files. It opened without an error in a sealed frame 495 and 1,440 pixels wide, on a computer without a graphics chip, where the ride plays as the film.

**Nobody has checked** the dense model against drawings, or any of this against a real engine. The gas, the cooling and the stresses were not run again, for lack of Cantera, CalculiX and FEniCSx on that computer; their results are the team's. Neither model was rebuilt from this copy. We made the GLB files of the dense model for this publication and opened two of the fifteen in Blender. We have not tried the page on a real phone.

## Branch from it

**Look, and take a part out.** On the page, finish the ride, tap a part, choose "Take it all apart". For the dense model, drop any file from [`models/dense/`](models/dense) into Blender or any GLB viewer. The files share one origin, so they fit together, and every piece carries its name. Hide it, move it, export it.

**Change the ride, or ask what if.** You need Python 3.10 and Node 18 or newer, and a network connection the first time.

    ./remix.sh                      # the engine as it was
    ./remix.sh --lox-warmer 3       # the oxygen 3 °C warmer
    ./remix.sh --burn-time 160      # the turbine after 160 seconds

In [`page/ride.config.json`](page/ride.config.json) you can follow the oxygen or the turbine gas instead of the kerosene. [`remix/README.md`](remix/README.md) has more.

**Change a size of the dense model.** The shared sizes stand at the top of [`cad2/layout.py`](cad2/layout.py); each script in `cad2/mods/` says which of its own are published and which assumed.

    pip install numpy scipy numba pillow manifold3d
    ./cad2/build.sh pump                         # one part, or all fifteen without a name
    python cad2/to_glb.py pump                   # new models/dense/pump.glb
    python cad2/fit.py pump ducts,turbine        # what now runs into what
    python cad2/see.py all a.png view=hero size=900 min=12

**Change a size of the thin model or of the sums.** Edit [`spec.py`](spec.py), then `python spec.py`, `python cad/f1.py` (needs build123d) and `./remix.sh`. The dense model does not read `spec.py`; it has its own copy of the main sizes in `cad2/base.json`.

**Check the sums:** clone the repository (one check asks git which files belong to it), then `pip install -r requirements-checks.txt`, `sh analysis/thermal/get_nist.sh` for one table that is not ours to copy, and `./check.sh`. One of its twelve checks, the stresses, also needs CalculiX, Gmsh and FEniCSx and fails without them.

We ran the steps of `./remix.sh` one by one from this copy, without its setting up of Python and Node. The commands for the two models we have not run here; the team ran them in its own copy.

Good places to start, worst first:

1. Put the dense model on the page. 87 MB has to become about 3.
2. Clear the overlaps in `cad2/fit/`, beginning with the bracket of the control valve.
3. Make the big ducts lead and the thin pipes hide behind them. [`cad2/LOOK.md`](cad2/LOOK.md) says what photographs show.
4. Find one photograph of a cut tube at the throat. The National Air and Space Museum holds an engine cut lengthwise, object A19751437000.
5. Explain why the chamber sang at about 500 Hz and not at 727.

Fork it, say in your README which commit you started from, and link back.

## Where things are

| | |
|---|---|
| `page/` | the page, its source, the film for weak computers |
| `models/dense/` | the dense model, 15 GLB files, metres, y up, throat at the origin |
| `cad/`, `cad2/` | the programs that draw the thin and the dense model |
| `renders/` | pictures, and the Blender script that made them |
| `spec.py`, `parts.csv`, `sources/` | sizes, parts with the maker's part numbers, sources and where they disagree |
| `analysis/` | the sums. Most folders have a page of results that starts with what went wrong |
| `validation/`, `tolerances/` | the same methods on other people's measurements; how far two engines may differ |
| `frontier.jsonl` | the twenty stories, each with its source and who opened it again. [`FRONTIER.md`](FRONTIER.md) explains the fields |
| `making/moments.md`, `decisions.jsonl` | the team's diary and its choices |

`shasum -a 256 -c CHECKSUMS.sha256` checks every other file here. [`NOT-INCLUDED.md`](NOT-INCLUDED.md) lists what was left out and what we changed.

## Licence

Our own work is under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), whichever you prefer. What is not ours is listed in [`THIRD-PARTY.md`](THIRD-PARTY.md) and keeps its own terms. This is not the work of NASA or Rocketdyne, and neither had a part in it.
