# Remix this machine

You have a copy of a model of the Saturn V's F-1 engine: a ride through it, a viewer, and the sums behind both. Here you change the ride, the viewer or the question you ask it. The engine stays the historic one of 1967. This is not a kit for designing engines.

## First, make it run

    ./remix.sh

You need Python 3.10 or newer, Node 18 or newer, and a network connection the first time. Linux or Mac. It puts everything inside this folder and prints the file to open. The first run took about two and a half minutes on a busy machine; later runs take half a minute to a minute.

Made a mess? `git checkout .` puts everything back.

## Three remixes, a few minutes each

### 1. Follow somebody else
Open `page/ride.config.json`. Near the top:

    "traveller": "kerosene",

Change `kerosene` to `oxygen` or `turbine-gas`. Save. Run `./remix.sh`. Hold, and you ride down a different path, at that traveller's own computed speeds.

To go round the other side, change that traveller's `paths`. For oxygen use `lox-2` in place of `lox-1`. For turbine gas use `exhaust-wrap-right` in place of `exhaust-wrap-left`. All the paths are in `cad/out/paths.json`. Kerosene has one fixed path.

### 2. Change the light, the words or the pace
The same file, lower down:

- `slowdown`: how many times slower than life. `liquid` is for the passages, `fire` for the flame. `pump` and `throat` are slower still, because they are over so fast. Try 60 in place of 24. The page states whatever number you choose. A traveller can carry its own.
- `words`: one line for each place, for example `"words": { "impeller": "Hold tight." }`. An empty `""` says nothing there. Places on the kerosene's way: `inlet`, `inducer`, `impeller`, `volute`, `duct`, `valve`, `manifold`, `slot`, `tube down`, `turn`, `tube up`, `injector`, `groove`, `doublet`, `fire`, `throat`, `nozzle`, `plume`. Another traveller has its own words inside its own block.
- `light`: three lamps, `behind`, `side` and `bulb`. Each has a `colour` and a `strength`; strength 1 changes nothing, 2 is twice as bright, 0 is off. Try `"#ff3010"` for the lamp behind.
- `sound`: `volume` from 0 to 1, and whether it starts with the first press.

Save, then `./remix.sh`.

### 3. Ask "what if?"
One command. Nothing to edit:

    ./remix.sh --lox-warmer 3        the oxygen is 3 degrees C warmer
    ./remix.sh --lox-pressure -20    the oxygen tank pushes 20 psi less
    ./remix.sh --burn-time 160       the turbine has been running for 160 seconds

The new answers appear in the terminal and on the page, and the page says it is a what-if. Run `./remix.sh` with no words to get history back.

Each answer is printed beside Rocketdyne's own table of sensitivities, so you can see how far to trust it. Some are not close. For oxygen 3 degrees warmer we say about 1.4 % less thrust and their table says 2.8 %. For a turbine after 160 seconds we lose about 22 thousand pounds of thrust and their curve loses 16.5. The start model, run with the same change, gives a third answer, and the ride uses that one.

A what-if changes flows, speeds, pressures, timing and sound. It does not recalculate the flame's shape or the wall temperatures.

## Going further

| To change | Look in | Then |
|---|---|---|
| What the screen shows during the ride | `page/src/ride.js`, `page/src/main.js` | `./remix.sh` |
| Light, metal, frost, flame | `page/src/stage.js` | `./remix.sh` |
| Sound | levels in `analysis/sound/sound.py`, then `python analysis/sound/sound.py` | `./remix.sh` |
| A new question for the balance | `solve()` in `analysis/balance/balance.py`, and `remix/whatif.py` | `./remix.sh --your-question` |
| Another traveller | a new block under `travellers`, using paths that carry the same fluid | `./remix.sh` |

To run every check: `.venv/bin/pip install -r requirements-checks.txt`, then `. .venv/bin/activate` and `./check.sh`. The CAD and stress parts need larger tools, named in that file.

## What the extra travellers leave out
- Oxygen: the snail-shaped passage round the pump is given one even speed. The real one is close to that.
- Turbine gas: it moves at the average speed through each space, never above the speed of sound. The jets between the blades are faster and are not followed. Half goes each way round the collar and leaks out as it goes; how evenly is assumed. In the flame it keeps the speed it had at the edge.
- Both see plain round passages in place of the detailed ones the kerosene has.

## If something goes wrong
- "typing mistake near line ...": a comma is missing or extra in the config file. The last item in a list has no comma after it.
- The page is black or says it needs WebGL: try another browser, or switch on hardware graphics.
- `python could not make a virtual environment`: on Debian or Ubuntu, `sudo apt install python3-venv`.
- Windows: use WSL. We have not tried it, or a Mac.
