# What is not in this repository, and what we changed

## Never made

- A page with the dense model on it.
- Close views of the engine's head and of the bell; a film.
- A check of the dense model against drawings.

## Left out

- The conversations of the agents, their working rules and task lists, and the history of their commits.
- **How the engine was made.** The team had collected a build order with estimated times and a column on how each part was made. This repository is about what the engine was, so both are out, together with the part of the page that played the build order.
- Two of the page's twenty-two stories, for the same reason: one on how the chamber's joints were made, one on what filled the tubes before the start.
- What set off the fire in the real engine: the fluid, and the pressures at which it and the fuel valves moved. In our sum those are now three fixed moments, the ones the team's own program came to, so the table of the start is the same number for number. A small side study of the rotor's inertia (`inertia_study.py`) hung on those pressures and is out. The start on the page stays: it is history at the level NASA's public books tell it, and its valve times are round guesses of ours, not settings.
- The one table of fluid data from NIST. `analysis/thermal/get_nist.sh` fetches the same bytes. Without it the programs in `analysis/thermal/`, `analysis/tube_shape/`, `analysis/structure/` and `validation/thermal/` stop, and so does `./check.sh`; their results are here. `./remix.sh` does not need it.
- Downloaded reports, scans and photographs. They are linked.
- Files the scripts make again: the fine GLB and the unpacked STEP of the thin model, and the raw build of the dense one (117 MB). `models/dense/` holds the same solids as GLB.
- An earlier page with tabs (Fire, Take apart, Build, Proof). It still claimed that 33 of 37 effects matched the maker's table. The team withdrew that number, so we publish only the last page.

## Changed

- **`page/index.html`** is the team's last page with these differences: the build order and two stories are out, the parts list has no line on how a part was made, the start is written as fixed moments (above), one reading about it is shorter, two notes on sources say "could not open" instead of "blocked", the page forbids itself any network, it tells a surrounding page how tall it wants to be, and inside a closed frame its links turn into plain text. The licence note of three.js was added. No number and no part of the engine changed.
- `page/build.mjs` builds the page with the same differences. We ran it on these files, and the page here is what it made. Only the three packed models inside were taken from the team's page: the same bytes once unpacked, 0.24 MB smaller packed. Its size limit is now 7 MiB, because newer versions of Node pack looser and it stopped at 7,000,000 bytes.
- `page/check_page.py`, `check_view.py`, `check_film.py`, `make_film.py`, `make_fire.py` and `make_poster.py` open the page without its lock on outside scripts, or they could not look at it. `check_page.py` watches the stories for 129 seconds instead of 86: the sixth comes up after 111.
- `validation/check_page_data.py` now copies the table from NIST along. Without it that check could never pass on the cooling.
- `analysis/sound/browser.json` was measured again after a name in `page/src/sound.js` changed. The pitches are the same.
- `parts.csv`: one column and one row taken out, a few words changed.
- `frontier.jsonl`: twenty rows instead of twenty-two; the names of our local copies of the sources are gone.
- `faults.md`, `decisions.jsonl`, `making/moments.md`, `sources/SOURCES.md`: lines about the build order, the handling of the repository and who said what within the team are taken out or reworded. No finding about the engine is. `faults.md` has three new entries, F66 to F68.
- `analysis/balance/start.py`: a new note at the top, and three conditions on pressure replaced by three moments. `start.json` was made again with it. Only the run at half the time step differs, by 0.0004 s. `check_balance.py` has one line less.
- Paths of the computer it was made on are taken out of `check.sh`, `renders/cut.py`, `renders/scene.py`, `analysis/structure/run_all.py`, `validation/blades/recount.py` and `cad2/kit.py`. The last one also lost the queue it used on a shared computer.
- One kind of part in the dense model is called `braided-sleeve` instead of a shorter name.
- `cad2/to_glb.py`, `cad2/LICENSE-OFL-glyphs.txt`, `SIZES.csv` and `models/dense/` are new.
- The team's licence note is replaced by the two licences here.

These files differ from the team's own, by the changes above or by a word or two: `.gitignore`, `FRONTIER.md`, `README.md`, `analysis/balance/check_balance.py`, `analysis/balance/start.json`, `analysis/balance/start.py`, `analysis/sound/browser.json`, `analysis/structure/run_all.py`, `analysis/tube_shape/SEALED.md`, `build/make_geometry.py`, `cad2/fit/wiring.txt`, `cad2/kit.py`, `cad2/mods/lines.py`, `cad2/mods/wiring.py`, `check.sh`, `decisions.jsonl`, `faults.md`, `frontier.jsonl`, `making/moments.md`, `page/DRAWN.md`, `page/build.mjs`, `page/check_film.py`, `page/check_page.py`, `page/check_view.py`, `page/index.html`, `page/make_film.py`, `page/make_fire.py`, `page/make_poster.py`, `page/make_proof.py`, `page/proof.json`, `page/src/glsl.js`, `page/src/live.js`, `page/src/sound.js`, `page/src/stage.js`, `parts.csv`, `renders/README.md`, `renders/cut.py`, `renders/scene.py`, `sources/SOURCES.md`, `sources/geometry.csv`, `spec.py`, `tolerances/RESULTS.md`, `validation/blades/recount.py`, `validation/check_page_data.py`, `validation/mutate.py`. Every other file of the team has its original bytes.
