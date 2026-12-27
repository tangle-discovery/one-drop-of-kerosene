# Renders

`stand.jpg` and `firing.jpg` are older than `hero.jpg`: no hoops on the tube wall, exhaust not yet split.

These are drawings made with Blender from our own solids, not photographs.

| Picture | What it shows |
|---|---|
| `hero.jpg` | the whole engine, cold, on an outdoor test stand, close frame |
| `stand.jpg` | the same from the same place, 11 m of the stand in the frame (made with the parts as saved at 05:37 UTC; the chamber's bands were missing from it) |
| `firing.jpg` | the same engine and place with the sooty flame (same early parts as `stand.jpg`: chamber bands missing) |
| `cutaway.jpg` | one quarter taken away: chamber and pump sliced, cut faces red (castings, sheet) or bare metal (shafts, bolts) |
| `exploded.jpg` | the engine drawn apart; the frame cuts some parts off |
| `close_pump.jpg`, `close_gasgen.jpg` | near views of the pump and the gas generator |
| not made | the near views `close_head` and `close_nozzle`: written in `scene.py`, never rendered |
| `versions/hero_01.jpg` | the first solid render, of the older and thinner model |

| In the pictures | Where it comes from |
|---|---|
| Every part of the engine and the stand | the solids in `cad2/out`, made by the scripts in `cad2/mods`; positions from `cad2/layout.py` |
| Colour and roughness of each material | the table in `cad2/LOOK.md` |
| Sky, light, marks on the metal, the yard behind the cutaway and the exploded view | drawn by hand |
| The flame | drawn by hand after firing photographs: starts at the lip, 1.2 lips wide 3 m further down |

Few samples a pixel (7 to 10), cleaned by Blender's noise remover, so the finest marks are soft. Bigger or cleaner: raise the two numbers in the command.

How to make them again: first lines of `scene.py`. For the cutaway run `python renders/cut.py` first. `hero.py` is the older script, for the older and thinner model.
