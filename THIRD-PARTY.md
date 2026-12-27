# What is not ours

The two licences at the top of this repository cover what we made. What is listed here keeps its own terms.

## Inside the files

| What | Whose | Where | Terms |
|---|---|---|---|
| [three.js](https://github.com/mrdoob/three.js) 0.170.0 | three.js authors | inside `page/index.html` | MIT. The notice stands at the end of the page |
| Gas data, `analysis/gas/thermo_cho.inp`, 16 kB | [NASA CEA](https://github.com/nasa/cea), `thermo.inp`, records copied unchanged | the chemistry of the fire | Apache-2.0, the same text as [`LICENSE-APACHE`](LICENSE-APACHE) |
| Outlines of 40 letters and digits, `cad2/glyphs.json` | [Liberation Sans Bold](https://github.com/liberationfonts/liberation-fonts), digitized data copyright (c) 2010 Google Corporation, copyright (c) 2012 Red Hat, Inc. with Reserved Font Name Liberation | the stencilled words on the dense model | SIL Open Font License 1.1, with its notice in [`cad2/LICENSE-OFL-glyphs.txt`](cad2/LICENSE-OFL-glyphs.txt). `cad2/glyphs.json` stays under it |

The outlines carried no note of where they came from. We compared all 40 with the font, and they match in place and width.

`page/package-lock.json` names esbuild (MIT), which `./remix.sh` downloads. The programs the sums and drawings use are not copied here either: NumPy, SciPy, Numba, Cantera, Pillow, Matplotlib, build123d, manifold3d, CalculiX, Gmsh, FEniCSx, Blender, Playwright.

## Numbers we read from other people's work

The documents are linked, not copied. We took numbers and short quotations, and each one names its page. [`sources/SOURCES.md`](sources/SOURCES.md) says what came from where and where the sources disagree.

| Document | What it gave us |
|---|---|
| Rocketdyne [R-3896-1, Engine Data](https://archive.org/details/r-3896-1-technical-manual-engine-data-f-1-rocket-engine-31-mar-1967), 1967 to 1972 | ratings, pressures, flows, the envelope drawing, the table of sensitivities |
| Rocketdyne [R-3896-4, Illustrated Parts Breakdown](https://archive.org/details/r-3896-4-f-1-rocket-engine-illustrated-parts-breakdown-20-apr-72), 1972 | part numbers, bolt counts |
| Rocketdyne R-3896-3, [vol. I](https://archive.org/details/r-3896-3-vol-i-f-1-rocket-engine-maintenance-and-repair-vol-i-09-may-73) and [vol. II](https://archive.org/details/r-3896-3-vol-ii-f-1-rocket-engine-maintenance-and-repair-vol-ii-09-may-73), 1973 | alloys and one weight |
| [NASA SP-4206, Stages to Saturn](https://archive.org/details/stagestosaturnte00bilsrich) (Roger Bilstein) | the history |
| [Robert Biggs, F-1 Saturn V First Stage Engine](https://ntrs.nasa.gov/citations/20100027316), in a NASA collection of talks | how the start went, what broke |
| NASA design monographs [SP-8087](https://ntrs.nasa.gov/citations/19730022965), [SP-8089](https://ntrs.nasa.gov/citations/19760023196), [SP-8109](https://ntrs.nasa.gov/citations/19740020848), [SP-8110](https://ntrs.nasa.gov/citations/19740026132), [SP-8120](https://ntrs.nasa.gov/citations/19770009165) | tube wall, injector holes, pumps, turbine, nozzle |
| NASA's 1993 flow study of the F-1 nozzle, [19950017010](https://ntrs.nasa.gov/citations/19950017010) | the shape of the wall, read off a plot |
| J. C. Oefelein and V. Yang, Journal of Propulsion and Power 9(5), 1993 | the chamber's note, the test injectors |
| NASA [TN D-3221](https://ntrs.nasa.gov/citations/19660010301), [TP-2862](https://ntrs.nasa.gov/citations/19890006608), [TR R-6](https://ntrs.nasa.gov/citations/19980228067) | measurements by others that we tested our methods on |
| Kramer, NASA, [19660014564](https://ntrs.nasa.gov/citations/19660014564), and SP-8072, [19710023719](https://ntrs.nasa.gov/citations/19710023719) | the measured sound of five F-1s, and the general rule for rocket noise |
| Saturn V flight evaluation reports, Apollo 4 to Skylab, and the 1972 handbook [CR-61390](https://ntrs.nasa.gov/citations/19720023245) | thrust in flight, the heat gauges. The curves in `analysis/coldgauge/` were read off their charts by eye |
| [NIST data set 10.18434/mds2-2851](https://doi.org/10.18434/mds2-2851) and the conservation report in it | a recovered turbine wheel; its photograph is not copied |
| [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/fluid/), n-dodecane | stands in for hot kerosene. Not copied; `analysis/thermal/get_nist.sh` fetches it |
| NIST IR 6646 | density and conductivity of the kerosene |
| [heroicrelics.org](http://heroicrelics.org/info/f-1/) | photographs and drawings we measured, hole counts. A private site; its pictures belong to its author and the owners it names |
| [enginehistory.org](https://www.enginehistory.org/Rockets/RPE08.11/RPE08.12.shtml) | tube diameters, how valves and mounts are arranged |
| Photographs on Wikimedia Commons, named in [`cad2/LOOK.md`](cad2/LOOK.md) | what a real engine looks like. None is copied |

The engine you see in the pictures is our own model, in `renders/` and on the page. No photograph of a real engine is in this repository.
