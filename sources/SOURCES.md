# Sources

Everything here is public. We keep downloaded files out of the repository and publish only numbers, short quotations and links.
"PDF p" means the page of the file, not the number printed on it. Status is what the hosting page says or, for NASA reports, the usual position of US government work; it is not legal advice.

Kinds: **published** (printed in a source), **measured** (we scaled it from a drawing or photograph), **computed** (arithmetic on the first two), **assumed** (our judgement).

## Engine manuals (Rocketdyne, for NASA)

| Document | What we took | Status |
|---|---|---|
| [R-3896-1, Engine Data](https://archive.org/details/r-3896-1-technical-manual-engine-data-f-1-rocket-engine-31-mar-1967), 31 Mar 1967, with Change 12, 12 May 1972 | Ratings, pressures, flows, envelope drawing, interface table, descriptions of every assembly, the order of events | No licence stated on the item |
| [R-3896-4, Illustrated Parts Breakdown](https://archive.org/details/r-3896-4-f-1-rocket-engine-illustrated-parts-breakdown-20-apr-72), 20 Apr 1972 | Every Rocketdyne part number in `parts.csv`, bolt counts. Covers engines F-2029 to F-2098 | No licence stated on the item |
| R-3896-3, Maintenance and Repair, [vol. I](https://archive.org/details/r-3896-3-vol-i-f-1-rocket-engine-maintenance-and-repair-vol-i-09-may-73) and [vol. II](https://archive.org/details/r-3896-3-vol-ii-f-1-rocket-engine-maintenance-and-repair-vol-ii-09-may-73), 9 May 1973 | Alloys (tubes, exhaust manifold, nozzle extension) and one duct weight | No licence stated on the item |
| [R-3896-9, Transportation](https://archive.org/details/r-3896-9-technical-manual-transportation-f-1-rocket-engine-02-04-1972), 4 Feb 1972 | Searched for weights; none used | No licence stated on the item |

The operating instructions manual (R-3896-11) was deliberately not opened.
The print of R-3896-4 is poor in places. Numbers were read by eye from the page image; 201580-3, 308977 and 457089 each have a digit that is hard to read.

## NASA reports and histories

We read the archive.org mirrors at `archive.org/details/NASA_NTRS_Archive_<number>`. US government reports, distributed by NASA for public use; contractor authors may differ.

| Document | NTRS number | What we took |
|---|---|---|
| SP-4206, Stages to Saturn (Bilstein) | [archive.org](https://archive.org/details/stagestosaturnte00bilsrich) | Tubes, layout, dates |
| SP-8087, Fluid-Cooled Combustion Chambers | 19730022965 | Tube wall 0.018 in |
| SP-8089, Injectors | 19760023196 | Doublet counts 714 and 702, copper ring thickness |
| SP-8107, Turbopump Systems | 19750012398 | Layout and reasons for one shaft |
| SP-8109, Centrifugal Flow Turbopumps | 19740020848 | Impeller blades and diameters, bearings |
| SP-8052, Inducers | 19710025474 | LOX impeller alloy (its ref. 57), inducer practice |
| SP-8110, Turbines | 19740026132 | Turbine size, blade counts and heights, alloys |
| SP-8120, Nozzles | 19770009165 | Tube splice, manifold vanes |
| Bearing and shaft monographs | 19710018535, 19740006328 | General practice only; F-1 alloys are not named |
| [Saturn chronology, MHR-5](https://www.nasa.gov/wp-content/uploads/static/history/MHR-5/part-8.htm) | also 19740004382 | First engine 31 Oct 1963; 11 engines to Boeing in January to June 1967; contract dates |
| MSFC histories, 1964 | 19660010357, 19660028727 | Second engine 1 Apr 1964, five more by December, contract for 76 engines |
| Biggs, F-1 oral history paper, and MSFC "Waking a Giant" slides | 20140011656 for the slides | Acceptance test lengths, engine weight |

## Museums and enthusiasts

| Site | What we took | Status |
|---|---|---|
| [heroicrelics.org](http://heroicrelics.org/info/f-1/) | Photographs measured for `geometry.csv`, orifice counts, order of chamber work | Private site, rights with its author and the credited owners. Images are linked, not copied |
| [enginehistory.org](https://www.enginehistory.org/Rockets/RPE08.11/RPE08.12.shtml) | Tube diameters, valve and mount descriptions | Copyright Aircraft Engine Historical Society |

## Where the sources disagree

| Subject | One says | Another says | What we use |
|---|---|---|---|
| Injector holes | SP-4206: 3,700 fuel and 2,600 oxygen | heroicrelics.org: 1,428 and 1,404 | 1,428 and 1,404. SP-8089 Table I independently lists 714 and 702 doublets, which is exactly that. The larger count may be an earlier injector |
| Turbopump weight | enginehistory.org: 2,500 lb | R-3896-1 p44: 3,150 lb | 3,150, the maker's table |
| Turbine power | R-3896-1: 53,146 hp | SP-4206: 55,000. SP-8110: 54,359 in Table I, "56,000-hp" and 60,000 design elsewhere | 53,146 with the manual's own temperatures and flows. Never mix sets |
| Turbine inlet | R-3896-1: 1,453 F, 945 psia | SP-8110: 1,550 F, 929 psia | As above |
| Turbine blades | enginehistory.org: 109 then 119 | SP-8110: 119 then 109 | SP-8110 |
| Turbine size | enginehistory.org: 33 and 35 in | SP-8110: 34.90 in pitch diameter, so about 37.4 and 39.1 in at the tips | SP-8110; the envelope drawing agrees |
| Turbine alloys | SP-8110 lists a 35 in Mark 10 (Rene 41) | and a 30 in Mark 10 (Hastelloy C, Inconel 718) | The 35 in: Table I calls that size the production one |
| Fuel impeller | R-3896-1 p120: 22.85 in | SP-8109: 23.4 in | 22.85 |
| Engine weight | R-3896-1: 18,619 lb | 18,616 (NASA slides), 18,500 (enginehistory.org) | 18,619 |
| Engine height | R-3896-1: 230 in, 19.2 ft | 18.5 and 18.4 ft; 16 ft by 12 ft (enginehistory.org) | 230 in, from the pump inlets. 16 ft may leave out the extension |
| Gimbal to throat | Our photographs: 58 +/- 3 in | General Configuration drawing: 57.90 in | 57.90 |
| Injector thickness | heroicrelics.org: 8 in | Our scaling: 4.2 in | Both: 8 in includes the baffles |
| Sea-level specific impulse | 265.3 s | 265.4 s | 265.3 |
| Injector-end pressure | R-3896-1: 1,125 psia | SP-8089: 1,128. SP-4206: 1,150 | 1,125 |
| Baffles | R-3896-1 p36 text: 12 radial and 2 circular | Lettered A to N (14 letters) | They agree: 14 pieces |
| Engines test-fired in stages | Biggs: 75 | enginehistory.org: 70 | Not used in any sum |
| Engines built | 98 production engines | 106 ordered (contract notices) | 98; the gap is not explained in what we read |

Two slips in SP-4206: the turbine's "410 000 watts (55 000 hp)" should be about 41 million watts, and "79 000 newtons per square centimeter (1150 psi)" should be about 790. We use the customary units.

## Weights

| Item | kg | Kind |
|---|---|---|
| Whole engine, dry | 8,445 | published, 18,619 lb |
| Turbopump assembly | 1,429 | published, 3,150 lb |
| Two LOX valves, two fuel valves | 234 | published, 168 and 90 lb each |
| Gas generator with its valve | 100 | published, "approximately 220 pounds" |
| Fuel duct No. 1 | 39 | published, "approximately 85 pounds" |
| Everything else | 6,644 | the difference; the CAD total must land here |

`parts.csv` says `computed-by-cad` where no single-part weight is printed. In that file, `kind` describes the **material**; anything guessed in the other columns carries the word "assumed" beside it.

## Looked for and not obtained

- Aldrich and Sanchini, "Saturn V Booster: The F-1 Engine" (Space Congress, 1965), commons.erau.edu. Could not be opened.
- Young, *The Saturn V F-1 Engine* (2009). In copyright and lending-restricted; not read.
- A Smithsonian object description gives Inconel X-750 for tubes, bands and manifold. We saw only a search extract. R-3896-3 confirms the tubes ("Inconel X").
- Named alloys for the shaft, bearings, inducers, jacket and valve bodies.
