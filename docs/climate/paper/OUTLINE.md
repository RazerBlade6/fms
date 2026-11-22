# Paper outline

For review before any drafting. This file plans what the paper says, in what
order and at what length. Numbers quoted here are the ones on record today, to
show what each section will hold; M2.16 will change most of them.

## What the paper is

- **Working title:** *fms-climate: a small general circulation model for
  imagined planets, tested on Earth*
- **Reader:** someone who knows roughly how climate works but is not a
  specialist. A software developer and a climate scientist should each get
  through it in about half an hour, without opening the equations.
- **Length:** about 8 pages: 3,500 words, 6 figures, 3 tables, about 25
  references.
- **The claim, in one sentence** (to be confirmed by M2.16): a four-layer model
  of the atmosphere and ocean, small enough to run nine model years in minutes
  on a laptop, reproduces the large-scale pattern of Earth's climate from a
  heightmap and a dozen planet parameters, and responds to rotation rate, tilt
  and CO₂ in the direction theory expects.
- **Not claimed:** no part of the model's physics is new. Every scheme is taken
  from published work and simplified. What the paper offers is the combination,
  what it costs, and an honest account of how well it does.
- **Model described:** the model at the close-out of M2.16, plus whatever of M3
  exists by then.

## How it is written

- Plain words first. A term such as "Hadley cell" or "σ layer" gets a clause of
  explanation where it first appears.
- At most three or four displayed equations. Each part of the model points to
  its section of `EQUATIONS.tex`, which stays a separate companion document.
- Every statement about quality carries a number, and every fitted number is
  called fitted.
- Errors are reported as plainly as successes, including where a right answer
  comes from two errors that cancel.

## Sections

| # | Section | Pages | Figures and tables | Can be written |
| --- | --- | --- | --- | --- |
| | Abstract | 150 words | | last |
| 1 | Introduction | ¾ | | now |
| 2 | The model | 2 | Table 1, Figure 1 | now, except what M2.16 tunes |
| 3 | Tests with known answers | 1 | Table 2, Figure 2 | now |
| 4 | Earth | 2 | Table 3, Figures 3 and 4 | after M2.16 |
| 5 | Other planets | 1 | Figures 5 and 6 | text now, numbers after M2.16 |
| 6 | Limits and next steps | ¾ | | half now, half after M2.16 |
| | Acknowledgements, code, references | ½ | | last |

### 1. Introduction

*Answers: what is this for, and why build it this way?*

- The problem: giving an invented world a believable climate. Rules of thumb
  (latitude bands, rain shadows) are tuned to Earth and say little about a
  planet with a different day, tilt or arrangement of continents.
- The approach: simulate the air and the sea and let the climate zones come
  out of it. What that needs to get right (where it is wet, dry, hot, cold and
  seasonal) and what it does not (forecasts of weather, projections of climate
  change).
- Where the model sits among existing simple models, in one paragraph: dry
  benchmark cores (Held & Suarez 1994), grey-radiation aquaplanets (Frierson
  2007), SPEEDY (Molteni 2003) and the Generic PCM's slab ocean (Bhatnagar et
  al. 2026). Possibly PlaSim/ExoPlaSim and Isca too; they are not yet in
  `REFERENCES.md`.
- What the rest of the paper contains.

### 2. The model

*Answers: what is inside, and what was left out?*

- **Table 1, the model at a glance:** one row per part (grid, winds,
  radiation, rain and convection, clouds, surface fluxes, land and snow, ocean,
  sea ice, orbit), with what it does and its main simplification. A specialist
  can place the model from this table alone.
- **Figure 1, a schematic:** the hexagonal grid on the globe, and one column
  of it: four layers of air, two sheets of cloud, the ocean, ice and land
  tiles, and the two ocean layers.
- Five short paragraphs, each saying what the part does, what it simplifies
  and why that is acceptable here:
  1. Grid and winds: hexagons on a sphere, the standard equations of
     large-scale flow, four layers with a thin bottom one.
  2. Radiation: a few broad bands instead of thousands of spectral lines,
     fitted to Earth's global mean.
  3. Water: evaporation, convection, rain and snow, and cloud cover diagnosed
     from humidity.
  4. Surface: land with one soil layer and a water bucket, snow, and the
     effect of hills the grid cannot see.
  5. Ocean and sea ice: two layers of water with wind-driven currents and
     gyres, and ice that grows and melts but does not drift.
- **Running it:** grid sizes (about 450, 220 and 160 km between cells), the
  time step, how a run is spun up from rest, and the cost (nine model years in
  about 7 minutes at 450 km and about half an hour at 220 km, to be measured
  again at the close-out). One sentence on the code: Rust, and results
  identical to the last bit on any number of threads.
- **What is fitted to Earth:** a short list of the numbers that were tuned
  and what each was tuned against. Written after M2.16.

### 3. Tests with known answers

*Answers: does the machinery solve its equations, before any comparison with
Earth?*

- **Table 2:** one row per test, with what it shows and the result.
  - Mass, energy and water are conserved.
  - Flow over a sphere in the standard shallow-water cases (Williamson et al.
    1992).
  - Mid-latitude storms grow at the rate theory gives (0.78 to 0.83 per day
    against an upper bound of 1.10).
  - The dry benchmark of Held & Suarez: jets and overturning against Walker &
    Schneider (2006).
  - No pattern locked to the grid (0.13 hPa of surface pressure against 4.1
    hPa of weather at 450 km; nothing above the noise at 220 km).
  - Single columns against two published cloud cases (BOMEX, DYCOMS).
  - Sea ice thickens as Stefan's law says.
- **Figure 2:** the dry benchmark's winds by latitude in each layer.
- Weak spots stated here: errors at the grid's 12 pentagons, and the shallow
  overturning that four layers give.

Most numbers are on record or held in the tests. The shallow-water error
figures and Figure 2 need short reruns.

### 4. Earth

*Answers: how close does it get on the one planet we can check?*

- Set-up: Earth's heightmap, orbit and CO₂; nine years from rest; the last
  year compared with ERA5 (temperature, wind), GPCP (rain), CERES (radiation,
  cloud) and NSIDC (sea ice).
- **Table 3, global means:** temperature, rain, absorbed sunlight, outgoing
  heat, clouds' effect on each, sea-ice area and ocean heat transport: the
  model, the observations and the model's own spread between runs.
- **Figure 3:** temperature, rain and radiation by latitude against
  observations, with the spread between runs as a band.
- **Figure 4:** maps of the temperature error and of rain beside the observed
  rain.
- How much is chance: one paragraph on the ten and eight near-identical runs
  (15.11) that give the band in Figure 3 and the rule for accepting a change
  to the model. This is ordinary ensemble practice, so it gets a paragraph, not
  a section.
- What it gets right, what it gets wrong, and the likely cause of each.
  Compensating errors are named.

This section is the heart of the paper and cannot be written yet. Its layout
follows the scorecard that 16.2 creates, and its numbers come from the final
runs of 16.9.

### 5. Other planets

*Answers: can it be trusted where there is nothing to compare with?*

- The argument: away from Earth there are no observations, so the test is
  whether changes go the way theory and other models say.
- An all-ocean planet; a planet with no tilt (no seasons, mirrored
  hemispheres).
- Days of 12 and 48 hours: the tropical overturning narrows and widens (its
  edge at 21°, 25° and 34°), the jets move with it, and the fast rotator gains
  a second belt of westerlies. Compared with Kaspi & Showman (2015).
- Doubled CO₂: 2.9 K of warming at 450 km today, strongest at the poles, with
  the sea ice shrinking.
- **Figure 5:** winds and rain by latitude at the three rotation rates.
- **Figure 6:** warming by latitude under doubled CO₂.
- The limit of the claim: Earth-like air only. The radiation is fitted to
  Earth, so far from Earth it is extrapolation.

All of these runs exist at 450 km and are rerun at 16.9.

### 6. Limits and next steps

*Answers: what should a reader not trust, and what comes next?*

- Limits that follow from the design: four layers (no stratosphere), fitted
  radiation, cloud from humidity alone, an ocean with no density-driven
  overturning, ice that does not drift, cells of 160 to 450 km.
- The errors left after tuning, from §4.
- Next: rivers and lakes, climate classification and vegetation (M3).

## Left out on purpose

The software's architecture (fields, scheduler, restart files), the history of
the performance work, the roadmap's order of events, derivations, and the rest
of the `fms` family beyond one sentence.

## Order of work

1. Now: §1, §2 without the fitted list, §3, and Figure 1. No model runs
   needed except two short ones for §3.
2. When M2.16 closes: §4, the numbers of §5, the fitted list, §6 and the
   abstract. `EQUATIONS.tex` is brought up to date in the same pass, since the
   paper points to it and it still describes M2.11.7.
3. Figures come from one script that reads the runs' CSV output, so they can
   be redrawn whenever the model changes.

## Decisions for you

1. **Equations as a separate companion**, not an appendix, to keep the paper at
   8 pages. Recommended.
2. **A Köppen map of Earth in §4** if M3.3 is done in time. It is the result a
   geographer will recognise fastest. Recommended, as a late addition.
3. **Acknowledgements:** whom to name, and whether to say how the code and the
   text were produced.
4. **The title.**
