# Paper outline

The plan for what the paper says, in what order and at what length. Numbers
quoted here are the ones on record today, to show what each section will hold;
M2.16 will change most of them.

**Nothing is drafted until the user gives the go-ahead.**

## What the paper is

- **Title:** *fms-climate: a small general circulation model for imagined
  planets*
- **Reader:** someone who knows roughly how climate works but is not a
  specialist. A software developer and a climate scientist should each get
  through it in about half an hour, without opening the equations.
- **Length:** about 9 pages: 3,800 words, 7 figures, 4 tables, about 25
  references.
- **The claim, in one sentence** (to be confirmed by M2.16): a four-layer model
  of the atmosphere and ocean, small enough to run nine model years in minutes
  on a laptop, reproduces the large-scale pattern of Earth's climate from a
  heightmap and a dozen planet parameters, and responds to rotation rate, tilt
  and CO₂ in the direction theory expects.
- **Not claimed:** no part of the model's physics is new. Every scheme is taken
  from published work and simplified. What the paper offers is the combination,
  what it costs, and an honest account of how well it does.
- **Model described:** the model at the close-out of M2.16, with M3's climate
  classification (M3.1 to M3.3) for the Köppen map.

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
| 4 | Telling a change from chance | ½ | Table 3 | method now, numbers after M2.16 |
| 5 | Earth | 2¼ | Table 4, Figures 3 to 5 | after M2.16; Figure 5 after M3.3 |
| 6 | Other planets | 1 | Figures 6 and 7 | text now, numbers after M2.16 |
| 7 | Limits and next steps | ¾ | | half now, half after M2.16 |
| | How it was made, thanks, code, references | ½ | | last |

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

### 4. Telling a change from chance

*Answers: when the model is changed and its climate shifts, is the shift real?*

- Why it is needed: weather is chaotic, so two runs of the same model that
  differ by a rounding error end with different weather, and one year's climate
  differs a little between them. A change to the model has to be judged against
  that difference.
- The method (15.11): ten runs of the unchanged Earth model at 450 km and eight
  at 220 km, identical except for a ten-thousandth of a ppm of CO₂, which is
  enough to send the weather down another path. Their spread in 42 global
  numbers and 91 patterns is the yardstick.
- What it showed: global temperature differs by 0.08 K between runs and the
  tropical overturning's strength by 8%; some things differ by chance alone,
  such as which of two northern jets is the stronger; five runs were too few to
  give a stable spread.
- The check on the method itself: a run with CO₂ doubled, which should stand
  out, does (21 of the 42 numbers, against 0 to 2 for one member against the
  others).
- How it was used: each trade of accuracy for speed (15.12 to 15.16) was
  accepted or rejected against it, with one example of each (a longer time
  step rejected, a looser solver tolerance accepted). It also gives the error
  band in §5.
- **Table 3:** for five or six quantities, the mean and spread between runs,
  and the change under doubled CO₂.

The method can be written now. The members are rerun at 16.9, so the numbers
come then.

### 5. Earth

*Answers: how close does it get on the one planet we can check?*

- Set-up: Earth's heightmap, orbit and CO₂; nine years from rest; the last
  year compared with ERA5 (temperature, wind), GPCP (rain), CERES (radiation,
  cloud) and NSIDC (sea ice).
- **Table 4, global means:** temperature, rain, absorbed sunlight, outgoing
  heat, clouds' effect on each, sea-ice area and ocean heat transport: the
  model, the observations and the model's own spread between runs.
- **Figure 3:** temperature, rain and radiation by latitude against
  observations, with the spread between runs (§4) as a band.
- **Figure 4:** maps of the temperature error and of rain beside the observed
  rain.
- **Figure 5:** the model's Köppen climate zones for Earth beside the observed
  map (Peel et al. 2007), with the share of land on which they agree. Needs
  M3.1 to M3.3. If they are not done when the paper is closed, the figure is
  left out and §7 says so.
- What it gets right, what it gets wrong, and the likely cause of each.
  Compensating errors are named.

This section is the heart of the paper and cannot be written yet. Its layout
follows the scorecard that 16.2 creates, and its numbers come from the final
runs of 16.9.

### 6. Other planets

*Answers: can it be trusted where there is nothing to compare with?*

- The argument: away from Earth there are no observations, so the test is
  whether changes go the way theory and other models say.
- An all-ocean planet; a planet with no tilt (no seasons, mirrored
  hemispheres).
- Days of 12 and 48 hours: the tropical overturning narrows and widens (its
  edge at 21°, 25° and 34°), the jets move with it, and the fast rotator gains
  a second belt of westerlies. Compared with Kaspi & Showman (2015).
- Doubled CO₂ (the control of §4, now read as an experiment): 2.9 K of warming
  at 450 km today, strongest at the poles, with the sea ice shrinking.
- **Figure 6:** winds and rain by latitude at the three rotation rates.
- **Figure 7:** warming by latitude under doubled CO₂.
- The limit of the claim: Earth-like air only. The radiation is fitted to
  Earth, so far from Earth it is extrapolation.

All of these runs exist at 450 km and are rerun at 16.9.

### 7. Limits and next steps

*Answers: what should a reader not trust, and what comes next?*

- Limits that follow from the design: four layers (no stratosphere), fitted
  radiation, cloud from humidity alone, an ocean with no density-driven
  overturning, ice that does not drift, cells of 160 to 450 km.
- The errors left after tuning, from §5.
- Next: rivers and lakes, vegetation, and the rest of M3.

### How it was made, thanks and code

- **How it was made:** a plain statement that the model's code, its
  documentation and the text of the paper were generated by Claude, Anthropic's
  AI model, working through Claude Code, and what the author did: set the
  goals, chose between the options at each step and reviewed the results. It
  appears as a note on the first page as well as here, so no reader can miss
  it. The wording is the user's to approve in the draft.
- **Thanks** to the professor and the friend, by name if they agree. The names
  come from the user.
- **Code:** the repository's address and licence.

## Left out on purpose

The software's architecture (fields, scheduler, restart files), the history of
the performance work, the roadmap's order of events, derivations, and the rest
of the `fms` family beyond one sentence.

## Order of work

1. Nothing until the user's go-ahead, which waits for the M2.16 run in
   progress to finish.
2. On the go-ahead: §1, §2 without the fitted list, §3, the method of §4, and
   Figure 1. The two short reruns for §3 start only when the machine is free.
3. When M2.16 closes: §5, the numbers of §4 and §6, the fitted list, §7 and
   the abstract. `EQUATIONS.tex` is brought up to date in the same pass, since
   the paper points to it and it still describes M2.11.7.
4. When M3.3 is done: Figure 5.
5. Figures come from one script that reads the runs' CSV output, so they can
   be redrawn whenever the model changes.

## Decided by the user (2026-11-22)

- The equations stay a separate companion document, not an appendix.
- A Köppen map of Earth goes in §5.
- The paper says that it and the model were generated by Claude.
- The title drops "tested on Earth".
- The yardstick is a small section of its own (§4), not a paragraph.

Still needed from the user: the names for the thanks, and approval of the
wording of the statement on how the paper was made.
