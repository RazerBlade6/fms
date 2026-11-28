# What is wrong with Earth in the model

The working list of M2.16: every known fault of the model's Earth, ranked by what the maps
need (surface temperature, rain, seasons, ice, winds). One turn of the work takes the
highest fault with a traceable cause, changes one mechanism, tests it alone, and, if it is
adopted, reruns the chain (`scripts/earth_chain.py`). Details and numbers behind each
fault are in [OBSERVATIONS.md](OBSERVATIONS.md) under the entries cited; the scorecard is
[EARTH.md](EARTH.md).

**State**

- **The model:** the working set of 2026-11-28, the model's default since that day (the
  user's decision; O-89), on six layers and 10,242 cells. It is the evening set of
  2026-11-24 (O-80, O-81) with the snow on sea ice at 0.80 (O-84), the surface air's
  humidity along the in-layer profile (O-86), the gust split by surface (4.0 m/s over the
  sea, 1.3 over land), the second night chain's thresholds and closures and the top
  layer's constant at 0.926 (O-88).
- **Files:** `reference/earth/anchored.params` and `reference/earth/working.params` hold
  the default's values; `reference/earth/pinned-2026-11-28.params` is the same set, the
  fallback for 2026-12-01. The defaults before are `anchored.params` at commit c276b7e;
  the oldest are `reference/earth/before-m2.16.params`.
- **The user's decisions of 2026-11-24:** the layers, the humidity mend, keeping
  `surface_layer.top_profile`, the shortwave's switch, and making the set the default.
- **Dates (the user, 2026-11-25):** the tuning pass ends on 2026-12-02; the exit rule
  stands provisionally.
- **The user's decisions of 2026-11-26:** snow on sea ice at 0.80 becomes the default
  with the closures kept as they are (the chain's refit is not taken; O-84), and the exit
  rule judges the Arctic's months on the mean of years 5 to 9. The default is switched in
  the code (2026-11-26): it reproduces the test runs byte for byte, and one slow test's
  window was widened by a month (the rain belt's extreme moves with the weather there).
- **The working set (the user's decision of 2026-11-27):** the default with
  `surface_layer.air_humidity_profile` on and the test chain's thresholds and closures
  (O-86; `reference/earth/working.params`). The switch is in the code, off by default; the
  default changes after the next turn, with one re-baseline of the tests.
- **The figures under "Now"** in faults 3, 8, 9, 12, 15 and 16 below are still those of
  the default before 2026-11-28. The new default's are the ones under "Tested" marked
  "the gust split by surface" (2026-11-28, O-88).
- **References (the user, 2026-11-27):** the all-sky downward longwave keeps its aim of
  341.5 W/m² (Wild et al. 2015, from stations; CERES computes 346.4); CERES EBAF-Surface
  replaces NCEP for the Arctic's surface radiation. The clear-sky figure (311.0, NCEP's;
  CERES 318.2) is not yet decided.
- **Exit rule (the user, 2026-11-27):** the globe is judged north of 50° S.
- **Night of 2026-11-27 to 28 (O-88):** unattended, on the user's word. Tests only:
  nothing is adopted and no default changes.
  - Three test chains and four test parameters, each on its own unmerged branch.
  - The working set with the gust split by surface (`surface_layer.calm` 4.0 over the
    sea, `surface_layer.calm_over_land` 1.3; branch `sea-gust`; the set is
    `output/m2.16.5/night/chain-split/after-closures.params`) meets every count of the
    exit rule's coupled half, in two runs. With the sea prescribed it is out on the
    all-sky downward longwave (346.7 against 341.5 ± 2) and the top layer.
  - One gust everywhere and the land's surface resistance do not pass (faults 15, 19).
  - What I decided alone is in the night's log below.
- **The user's decisions of 2026-11-28 (morning), on the night's result:**
  - The gust's split joins the working set: `surface_layer.calm_over_land` is merged (off
    by default), and `reference/earth/working.params` is now the humidity switch's set
    with 4.0 m/s over the sea, 1.3 over land, the middle threshold at 0.73 and the top
    layer's constant at 0.926.
  - The all-sky downward longwave keeps its aim of 341.5 W/m²: "we still have some time
    to experiment. Pin this version though; if we aren't able to get it by december 1st
    we take this one." The pin is `reference/earth/pinned-2026-11-28.params` with the
    code at the tag `m2.16-pin-2026-11-28`.
  - The defaults switch to the working set, with the tests' re-baseline and the four
    aquaplanets at 10,242 cells. Done the same day (O-89): the switched model reproduces
    the working set's runs byte for byte; six tests failed on it and were decided one by
    one (mine; O-89, section 3).
  - Next target: the sunlight over land (fault 19). Found the same day: the excess is not
    land's, it is the flat top (fault 14) seen at the ground, and its mend, the sun's
    angle, still freezes the coupled north. Where to aim instead is the user's to decide.
- **Figures:** the chain's three members at 2,562 cells with the sea prescribed, unless
  marked 10,242 (one year), six members (the forcing and feedback) or coupled (year 9 at
  10,242 cells). The evening chain is O-80.
- **Numbers:** the faults keep their numbers of 2026-11-23, which the overnight log and
  the other documents use as "row N" (the list was a table until 2026-11-24). Faults 14 to
  20 are newer; fault 18 is of another planet, found by the exit rule's rechecks; faults
  19 and 20 were found on 2026-11-28. The
  order of the next turns is after the list.

## Open

Each fault is a short list: where the model stands now against the observed, the earlier
figures, the cause or suspect, what was tested, its state, and the entries of
OBSERVATIONS.md behind it. A figure given as a difference (+1.7 K) is the model less the
observed.

### At a glance

- **1. Southern Ocean too warm, no ice there.** Not started; the exit rule accepts it as
  a limit (it goes to the ocean's stage).
- **2. Polar winter too cold.** Eased coupled: no longer too cold in early winter (the
  warm autumn is fault 6); with the sea prescribed still to be re-measured.
- **3. Too much rain.** Open. A cause is found and tested (O-86): with the surface air's
  humidity taken along the in-layer profile rain is 2.98 mm/day (it is 3.34; observed 2.7
  to 2.8). Not adopted yet.
  With the gust split by surface on top (a test, O-88) it is back at 3.19, the
  sea's evaporation being the excess; the land's surface resistance takes 0.1 off.
- **4. Hadley cells weak and narrow.** The edges are nearer; the strength is not
  investigated, and the exit rule accepts it as a limit.
- **5. Northern jet too far north, southern too fast.** The speeds are mended; the
  northern jet is still 7° to 8° too far north, and the aquaplanets' jets sit at 43° to
  47° (O-82).
- **6. Arctic ice melts out in summer.** The snow on sea ice was too dark. At 0.80 (it
  is 0.65; the value CERES gives) the coupled ice keeps about 3 M km² in summer and the
  warm autumn is gone, but land is 1.8 to 1.9 K too cold. Adopted by the user on
  2026-11-26 with the closures kept; the chain found nothing to refit (O-84). Bare ice
  at 0.55 (a test) brings the summer ice to 4.7 M km² and makes the winter colder (O-86).
- **7. Land's pattern.** The best so far.
  Coupled, the gust's split (a test, O-88) brings the map's error to 4.07 K.
- **8. Surface gives too little sensible heat.** A cause is found and tested (O-86): the
  surface air took the bottom layer's mean humidity, so evaporation saw air that was too
  dry. With the switch sensible heat is 18 W/m² (it is 9; observed 20.7). Not adopted yet.
  Over land the split between latent and sensible heat is still wrong (59 and 17.5 W/m²
  against 38 and 32); `land.surface_resistance` at 70 s/m (a test, O-88) mends half.
- **9. Layers 2 to 4 too warm, and the clear sky loses 4 W/m² too much.** The top fault.
  With the humidity switch and its refit (a test, O-86) the clear-sky outgoing longwave
  is on its aim and layers 2 to 4 are within 1.5 K, but the lower troposphere is 1.3 K
  too cold and the net 1.2 W/m² over its aim.
  The gust split by surface (a test, O-88) halves the cold of the lower troposphere and
  puts the net at +0.5 W/m²; layer 4 is then 2.6 K too warm, poleward of 30° most.
- **10. Top layer's shape.** A limit, accepted.
- **11. Feedback to warming.** Near its aim.
- **12. Too little cloud cover.** A limit, accepted; the longwave cloud effect is now 0.5
  outside its tolerance. With the humidity switch's refit (a test, O-86) the cover is
  0.62 with both cloud effects inside their tolerances.
  From 30° to 60° the cloud's shortwave effect is 5 to 8 W/m² too weak, over the
  tropical sea 12 too strong (fault 19; O-89).
- **13. Hot columns lose too much heat.** Watching; the exit rule accepts it as a limit.
- **14. Too little heat carried poleward; the top too flat.** Open; the two radiation
  mechanisms wait for it.
- **15. Coupled planet too cold outside the south.** Back with the brighter snow: land
  −1.8 to −1.9 K, the tropical ocean −1.4 to −1.75 K (O-84). With the humidity switch (a
  test, O-86) both are within 0.5 K and the globe is +1.9 K, the Southern Ocean showing.
  With the gust split by surface as well (a test, O-88) every count of the exit rule's
  coupled half is in: north of 50° S −0.26 K, land −0.51, the tropical ocean −0.70.
- **16. Upper troposphere too dry; its reference had a hole.** The hole is mended; layers
  2 and 3 are still dry, and the thresholds' fit still runs to its bottom bound. With the
  humidity switch (a test, O-86) the bottom bound no longer matters and the top threshold
  runs to its upper bound instead.
- **17. Longwave cooling falls in the wrong layers.** Open; mending it needs a new
  mechanism (`radiation.water_rotation` is built and off).
- **18. A planet with a 12-hour day freezes its poles.** New with these defaults; listed
  as a known fault (the user's decision, 2026-11-25), not investigated.
- **19. Beyond 30° the surface absorbs too much sunlight, the tropical sea too little.**
  Corrected on 2026-11-28: not land's alone and smaller over land than I first read. It
  is fault 14's flat top seen at the ground. `radiation.sun_angle` mends it and freezes
  the coupled north, as on 2026-11-23.
- **20. Deserts too wet, forests too bright: one albedo for all land.** New (O-88). The
  dry-soil test showed the lever and the wrong carrier; vegetation's albedo is M3's.

### 1. Southern Ocean too warm, no ice there

- **Now (coupled):** 281.9 K against 274.9 K observed; ice 0.3 M km² against 8.9.
- **Before:** 280.8 K and 0.7 M km².
- **Cause:**
  - The ocean's transports.
  - At 50° to 70° S the planet takes in 30 to 37 W/m² too much at the top, from too
    little cloud (O-70, O-71).
  - Sun angle alone took 2 K off.
- **State:** not started. `radiation.sun_angle` and `moisture.clouds.inversion_cover` are
  built and off.
- **Entries:** O-47, O-70.

### 2. Polar winter too cold

- **Now (Arctic winter, coupled):** December +7.6 K, January +3.1, February −1.5, March
  −1.3; winter ice 14.4 M km² against 13.3 observed.
- **Before:** −3.1 to −5.4 K on the afternoon set, −10.3 before; ice 16.7, and 17.8
  before.
- **Not re-measured on this set:** the figure with the sea prescribed.
- **Cause:**
  - About half was the bottom layer's top, mended (O-72).
  - The rest, and most of the coupled error: too little heat and moisture arrives (fault
    14). Coupled, the bottom layer there holds 0.41 of NCEP's humidity.
  - In a one-year test the rotation band's strength (O-79, not adopted) takes
    Antarctica's annual cold bias from −2.4 to +0.1 K with the sea prescribed.
- **State:**
  - Coupled, eased on the thin-top set (O-77).
  - With the evening set, coupled, it is no longer too cold in early winter; the warm
    autumn is fault 6 (O-80).
  - The prescribed-sea figure is still to be re-measured.
  - With the snow at 0.80 the coupled Arctic is 2.9 to 4.5 K colder than ERA5 in its
    worst winter month (O-84). The reference is soft there: ERA5's ice surface is 5 to
    10 K too warm in clear, cold winter conditions (Batrak & Müller 2019; O-85).
- **Entries:** O-69, O-72, O-77, O-80, O-84, O-85.

### 3. Too much rain, most of all at 20° to 30°

- **Now:** 3.35 mm/day against 2.69 observed; at 20° to 30°, 2.71 against 1.91.
- **Before:** 3.36 and 2.72 on the afternoon set; 3.27 and 2.78 before.
- **By land and sea (O-85, against Rodell et al. 2015):**
  - Land: rain 2.64 mm/day against 2.17; evaporation 2.23 against 1.32; 0.42 left to run
    off against 0.9. Land returns 84% of its rain where 61% is observed.
  - Sea: rain 3.63 against 2.9 to 3.0; evaporation 3.76 against 3.1 to 3.4.
- **Cause:** evaporation still takes too much of the surface's heat (fault 8); the Hadley
  cells (fault 4).
- **Tested (2026-11-26, O-86):**
  - `surface_layer.air_humidity_profile` with its refit: rain 2.98 mm/day, the sea's rain
    and evaporation inside the observed ranges (3.13 and 3.31 mm/day), rain on the equator
    4.75 against 4.54, at 20° to 30° 2.54 against 1.91.
  - `land.critical_wetness` at 1.0, 1.5 and 3.0: the share of land rain evaporated goes
    0.84, 0.82, 0.79 against 0.61, and what the land keeps stays 0.43 to 0.49 mm/day
    against 0.9. The soil is not the lever: the land imports half the observed water.
- **Tested (2026-11-28, O-88; 10,242 cells, each with the working set):**
  - The gust split by surface (4.0 m/s over the sea, 1.3 over land): rain 3.19 mm/day
    (2.98 on the working set). The sea evaporates 3.62 mm/day (3.08 to 3.37 observed).
  - With `land.surface_resistance` at 70 s/m as well: rain 3.10; land's rain 2.45
    (2.17) and its evaporation 1.82 (1.32); what the land keeps 0.64 (0.9).
  - `surface_layer.wetness_on_saturation`: a small step (land evaporation 2.10 to 2.00).
- **State:** rain slightly worse on the thin-top set. The humidity switch is not adopted.
- **Entries:** O-24, O-22, O-80, O-85, O-86.

### 4. Hadley cells weak and narrow

- **Now, strength:** 64 and 43 against 84 and 75 observed (read at σ 0.4); 59 and 41 at
  10,242 cells; 39 and 45 coupled.
- **Now, edges:** 26.3° S and 29.0° N against 31.7° and 32.5° observed; 28.2° and 28.9°
  at 10,242 cells.
- **Before:** strength 59 and 40, and 53 and 37 before that; coupled 28 and 48; edges
  29.6° and 30.2°.
- **Cause:**
  - The width: in part fault 9's cause (with O-73's switch the edges reach 28.5° and
    31°).
  - The strength: not investigated.
- **State:** edges nearer on the thin-top set (they were 25° to 28°); the northern cell
  weaker (it was 48).
- **Entries:** O-50, O-73.

### 5. Northern jet too far north, southern too fast

- **Now, latitude:** 44° N (45° at 10,242 cells) against 37° observed. The northern jet
  is still 7° to 8° too far north (it was 17°).
- **Now, speed:** 28 m/s against 28 m/s observed (it was 30, and 39 before the thin-top
  layers). With `radiation.shortwave_pressure_path` in the working set (O-78, O-80) both
  speeds are on the observed: 28.1 and 24.5 m/s (28.8 and 24.9 at 10,242 cells).
- **Coupled:** the jets are 23.3 and 22.6 m/s, and the southern one is 11° too far north.
- **On the aquaplanets (O-82):**
  - The upper wind is a broad plateau from about 37° to 50°, with its maximum at 43° to
    47° on the reference planet (32° on the old defaults).
  - With fixed sea temperatures the new atmosphere's jets are at 37° to 38° and 35 to 37
    m/s, where the old model's were at 31° and 61 m/s: the fault is the atmosphere's own
    (my reading).
- **Cause:**
  - The latitude: fault 9's cause (10° of the 15° go with O-73's switch).
  - The speed: the top layer's shape (fault 10); a thin top layer gives 28.5 m/s (O-62).
- **State:**
  - The speed is mended by the thin-top layers (the user's choice, 2026-11-24).
  - The northern jet's latitude does not move with the shortwave's switch.
  - Found (2026-11-28, O-89; the defaults of that day, the sea fixed, an aquaplanet): the
    upper jet no longer moves with the day's length: 34.8° and −33.7° at 24 hours, 33.0°
    and −34.0° at 12 (on the defaults before: 37.2° and 38.5° to 31.0° and 30.6°). The
    surface westerlies still move, by 1.8° and 2.8°, and the slow test reads them now.
- **Entries:** O-42, O-73, O-62, O-78, O-80, O-82, O-89.

### 6. Arctic ice melts out in summer

- **Now (coupled, the defaults):** 0.0 M km² at its least against 4.3 observed (0.1 at
  2,562 cells). The Arctic is +9.0 K in November and +7.6 in December.
- **Before:** 2.7 on a planet 1.2 K too cold, and 0.7 before that.
- **Cause (the heat budget of 2026-11-25 over the cap north of 70°, with the ice held at
  the observed, so not the melt's own feedback):**
  - The snow is too dark, on the ice and on the land. Clear-sky albedo from space is 0.48
    against CERES's 0.57 in month 1 (20 March to 20 April) and 0.35 against 0.47 in month
    3; 35 to 55 W/m² too much clear-sky sunlight is absorbed in months 2 to 4. Snow has
    albedo 0.65 on sea ice and on land (the sea-ice scheme's default, not fitted here).
  - Cloud traps too much longwave all year. The longwave cloud effect is 33 to 44 W/m²
    against CERES's 8 to 17, and the cap emits 17 to 32 W/m² too little. The model's cloud
    there is more high than low (0.42 against 0.33).
  - Warm air over the ice in winter: 13 to 18 W/m² of heat goes down onto the surface,
    where NCEP has 0 to 2.
  - Against them: the atmosphere brings in 1.10 to 1.27 PW across 70° N against about
    1.5 observed (Serreze et al. 2007: 100 to 103 W/m²; the 1.67 I gave first was my own
    residual; O-85). That is 15% to 27% short (fault 14).
  - Checked against papers (O-85): the cloud's excess is at the top (the active sensors
    give 19 W/m² for the year over the Arctic Ocean, CERES 13). At the surface the model's
    cloud adds about what is measured (29 to 46 against 42 and 38); NCEP, used first, has
    too little cloud.
  - The winter side is fault 2.
- **What the coupled ice does:** it starts from nothing each November, is 1.5 m thick at
  winter's end under 37 kg/m² of snow (94 with the sea prescribed), and is gone by month 5
  (22 July to 21 August). The open water then delays the freeze, which is the warm autumn.
- **Tested (2026-11-25): the snow on sea ice brighter** (`ocean.ice.snow_albedo`, 0.65 by
  default; a test, one parameter):
  - The anchor is CERES's clear-sky albedo over pure sea ice (84.4° to 90° N), with the
    sea and its ice prescribed. At 0.80 the model meets it for the three months from late
    March: 0.632, 0.564, 0.538 against 0.620, 0.572, 0.539 at 10,242 cells (0.524, 0.463,
    0.403 at 0.65).
  - Coupled at 10,242 cells, year 9, at 0.80:
    - The least ice is 2.7 M km² (it was 0.0; observed 4.3).
    - The most ice is 15.7 M km² (it was 14.4; observed 13.3).
    - The worst Arctic month is −3.6 K (it was +9.0); the Arctic Ocean is −1.8 K over the
      year (it was +2.8).
    - The ice is settled: 1.63 to 1.69 m thick at winter's end since year 4.
  - The cost: the globe is −0.44 K (it was +0.09), land −1.94 K (−1.38) and the tropical
    ocean −1.75 K (−1.28), both outside 1.5 K; the land map's error is 4.64 K (4.52).
  - At 2,562 cells the same value goes too far (least ice 4.7, worst month −6.9 K, the
    ice still growing at year 9); 10,242 cells has the final say.
  - Months 4 to 6 (late June to late September) stay 0.06 to 0.09 too dark over pure ice
    (`ocean.ice.albedo_limit`, not touched).
  - The papers bound that (O-85): the model's bare ice is 0.48 and has no ponds. Measured
    bare ice is 0.55 (first-year) to 0.65 (multiyear), but with ponds the area average is
    0.4 to 0.5 by August. CERES near the pole asks for 0.55 to 0.6, the top of the range.
  - The snow's 0.80 is inside the measured range (cold 0.8 to 0.9, melting 0.7 to 0.75).
  - Snow on the ice at winter's end: 108 to 114 kg/m² with the ice prescribed, against 110
    measured (Warren et al. 1999); 70 to 79 coupled.
- **The chain with 0.80 (night of 2026-11-26; O-84):**
  - It found nothing to refit. Only the anvils' strength moved
    (`moisture.clouds.convective`, 0.0775 to 0.0596), and that is the one direction the
    fit's targets cannot see.
  - On independent members the refit is no better at its own targets: cost 11.06 ± 0.59
    against 11.33 ± 0.24 with the closures kept (the defaults: 11.00 ± 0.26).
  - The refit takes the forcing of doubled CO₂ out of tolerance: 4.13 ± 0.02 W/m² against
    3.88 ± 0.10 with the closures kept (aim 3.9 ± 0.15).
  - Coupled at 10,242 cells, year 9, the closures kept (two realisations) and refitted:
    - Land: −1.94 and −1.77 K; refitted −1.39 (bound 1.5).
    - The tropical ocean: −1.75 and −1.40 K; refitted −1.28 (bound 1.5).
    - The globe: −0.44 and −0.32 K; refitted −0.04.
    - The land map's error: 4.64 and 4.86 K; refitted 4.56 (bound 4.5; the defaults 4.52).
  - The Arctic is the same in both sets over years 5 to 9: least ice 2.9 to 3.3 M km²
    (observed 4.3), most 15.5 to 15.7 (observed 13.3), worst month of the five-year mean
    −2.9 to −4.5 K (it was +9.1).
  - One year is a noisy judge of the Arctic: its worst month in a single settled year is
    2.4 to 7.6 K off, and two runs of the same set differ by 3 K in it.
- **State:**
  - 0.80 is adopted with the closures kept (the user, 2026-11-26: "Keep snow alone"). The
    refit is not taken: it has no observation behind it and costs the forcing.
  - The default is switched in the code (2026-11-26).
  - Rechecked on it: the forcing of doubled CO₂ at 10,242 cells is 3.85 W/m² (aim 3.9 ±
    0.15); the coupled warming for doubled CO₂ is 3.13 K at 2,562 cells and 3.5 to 3.6 K
    at 10,242 (it was 3.11 K), inside 2 to 4.5 K. The two aquaplanets that carry sea ice
    are still to be rerun at 10,242 cells.
  - With the closures kept, the cold of land is fault 9 showing: the net at the top is
    −1.8 W/m² with the sea prescribed, where the aim is +1.0, and the dark snow was hiding
    part of it.
  - Winter ice is too extensive with 0.80 (15.4 to 16.5 M km² against 13.3).
  - Tested (2026-11-26, O-86): bare ice at 0.55, the top of the measured range
    (`ocean.ice.albedo_limit` 0.653, 0.355), coupled at 10,242 cells. Over years 5 to 9
    the least ice is 4.7 M km² (2.9 and 3.3 on the default; observed 4.3), the most 16.3
    (15.7; observed 13.3), and the worst winter month −5.1 K against ERA5 (−2.9 and
    −3.6). The globe does not move. Not adopted.
  - With the humidity switch (a test) the planet is warmer and the summer ice is gone
    again (0.4 M km²), so the bare ice is to be decided after that switch (my reading).
  - Next candidates (mine): the coupled snow's amount and its early melt; the land's snow
    (`land.snow_albedo`, 0.65; Manabe's bucket model had 0.70); then the high cloud
    sheet.
- **Entries:** O-36, O-38, O-80, O-83, O-84, O-85, O-86.

### 7. Land's pattern

- **Now:** land's mean 282.8 K (282.4 at 10,242 cells) against 282.4 observed. The map's
  RMSE is 2.9 K at 10,242 cells and 4.5 coupled, against 0.
- **Before:** 3.7 at 10,242 cells; coupled 5.1 on the afternoon set and 4.7 before.
- **Where (10,242 cells):** Siberia +1.4 K, Antarctica −0.8, India −1.6, the Sahel −2.7,
  Tibet −2.7 (+5.1 at 2,562 cells). They were +0.1, −1.9, −2.1, −2.4.
- **Cause:** the coupled map was worse because the coupled planet was colder (fault 15).
- **Tested (2026-11-28, O-88):** on the working set the map's error is 3.08 K at 10,242
  cells and 4.44 coupled; with the gust split by surface 2.81 and 4.07; with the land's
  resistance as well 3.00 and 4.03, land 0.75 K too warm with the sea prescribed.
- **State:** with the sea prescribed the pattern is the best so far; coupled it is the
  best of the three sets (O-80).
- **Entries:** O-61, O-72, O-73, O-80, O-88.

### 8. Surface gives too little sensible heat

- **Now:** sensible heat 8.8 W/m² (6.4 at 10,242 cells) against 20.7 observed; latent
  heat 96.3 against 82.
- **Before:** 13.1 and 11.0 on the afternoon set; 15.6 before.
- **Cause:**
  - O-72 gave 18.2 before the refit; the refit of thresholds and closures took most of
    it back, and why is not traced.
  - With the shortwave's switch the two lowest layers absorb 6.1 W/m² more sunlight; the
    bottom layer is 0.6 K warmer and takes less from the surface (O-80).
- **By land and sea (O-85, against Wild et al. 2015):**
  - Land: latent heat 64 W/m² against 38 ± 3; sensible heat 13 against 32 (25 to 36).
  - Sea: latent heat 109 against 100; sensible heat 7 against 16.
- **Suspects (mine, 2026-11-26; O-85):**
  - The surface air's humidity is taken as the bottom layer's mean, while its temperature
    is brought down along a lapse rate. Over the warm sea the surface air sits at 87% to
    90% relative humidity against 79% observed (Dai 2006).
  - Land evaporates 84% of its rain against 61% observed: the soil bucket (Manabe's 15 cm
    and 0.75) has no resistance from plants or dry soil.
- **Tested (2026-11-26, O-86):**
  - The first suspect holds. `surface_layer.air_humidity_profile` gives the surface air
    the bottom layer's relative humidity at the surface's temperature and pressure, with
    no chosen number. With it and its refit: sea sensible heat 17 W/m² and latent 96
    (observed 16 and 100); land sensible 21 and latent 61 (32 and 38); global 18 and 86
    (20.7 and 82).
  - The second does not: the soil's parameter barely moves the land's share (fault 3).
- **Tested (2026-11-28, O-88; 10,242 cells):**
  - The land's net radiation is near CERES's (91 against 85 W/m² on snow-free land); its
    split is the fault. A bucket has no resistance to evaporation.
  - `land.surface_resistance` at 70 s/m (FAO-56's reference grass), with the gust's
    split: land sensible heat 18.6 to 25.5 W/m² (32) and latent 62.2 to 52.6 (38); global
    sensible 15.3 to 17.5 (20.7). Land warms 0.75 K, out of its tolerance (fault 19).
  - The gust's split alone lowers global sensible heat (16.3 to 15.3): over the sea the
    air is nearer the water's temperature.
- **State:** the switch is built and off by default; adopting it is the user's decision.
- **Entries:** O-61, O-72, O-80, O-85, O-86, O-88.

### 9. Layers 2 to 4 too warm (layer 4 most), and the clear sky loses 4 W/m² too much

- **Now:**
  - Layers 2, 3 and 4: +1.7, +1.2 and +3.5 K, against 0.
  - Clear-sky outgoing longwave: 270.2 W/m² against 266.0 observed.
  - Net at the top: −1.47 W/m² (−1.30 at 10,242 cells) against +1.0.
- **Before:**
  - On the afternoon set: +6.2, +2.4, +3.8 K; 269.5; −3.35.
  - On the old layers: +2.6, +1.4, +1.1 K; 268.0; −1.5.
- **Where the loss is:**
  - On the evening set the state accounts for 4.6 W/m² of clear-sky outgoing longwave:
    layer 4's warmth 1.9, layer 3's dryness 1.5, layer 2's dryness 0.8, layer 5's warmth
    0.5.
  - The net's gain of 1.9 W/m² is the longwave cloud effect's (27.5 against 25.5 ± 1.5),
    through the thresholds' refit, not the clear sky's (O-80).
  - On the afternoon set the whole 3.5 W/m² of clear-sky excess was the state's: layer
    4's warmth 2.0, layer 3's dryness 1.0, layer 2's warmth 0.7, layer 3's warmth 0.4
    (O-77).
- **What is known of the layers:**
  - Layer 2 gets no longwave cooling (fault 17). In the runs it took in 4.4 W/m² of
    sunlight and lost 2.1 by longwave on the afternoon set, and takes in 2.3 and loses
    0.8 on the evening set.
  - Layer 4 is too warm at every latitude although the radiation cools it more than line
    by line does. Its heating by condensation and convection, or the flow, is not traced.
  - Layer 4 does not answer to its own radiative heating either: 5.1 W/m² less longwave
    cooling moves it 0.15 K (O-79). Something adjusts to hold it, and its warmth is still
    without a cause.
  - The surface gave the air 6 W/m² too much latent and sensible heat on the afternoon
    set and gives it 2.4 too much on the evening set (105.1 against the published 102.7).
- **Tested (2026-11-24, O-77):**
  - None of twelve convection, condensation, re-evaporation and surface-exchange
    constants moves layers 3 and 4 by more than 0.5 K.
  - The spacing of the layers alone gives 0.5 K of layer 4's warmth.
  - Pressure-weighting the shortwave's water path cools layers 2, 3 and 4 by 4.9, 1.5
    and 0.7 K, but leaves the clear-sky outgoing longwave higher after the thresholds
    are refitted: about 1.2 W/m² in the test, 0.7 in the evening chain (O-78, O-80).
  - The anchor's averaging term is 2.6, not 2.1, worth 0.5 W/m² at the next anchor.
  - O-73's switch is not usable on these layers: it blows up (O-62).
- **State:**
  - The top fault; located in the state.
  - Mended by the switch, now in the working set: layer 2's warmth and most of layer 3's
    (O-78, O-80).
  - Not mended: half of the loss is hidden by cloud (the longwave cloud effect is 0.5
    out of tolerance).
  - Still without a cause: layer 4's warmth and the dryness of layers 2 and 3.
  - Suspects left: where the longwave's cooling falls (fault 17) and the moist surface
    air of the tropics.
- **Tested (2026-11-26, O-86): the moist surface air was a cause.** With
  `surface_layer.air_humidity_profile` and its refit (three members; 10,242 cells):
  - Clear-sky outgoing longwave: 266.0 W/m², on its aim; 264.6, now 0.4 under.
  - Layers 2, 3 and 4: +0.2, −0.8 and +1.5 K against NCEP (they were +1.6, +1.0, +3.5).
  - Net at the top: +2.19 and +2.36 W/m², inside 1.0 ± 1.5 but 1.2 to 1.4 over the aim.
  - The cost: layers 5 and 6 are 1.2 and 1.3 K too cold, and the clear sky sends 11 W/m²
    too little longwave down (300 against 311), with low cloud covering for it.
  - Not adopted; the user's decision.
- **Tested (2026-11-28, O-88): the wind the surface exchange sees was too weak over the
  sea.** With the gust split by surface (4.0 m/s over the sea, 1.3 over land; ERA5's two
  gaps, O-87) on the working set, the middle threshold at 0.73, closures kept (10,242
  cells):
  - Layers 5 and 6: −0.35 and −0.7 K (they were −1.35 and −1.3).
  - Net at the top +0.54 W/m² and clear-sky outgoing longwave 266.0, both in.
  - Clear-sky downward longwave 305.9 W/m² (300.7); all-sky 346.7, over its aim of 341.5
    and on CERES's 346.4.
  - The cost: layer 4 is 2.6 K too warm (1.4), layer 2 1.2 K. On the working set layer
    4's warmth is 2.3 to 3.7 K poleward of 30° and under 0.5 K between 30° S and 30° N.
  - One gust of 4 m/s everywhere takes the net to −1.9 and the coupled planet 1.7 K too
    cold. Neither of the chain's fits holds the net; it has to be watched at each stop.
  - Not adopted; the user's decision.
- **Entries:** O-77, O-78, O-79, O-80, O-73, O-68, O-63, O-86, O-87, O-88.

### 10. Top layer's shape

- **Now (the layer above σ 0.125):** tropics +5.5 to +7.4 K, polar caps −14.2 to −15.9
  K, against 0.
- **Cause:** one layer above σ 0.125 (0.25 on the old layers) without the stratosphere's
  circulation. With O-73's switch the caps are colder still and the jets faster.
- **State:** a limit, accepted. The thin top layer changed its depth, not its shape.
- **Entries:** O-60, O-73.

### 11. Feedback to warming

- **Now:** 1.78 ± 0.02 W/m² per K over six members (1.62 at 10,242 cells) against 1.7
  observed. Coupled, 2.89 K per CO₂ doubling after nine years.
- **Before:** 1.79; 1.65; 3.05.
- **Cause:** the shortwave cloud term changed with O-72.
- **State:** near its aim since O-72; no longer a limit to accept.
- **Entries:** O-25, O-72, O-80.

### 12. Too little cloud cover

- **Now:** 0.526 against 0.674 observed (it was 0.567).
- **Cause:** two sheets cannot give both the cover and the longwave the clouds send down;
  the longwave was chosen.
- **State:**
  - A limit; the trade was accepted on 2026-11-23.
  - The cover is 0.07 outside its band.
  - The longwave cloud effect is now 0.5 outside its tolerance (27.5 against 25.5 ± 1.5;
    O-80).
  - Tested (2026-11-26, O-86): with the humidity switch the closures' fit reaches a cover
    of 0.62 with the longwave cloud effect at 26.2 and the shortwave at −45.1 W/m², all
    inside their tolerances, by moving cloud from the high sheet to the low one (low cloud
    0.53, high 0.22). So the limit was partly the state the clouds sat in. Not adopted.
  - Found (2026-11-28, O-88): with the all-sky downward longwave over its aim (the gust),
    the closures' fit removes cloud to pull it back (cover 0.636 to 0.610). The aim of
    341.5 W/m² and the cover pull against each other. Over land the cover is 0.44 to 0.53.
- **Entries:** O-25, O-80, O-86, O-88.

### 13. Hot columns lose too much heat

- **Now:** 350 W/m² at 330 K, after stalling at 261 from 300 to 310 K. Line by line
  (Goldblatt et al. 2013) gives 292 to 298 at 330 K and 276 at 310 K.
- **Cause:** the single top layer warms with the surface. It matters for hot worlds.
- **State:** watching.
- **Entries:** O-65.

### 14. Too little heat carried poleward; the top too flat

- **Now (coupled, atmosphere and ocean):** 4.1 PW at 40° N and 3.7 at 40° S, against 5.7
  and 5.7 observed. Not re-measured coupled on the thin-top set.
- **Now (sea prescribed, 10,242 cells, the atmosphere):** 3.98 PW at 40° N and 3.99 at
  30° S, against 5.44 and 5.93 observed. Unchanged by the switch (O-80; the 4.7 at 40° S
  of the afternoon set was read at another latitude).
- **Net at the top:** −8 to −25 W/m² in the tropics, +14 to +35 beyond 50°, against 0.
- **Cause:**
  - The winds, limited by the layers (O-50), drive the ocean's share too (O-43).
  - Cloud sits in the wrong places (O-71).
  - Unchanged by O-72. O-73's switch lowers it 6 to 9%, refitted too.
  - The thin top layer, with the jets at their observed speeds, leaves it 21 to 32% low
    (O-62), so the jets' speed is not the cause.
- **State:** found 2026-11-23; the two radiation mechanisms wait for it.
- **Entries:** O-70, O-71, O-80.

### 15. Coupled planet too cold outside the south

- **Now (coupled):** globe +0.1 K, land −1.4, tropical ocean −1.3, against 0: inside the
  exit rule's bounds. 30° S to 30° N is still 2 K too cold all year, balanced by the warm
  Southern Ocean and Arctic.
- **Before:** −1.2, −3.3, −2.1 on the afternoon set; −0.5, −2.3, −1.0 before.
- **Cause:**
  - Fault 9's loss, now smaller (net −1.3 W/m² at 10,242 cells). With the feedback
    nearer the observed (fault 11) that costs more kelvin.
  - The warm Southern Ocean (fault 1) no longer hides it.
- **Found (2026-11-28, O-88):** the net with the sea prescribed predicts the coupled
  globe north of 50° S, about 0.6 K for each W/m², zero near a net of +1.0, the aim
  (both at 10,242 cells): +2.4 gave +0.79 K, +0.5 gave −0.26, −1.9 gave −1.71.
- **Tested (2026-11-28, O-88; coupled, 10,242 cells, year 9):** the working set with the
  gust split by surface: north of 50° S −0.26 K, land −0.51, the tropical ocean −0.70,
  the Arctic's months within 5.3 K over years 5 to 9, northern ice 1.9 to 14.3 M km².
  Every count of the exit rule's coupled half is in. Not adopted.
- **State:** eased with the evening set (O-80).
- **Entries:** O-72, O-63, O-77, O-80, O-84, O-86, O-88.

### 16. Upper troposphere too dry; its reference had a hole

- **Now:** layers 2 and 3 hold 0.036 and 0.233 g/kg, 0.62 and 0.71 of NCEP's, against
  0.058 and 0.328 (NCEP, extended above 300 hPa).
- **Before:** 0.049 and 0.255 g/kg, 0.85 and 0.78 of NCEP's.
- **Cause:** the references count NCEP's missing humidity above 300 hPa as zero; the
  thresholds' fit and the longwave anchor both stand on it (about 1 W/m² of clear-sky
  outgoing longwave).
- **State:**
  - The hole was mended on 2026-11-24 (the user's decision; O-75), and the anchor and the
    chain redone on it (O-77).
  - Against the mended targets layers 2 and 3 were 15% and 22% too dry on the afternoon
    set (now 0.62 and 0.71 of NCEP's).
  - The thresholds' fit still runs its bottom threshold to the bound; it did so a fourth
    time in O-78's test and a fifth with the evening set (O-80). At the bound the bottom
    layer is still 5.4% too moist, so the bound is not what stops it (my reading).
  - The trade-wind column case shows what the low bottom threshold leans on: without
    deep convection its boundary layer settles at a relative humidity of 0.90 and any
    threshold below that rains it out (1.38 mm/day at 0.82); with deep convection on it
    does not rain (O-81).
  - Tested (2026-11-26, O-86): with the humidity switch the bottom layer is no longer too
    moist (3.7% under NCEP, from 6.3% over), and the fit no longer tells a bottom
    threshold of 0.80 from 0.83. Layers 2 and 3 stay as dry (0.61 and 0.69 of NCEP's),
    and the top threshold now runs to its upper bound (0.95) trying to moisten them. The
    upper troposphere's dryness is still without a cause.
- **Entries:** O-75, O-77, O-80, O-81, O-86.

### 17. Longwave cooling falls in the wrong layers

- **Now (a saturated column at 290 K, against line by line, Goldblatt et al. 2013):**
  - Layer 2 cools 19.5 W/m² against 28.3; layer 3 cools 51.4 against 35.9.
  - Water alone sends 10 to 23 too much down to the surface.
  - On the thin-top layers at 290 K with pre-industrial gases: layer 2 cools −0.1 W/m²
    against line by line's 8.4, layer 4 65.2 against 46.4.
- **Cause:** the water bands' four shares pile the cooling into the layer near 255 K; the
  CO₂ band emits to space from too high and adds too little downward. The outgoing
  longwave itself is within 6 W/m² from 260 to 290 K.
- **Tried:**
  - As a target of the anchor (2026-11-24): the fit could not hold it with the observed
    downward longwave, so it stays a check; what would mend it is a new mechanism
    (O-76).
  - An offline emulation of a pressure exponent on the longwave's water: no gain (O-77).
  - `radiation.water_rotation` (the rotation band's own strength, built 2026-11-24 on the
    user's decision, off by default): it meets line by line's cooling offline (RMS 5.9
    W/m² against 11.3) but fails the rule set beforehand, as the observed downward
    longwave falls 4.8 W/m². In one diagnostic year it puts layer 3 on NCEP's temperature
    and takes Antarctica's cold bias away, but leaves the loss at the top 2.2 W/m² larger
    (O-79).
- **State:**
  - Found 2026-11-24 with `scripts/line_by_line_check.py`.
  - What is left is more strengths in the water bands and the CO₂ band.
  - With the new constants the same column's outgoing longwave is 8.3 and 11.1 W/m²
    higher on four and six layers than on two (2.3 and 4.9 with the old constants), so
    the defaults hold on the default layers only (O-81).
- **Entries:** O-76, O-79, O-81.

### 18. A planet with a 12-hour day freezes its poles

Not Earth: the aquaplanet of the exit rule's rechecks with its day halved (O-82).

- **Now (coupled, year 9):**
  - Sea ice from about 72° at 2,562 cells and 77° at 10,242; poles at 256 to 261 K. The
    24-hour reference has no ice and poles at 278 K.
  - The equator is 305 K against the reference's 302 K.
  - Its Hadley cells are 0.93 and 0.84 of the reference's at 2,562 cells, and 0.86 and
    0.73 at 10,242; the test wanted at most 0.7.
- **Before (old defaults):** no ice; the planet was 2.5 K warmer than its reference; cells
  0.49 and 0.42 of the reference's.
- **Cause:**
  - Not investigated. The suspect is the too-small poleward heat transport (fault 14).
  - The atmosphere's own answer to rotation is intact: with the sea fixed its cells are
    0.44 and 0.45 of the reference's (0.52 and 0.49 on the old model).
  - On the old defaults the planet's poles were only a few kelvin above freezing, so the
    freeze is a small shift across a threshold (my reading).
- **State:** listed as a known fault (the user's decision, 2026-11-25); the test now
  asserts the weaker cells with the sea fixed.
- **Entries:** O-82, O-53.

### 19. Beyond 30° the surface absorbs too much sunlight, the tropical sea too little

New on 2026-11-28 (O-88), corrected the same morning. From CERES EBAF at the top and at
the surface, sampled at the model's cells (`output/m2.16.5/land/swbudget.txt`).

- **The correction:** I first read this as land's fault, 13 to 20 W/m² too much sunlight
  reaching the ground. That counted the sunlight reaching a ground that is too bright
  (0.26 against 0.21), which reflects more of it back. What the ground absorbs is what
  heats it.
- **Now (working set of 2026-11-28, 10,242 cells, sea prescribed), sunlight absorbed at
  the surface, model less CERES:**
  - Snow-free land +2.4 W/m²: 30° S to 30° N −0.6, 30° to 60° N +7.1, north of 60° +5.1.
  - Sea: 30° S to 30° N −25.1, 30° to 60° N +13.7, 30° to 60° S +13.9, north of 60° N
    +19.3.
  - All cells: 30° to 60° N +9.4, 60° to 90° N +12.4, the globe −3.4.
- **Cause:** the cloud's shortwave effect is 12 W/m² too strong over the tropical sea and
  5 to 8 too weak from 30° to 60°, and the low sun is reflected no more than the high one.
  This is fault 14's flat top (O-70) seen at the ground.
- **Tested (2026-11-28; the working set with `radiation.sun_angle`, no refit):**
  - Sea prescribed, two years, 2,562 cells: the surface's excess from 30° to 60° N goes
    +9.9 to +6.0 W/m², north of 60° +13.0 to +2.0, the tropical sea −24.9 to −10.2. The
    all-sky downward longwave 346.7 to 344.0 (aim 341.5), layer 4 0.5 K cooler. Against
    it: net at the top −0.03 to −1.28 W/m², rain 3.18 to 3.31 mm/day, land 1.2 K colder.
  - Coupled, 2,562 cells, year 9: the Arctic Ocean 13 K too cold (it was 1.9), northern
    ice 10.9 to 18.9 M km² and 4.2 m thick, land −2.7 K, 50° to 70° N 2 to 10 K too cold;
    the tropics unchanged; the Southern Ocean +6.0 K (it was +8.3). North of 50° S −1.72 K
    (−0.18), of which the lower net explains about 0.7.
  - So the finding of 2026-11-23 (decision 9 of the older log) holds on this set: the
    sunlight absorbed in excess beyond 30° stands in for heat the model does not carry
    there. The atmosphere carries 3.4 PW north at 40° N in the working set's coupled run.
- **Why it matters:** the land's surface resistance (fault 8) warms land 0.75 K because
  land's radiation is about 10 W/m² over CERES's with it (5 of sunlight, 5 of downward
  longwave); mending the sunlight needs the sun's angle, which needs the transport.
- **State:** the sun's angle stays off. The chain of dependence is the land's resistance,
  then the sun's angle, then the heat carried poleward (fault 14).
- **Entries:** O-88, O-87, O-70.

### 20. Deserts too wet, forests too bright: one albedo for all land

New on 2026-11-28 (O-88).

- **Now (working set, 10,242 cells):** the Sahara gets 1.6 mm/day against 0.18 observed,
  nearly all from late April to late September; the Sahel 3.6 against 1.6; Tibet 2.5
  against 1.3. Land has one albedo (0.24); CERES's clear-sky surface albedo is 0.36 over
  the Sahara and 0.14 to 0.16 over the rain forests.
- **Tested (2026-11-28, O-88):**
  - `land.dry_brightening` (snow-free land brighter as its soil dries): the Sahara's rain
    1.78 to 1.10 mm/day at the strongest setting, so the lever is real. But the soil's
    wetness of the moment is the wrong carrier: the forests stay bright, India brightens
    and loses its monsoon, the land map's error rises from 3.3 to 3.8 K. Not a candidate.
  - The gust split by surface takes the Sahara to 1.16 mm/day at 10,242 cells.
- **Cause (my reading):** a land's albedo follows its vegetation, a slow state. M3 plans
  vegetation as an output only; this says its albedo should feed back.
- **State:** recorded; a question for M3.
- **Entries:** O-88.

### Order of the next turns

Proposed by me, for review.

- **Next:**
  1. Done 2026-11-26: the switch of the default to snow on sea ice at 0.80, the closures
     kept (the user's decision; O-83, O-84). Left of its rechecks: the two aquaplanets
     that carry sea ice, at 10,242 cells.
  2. Done 2026-11-26 as tests (O-86): the surface air's humidity, the land's
     evaporation and bare ice. The humidity switch is adopted as the working set (the
     user, 2026-11-27).
  3. Done 2026-11-28 as tests (O-88): the working set's cold lower troposphere and its
     net. The gust split by surface halves the cold, puts the net at +0.5 W/m² and meets
     the exit rule's coupled half; the top layer's own constant wants 0.926 with it.
  4. Decided by the user on 2026-11-28: the gust's split is in the working set, with
     the top layer's constant at 0.926; the all-sky downward longwave keeps 341.5 as its
     aim, and the working set of that morning is pinned as the fallback for 2026-12-01.
  5. Done 2026-11-28 (O-89): the switch of the default to the working set, with one
     re-baseline of the tests.
  6. Done 2026-11-28 as a diagnosis and one test (O-89): the sunlight over land (fault
     19). It leads to the sun's angle and from there to the heat carried poleward (fault
     14); the land's surface resistance waits behind both.
  7. Open, the user's to decide: where to aim in the days left. Still open too: the
     clear sky's downward-longwave reference (311.0 or 318.2).
- **Done, the exit rule's rechecks** (2026-11-25; O-82):
  - Accepted as passing by the user, with faults 5 and 18 listed.
  - Two slow tests changed to fit the defaults.
- **Done, the switch of the defaults** (the user's decisions of 2026-11-24, by menu, on my
  recommendation in O-80, section 10; O-81):
  - 588 tests pass, and the switched model reproduces O-80's kind of runs bit for bit.
  - The user also kept the bottom threshold's bound where it is.
- **The turn before it:**
  - Ruled out the constants and the layers' spacing (O-77).
  - Found the shortwave's water path (O-78), which the user adopted.
  - Tested the longwave's rotation band (O-79), which stays off.
  - The chain with the adopted switch is O-80: the coupled planet is on its temperature
    and the jets on their speeds, but the clear sky still loses 4 W/m² too much, cloud
    covers 2 of it, and the Arctic loses its summer ice.

## On target, to be kept

Checked after every adopted change, on both grids. Each line gives the figure at 2,562
cells, then at 10,242 (evening set, O-80).

- **In tolerance on both:**
  - Absorbed sunlight: 241.3 W/m²; 239.9, on the edge.
  - The downward longwave at the surface: 340.4 against 341.5; 340.9.
  - Land temperature: 282.77 K; 282.38.
  - The forcing of doubled CO₂: 3.92 ± 0.06 W/m² over six members; 4.04, one pair.
  - The feedback: 1.78 W/m² per K; 1.62.
- **In tolerance at 2,562 cells but out at 10,242:**
  - The shortwave cloud effect: −45.9 W/m²; −46.7, out by 0.01.
  - The top layer's temperature: 212.34 K; 211.63, out by 0.5.
  - Precipitable water: 24.87 kg/m²; 25.31, out by 0.15.
- **No longer on target:**
  - The longwave cloud effect: 27.5 W/m²; 27.8, against 25.5 ± 1.5, out by 0.5 and 0.8.
- **Back on target:**
  - The clear-sky downward longwave: 310.1 against 311.0; 310.8.
- **Coupled:**
  - Now inside: the globe, land and the tropical ocean.
  - Now outside: the Arctic Ocean (+2.8 K against a tolerance of 2).
  - Outside: the Southern Ocean.
- **Out of tolerance, and the fault each belongs to:**
  - The net at the top and the clear-sky outgoing longwave: fault 9.
  - Cloud cover: fault 12.
  - The longwave cloud effect: faults 9 and 12.
  - The Arctic Ocean and the Arctic's summer ice: fault 6.
  - The Southern Ocean: fault 1.

## Exit rule

The user accepted the draft below on 2026-11-24 as fine provisionally, to be revisited if
something changes, and kept it on 2026-11-25 with the tuning pass ending on 2026-12-02.
M2.16 closes when, at 10,242 cells with the working set made the
default:

1. With the sea prescribed, the rows under "On target, to be kept" are inside the
   tolerances `scripts/earth_chain.py` already checks, and the net at the top is within
   1.5 W/m² of +1.0 (today −1.7 with the snow at 0.80, −1.3 before: fault 9 must be found
   or accepted).
2. Coupled, year 9: the globe north of 50° S within 1 K (the user, 2026-11-27: the
   Southern Ocean is an accepted limit, item 3), land and the tropical ocean within 1.5 K,
   the
   land map's error at most 4.5 K, the rain map's correlation at least 0.55, and no
   season of the Arctic or of northern land more than 6 K off. The Arctic's months are
   judged on the mean of years 5 to 9 (the user, 2026-11-26: one year's worst month
   scatters by 3 K from run to run, O-84). Today, with the snow at 0.80, in two runs:
   the globe −0.44 and −0.32, land −1.94 and −1.77 (out), the tropical ocean −1.75 and
   −1.40 (out in one), map error 4.64 and 4.86 (out), correlation 0.56 and 0.57, worst
   Arctic month −2.9 and −3.6, worst month of 50° to 70° N −5.8 and −5.3. Before the
   snow: +0.1, −1.4, −1.3, 4.52, 0.61, +9.1 (November) and −3.4.
3. Accepted as limits and written up, not mended in M2.16: the Southern Ocean and its ice
   (fault 1; it goes to the ocean's stage), the top layer's shape and the jets' speed
   (faults 10 and 5, unless the layers change), cloud cover (fault 12), hot columns (fault
   13), the Hadley cells' strength (fault 4).
4. The rechecks pass: the aquaplanets, two other rotation rates, and doubled CO₂ with a
   coupled warming between 2 and 4.5 K. Done 2026-11-25 (O-82): accepted as passing by
   the user, with faults 5 and 18 listed; the coupled warming is 3.11 K at 10,242 cells.
5. At the deadline (2026-12-02; the user, 2026-11-25; it was 2026-11-30), whatever is
   still outside 1 and 2 is listed in EARTH.md as a known fault, mechanisms not adopted
   stay off, and the defaults switch to the working set with the one test re-baseline.

## Overnight log, 2026-11-27 to 28

The user (2026-11-27, late evening): "we are starting another overnight run. Run the test
chain with gust 4, followed by whatever else you think is a worthwhile avenue to pursue
for the project. You have a wall-clock budget of 8 hours before reporting back." Tests only:
nothing below is adopted, and no default changes. Each entry is a decision I took alone.

- **1 (23:58). The chain's set.** The working set with `surface_layer.calm` = 4.0, all
  steps, from the working set's settled restart, full speed. 4.0 and not my estimate of
  4.2: the estimate leaves out each cell's variation in time, so the true value is a
  little lower (`output/m2.16.5/lower/FACTS12.md`). Fits that end on a bound are handled
  by the rule of O-86: the nearest evaluation inside the bounds.
- **2 (00:00). The second avenue: how land evaporates.** While the chain runs, a switch is
  built as a test, off by default (`surface_layer.wetness_on_saturation`, branch
  `land-evap`): a soil drier than saturation evaporates on its wetness times the
  saturation humidity less the air's, the form of SPEEDY's Appendix A; ours takes the
  wetness times the whole difference. Why this one: land's latent heat is 61 W/m² against
  38 and its sensible heat 21 against 32 on the working set, the soil's parameter was
  shown not to be the lever (O-86), and rivers and the land's temperature hang on it.
- **3 (00:00). After the chain, in this order if time allows:** the top layer's own
  constant on the chain's set (it was not refitted); a two-year test of the land switch;
  the four aquaplanets at 10,242 cells on the night's set, since it would be the next
  default.

- **4 (00:17). The chain's thresholds.** The fit ended with the bottom threshold on its
  lower bound again (0.909, 0.745, 0.80; cost 10.5, from 13.7; repeats of those constants
  cost 10.5 to 11.6). Taken: the best evaluation with every threshold inside its bounds,
  0.89, 0.73, 0.82 (cost 11.3), and the chain resumed from the closures. The top threshold
  no longer runs to its upper bound: with more wind the upper layers are moister.
- **5 (00:17). The land switch's test** (two years, 2,562 cells, the working set): land
  evaporation 2.10 to 2.00 mm/day (1.32 observed), the share of rain evaporated 0.81 to
  0.78 (0.61), what the land keeps 0.49 to 0.56 mm/day (0.9), land sensible heat 21 to
  22.5 W/m². A small step the right way, not the lever. It leaves the deserts as wet as
  before: the Sahara gets 1.5 mm/day (1.8 without it) against 0.18 observed, the Sahel 3.7
  against 1.6. I do not pursue it further tonight; the deserts' rain is the larger fault.

- **6 (00:19). The third avenue: deserts are too dark and too wet.** Read from kept runs
  (`output/m2.16.5/night/regions.txt`, `sahara-months.txt`): the model's Sahara gets 1.6
  mm/day against 0.18 observed, nearly all of it from late April to late September, when
  the monsoon's rain reaches 15° to 30° N; the Sahel gets 3.7 against 1.6. The land has
  one albedo everywhere (0.24); CERES's clear-sky surface albedo is 0.36 over the Sahara,
  0.35 over Arabia, 0.27 over the Sahel and 0.14 to 0.16 over the rain forests. A desert
  that absorbs too much sunlight draws the monsoon in. A parameter is built as a test, off
  by default (`land.dry_brightening`, branch `dry-albedo`): snow-free land is brighter
  in proportion to how dry its soil is, so the land's own state decides it and no map
  does. Its test follows the build.

- **7 (00:34). The dry-soil albedo test: the lever is real, the carrier is wrong.** Two
  years at 2,562 cells on the working set, wet land at 0.15 and bone-dry soil 0.20 or 0.25
  brighter (`output/m2.16.5/night/dry-outcome.txt`). The Sahara's albedo goes 0.24, 0.32,
  0.37 (CERES 0.36) and its rain 1.78, 1.50, 1.10 mm/day (0.18 observed); the Sahel's rain
  3.9, 3.5, 2.6 (1.6); Tibet's 2.7, 2.2, 1.8 (1.3). But the soil's wetness of the moment
  is the wrong thing to hang it on: the rain forests stay at 0.23 to 0.24 where CERES has
  0.14 (their soil is under the bucket's critical water most of the year), and India
  brightens in its dry season to 0.28 and 0.36 (CERES 0.14) and at 0.25 loses its monsoon
  (rain 3.4 to 1.4 mm/day). The land map's error rises from 3.32 to 3.69 and 3.84 K. Not a
  candidate as built. What decides a land's albedo is its vegetation, a slow state, which
  M3 plans as an output only; this test says its albedo should feed back. Not pursued
  further tonight.
- **8 (00:34). The chain's closures.** The fit went from a cost of 14.9 to 9.5 with two
  constants on bounds (the high sheet's albedo at 0.65, the anvils' strength at 0.03).
  Taken: evaluation 9 (cost 9.55, the high sheet's albedo 0.598, inside its bounds) with
  the anvils' strength left at its start (0.047), which is not an evaluated combination:
  the fit cannot see that constant (three fits have shown it), and the members that follow
  evaluate the set as taken. Resumed from the members.

- **9 (00:35). A gust for the sea and another for land.** The closures' fit with one gust
  of 4 m/s everywhere brings rain back to 3.2 mm/day and sensible heat down to 14 W/m²
  (one evaluation). ERA5 says the two surfaces differ: over the oceans the model's wind
  is 1.5 m/s short of the mean speed, over land 0.26 (3.52 against 3.26), which is a
  share of about 4 m/s for the sea and about 1.3 for land. So a second parameter is built
  as a test, off by default (`surface_layer.calm_over_land`, branch `sea-gust`), to run
  the same chain with 4.0 over the sea and 1.3 over land once the first chain is done.

- **10 (00:51). The gust split's first look, and the second chain.** Two years, no refit,
  2,562 cells (`output/m2.16.5/night/seagust-outcome.txt`): with 4.0 over the sea and 1.3
  over land the sea's air is 1.13 K colder than the water (observed 0.8 to 1.2), the sea
  gives 15.3 W/m² of sensible and 103 of latent heat (16 and 100), land keeps its sensible
  heat (21.3; 13.6 to 18 with one gust everywhere) and its map error (3.39 K against 3.56
  to 3.76), and the net at the top is +0.3 W/m². Rain is 3.19 mm/day and layer 4 is 2.8 K
  too warm. The split is the anchored form, so the second chain runs with it
  (`night/chain-split`), queued behind the first.

- **11 (02:10). The first chain's result (one gust of 4 m/s everywhere).** Finished at
  02:05 (`output/m2.16.5/night/chain-calm/report.txt`). Against the working set, sea
  prescribed, three members at 2,562 cells:
  - Better: layer 6's humidity 8.02 g/kg (aim 7.91; it was 7.63) and its temperature 0.9 K
    too cold (1.4); layer 5 0.4 K too cold (1.2); the clear sky's downward longwave 304.3
    W/m² (300.1; NCEP 311.0, CERES 318.2); the top layer 0.85 K too cold (1.37); feedback
    1.63 W/m² per K (1.91; aim 1.7); forcing 3.83 +- 0.06 (aim 3.9).
  - Worse: rain 3.23 mm/day (2.99; aim 2.69), latent heat 93 W/m² (86; 82), sensible heat
    15.0 (17.8; 20.7), layer 4 2.4 K too warm (1.5), land 0.75 K too warm (0.8 too cold),
    cloud cover 0.608 (0.626; 0.674), the clear sky's outgoing longwave 267.7 (265.7; aim
    266.0), and so the net at the top -2.07 W/m² (+2.31; aim +1.0, tolerance 1.5).
  - At 10,242 cells: net -1.91, forcing 4.27 (one run; it was 4.01), feedback 1.45.
  - Coupled, 10,242 cells, year 9: globe -0.66 K, north of 50° S -1.71 (the working set
    +0.79), land -2.01, tropical ocean -1.67, land map 4.45 K, rain correlation 0.580;
    northern ice 6.6 to 18.1 M km² (4.3 to 13.3 observed), the Arctic 2 to 10 K too cold
    in every month; the Southern Ocean +6.6 K (+9.2).
  - Two readings. First, part of the net is my own pick at the closures' stop: evaluation
    9 already had a net of -2.1 in the fit's table (the start had -0.35) and I chose it on
    its cost, which does not count the net; neither of the chain's fits has a target that
    holds the net. Second, the two test chains bracket the coupled outcome: a net of +2.2
    with the sea prescribed gave +0.79 K north of 50° S and -2.1 gave -1.71 K, so the two
    cross zero near a net of +0.8, next to the aim of +1.0. The net with the sea
    prescribed predicts the coupled globe; a set has to be picked with it in view.
  - For the second chain: at a stop on a bound I take the evaluation inside the bounds
    whose net is nearest +1.0 among those close to the best cost, not the lowest cost.
- **12 (02:10). The land's surface budget against CERES, and a fourth test built.** The
  land's net radiation is right and its split is wrong
  (`output/m2.16.5/night/landbudget.txt`, pure-land cells of the 10,242-cell runs against
  CERES EBAF-Surface at the same cells). On the working set, land without ice sheets:
  - Net radiation 90.7 W/m² against CERES's 85.0, but from two errors that cancel: 12.7
    W/m² too much sunlight reaches the ground (26 too much from 30° to 60° N) and the
    ground is too bright (albedo 0.27 against 0.21; 0.24 against 0.20 from 30° S to
    30° N). `land.albedo` is fitted to the clear sky's absorbed sunlight at the top over
    land, so the ground's brightness stands in for what the air over land does not
    reflect or absorb (no aerosol) and for cloud that is too thin there. Recorded, not
    acted on tonight.
  - Of that net radiation the land gives 66.6 W/m² as latent and 23.6 as sensible heat.
    Over all land the model has 59 and 17.5; Wild et al. have 38 and 32. From 60° N up the
    land evaporates 35 W/m² on 26 of net radiation, the air paying 11 back as heat.
  - So land evaporates too freely for the energy it has, which is what a bucket with no
    resistance does (Manabe's is one). A fourth parameter is being built as a test, off
    by default (`land.surface_resistance`, in s/m, branch `land-resistance`): a resistance
    in series with the air's on the vapour leaving snow-free land, none under full snow.
    The value has a published anchor, 70 s/m for the reference grass of FAO-56 (Allen et
    al. 1998). Its two-year test follows the build.

- **13 (02:25). The land's surface resistance: the strongest of the night's tests.** Built
  as designed (branch `land-resistance`, 0db3cec; off, a 642-cell year is bit for bit the
  model before). Two years at 2,562 cells on the working set, no refit, at 70 s/m (the
  published value) and 150 (`output/m2.16.5/night/landres-outcome.txt`):
  - Land's latent heat 60.7 to 52.1 and 46.3 W/m² (38 observed), its sensible heat 21.2 to
    27.2 and 31.5 (32), its evaporation 2.10 to 1.80 and 1.60 mm/day (1.32), its rain 2.59
    to 2.43 and 2.30 (2.17). What the land keeps of its rain rises, 0.49 to 0.63 and 0.70
    mm/day (0.9), which the bucket's own parameter never moved (it stayed at 0.43 to
    0.49).
  - The globe at 70: rain 2.97 to 2.89 mm/day (2.69 to 2.8), sensible heat 18.1 to 20.1
    W/m² (20.7), latent heat 85.4 to 82.9 (82); land's temperature 281.86 to 282.49 K
    (282.41); the land map's error 3.32 to 3.20 K; the rain map's correlation 0.738 to
    0.750.
  - What it costs at 70: cloud cover 0.622 to 0.605 (0.674) and 1.1 W/m² more sunlight
    absorbed; the Amazon's rain 6.0 to 5.4 mm/day (6.35) and South-East Asia's 5.3 to 4.3
    (4.74); Tibet 5.8 K too warm (5.1). At 150 the forests dry further (Amazon 5.0,
    South-East Asia 3.6) and land is 0.8 K too warm, so 70 is the better value on the maps
    as well as the published one. The Sahara's rain does not move (1.74 mm/day).
  - With the gust's split (4.0 over the sea, 1.3 over land) and 70 s/m together, no refit
    (`gustres-outcome.txt`, branch `gust-resistance`): the rain map's correlation 0.767,
    the best of any run of the night; the Sahara's rain 0.82 mm/day (1.78; 0.18 observed),
    the Sahel's 2.7 (3.9; 1.6), the Amazon's 5.9; global sensible heat 19.2 and latent
    88.6 W/m², rain 3.08 mm/day; net at the top +0.4. Against it: land 1.0 K too warm with
    the sea prescribed (Tibet 7.3 K) and the land map's error 3.57 K.
  - A third test chain is queued behind the second (`night/chain-both`): the split and
    70 s/m together. It starts at the closures with the thresholds the two chains before
    it took (0.89, 0.73, 0.82; both fits ended on the same bound), which saves the fit and
    its stop. With the working set's chain and the second chain it makes a ladder: the
    working set, then the gust's split, then the land's resistance.
- **14 (02:25). The second chain's thresholds.** As in the first chain the fit put the
  bottom threshold on its lower bound (0.80; cost 9.7 from 12.9). Taken: evaluation 2
  (0.89, 0.733, 0.82; cost 11.1), rounded to 0.89, 0.73, 0.82, the same constants as the
  first chain. Resumed from the closures at 02:22.

- **15 (02:55). The second chain's closures: kept as the working set's.** The fit (48
  evaluations, 30 minutes) went from a cost of 15.9 to 8.2 with the high sheet's albedo on
  its upper bound (0.65).
  - Nearly all of the gain is one target. With the gust the all-sky downward longwave is
    346.7 W/m² (CERES has 346.4; the aim kept on 2026-11-27 is Wild's 341.5 +- 2), and the
    fit pulls it to 344.0 by removing cloud: cover 0.636 to 0.610 (the aim is 0.674), the
    cloud that is left made brighter to hold the shortwave effect. The net at the top
    falls from -0.1 to -0.9 W/m² with it.
  - No evaluation has both the net within 1.5 of +1.0 and the downward longwave within 2
    of 341.5. The clear sky's outgoing longwave is 267.3 with the gust (aim 266.0), which
    no closure moves, so the net sits about 1 W/m² under its aim once the cloud effects
    are on theirs.
  - Taken: the start, which is the working set's closures unchanged, every constant inside
    its bounds and the net nearest its aim. So the second chain is the working set with
    the gust's split and the middle threshold at 0.73, nothing else.
  - The third chain is requeued the same way: no closures fit, it starts at its members
    with the same constants plus 70 s/m. The ladder is one mechanism a rung.
  - For the review: the all-sky aim of 341.5 and the gust pull against each other. With
    the gust the model's all-sky figure is CERES's, and its clear sky (305.6) is still
    under both references (311.0 and 318.2). Holding 341.5 costs cloud cover.

- **16 (04:23). The second chain's result: the gust's split meets the coupled half of
  the exit rule.** The working set with 4.0 m/s over the sea and 1.3 over land, the middle
  threshold at 0.73, closures unchanged (`night/chain-split/report.txt`). A test, not
  adopted.
  - Coupled, 10,242 cells, year 9, against the rule's item 2: the globe north of 50° S
    −0.26 K (within 1; the working set +0.79, one gust everywhere −1.71); land −0.51 and
    the tropical ocean −0.70 (within 1.5); the land map's error 4.07 K (at most 4.5; the
    working set 4.44); the rain map's correlation 0.593 (at least 0.55); the Arctic's
    months over years 5 to 9 between −3.8 and +5.3 K, worst November (within 6; the
    working set +8.9 in year 9); 50° to 70° N by month −3.1 to +2.0. Every count is in.
  - Northern ice 14.3 M km² at most and 1.9 at least (13.3 and 4.3 observed; the working
    set 12.6 and 0.4; one gust everywhere 18.1 and 6.6). Thickness 1.6 m in spring. The
    Southern Ocean stays 7.9 K too warm (the accepted limit).
  - With the sea prescribed, 10,242 cells, against item 1: net at the top +0.54 (in),
    clear-sky outgoing longwave 266.0 (in), absorbed sunlight, both cloud effects, cloud
    cover 0.636, land 282.42 K, precipitable water and the forcing 3.90 all in; the
    feedback 1.71. Out: the all-sky downward longwave 346.7 W/m² against 341.5 +- 2 (it
    is CERES's 346.4), and the top layer (an accepted limit). At 2,562 cells the net is
    −0.05 and the clear-sky outgoing longwave 267.4 (out by 0.4).
  - What the gust mends in the lower air, 10,242 cells: layer 6's humidity 8.13 g/kg
    (7.91; was 7.68), layer 6 −0.7 K (was −1.3), layer 5 −0.35 K (was −1.35), clear-sky
    downward longwave 305.9 (was 300.7).
  - What it costs: rain 3.19 mm/day (2.69; was 2.98) and latent heat 92.3 W/m² (82.0; was
    86.1); sensible heat 15.3 (20.7; was 16.3); layer 4 2.6 K too warm (was 1.4); layer 2
    1.2 K too warm. These are the faults of too much evaporation, made worse by more
    wind over the sea, and what the land's resistance is aimed at (the third chain).
  - Why the split and not one value: over land the model's wind is already near ERA5's
    (3.26 against 3.52 m/s), so 4 m/s there cools the land 2 K and thickens the Arctic's
    ice to 2.5 m. The split follows the two measured gaps, one constant each.
  - The third chain started from its members at 04:21 with the right constants and
    binary. The aquaplanets follow it.

- **17 (04:24). Where the downward longwave's excess sits, for the review.** The second
  chain's 10,242-cell run against CERES at the same cells (`night/landbudget-split.txt`):
  - Over the sea the all-sky figure is CERES's (363.2 against 363.4 W/m²; the working
    set had 357.4). Wild et al. give the oceans 356. So the 5 W/m² over the aim of 341.5
    is the difference between the two references over the oceans, where Wild's figure
    rests on few stations. The clear sky over the sea is still 14.7 under CERES (20.0 on
    the working set): cloud makes up there what the clear air does not send down.
  - Over snow-free land the all-sky figure is 6.2 over CERES and the clear sky 4.3 under.
    The ground gets 17 W/m² too much sunlight (25 from 30° to 60° N) and is too bright
    (0.26 against 0.21), as on the working set: entry 12's cancelling pair is unchanged.
  - The sea absorbs 6 W/m² less sunlight than CERES (its albedo 0.097 against 0.069).
    Recorded, not traced.
  - The aim is the user's (kept on 2026-11-27). This is the evidence on it, no change.

- **18 (04:28). An independent review of the two candidates' code found no defect.** An
  Opus agent read the branch `gust-resistance` against `dev` (both parameters; it ran
  nothing).
  - Checked and sound: the land's evaporation and the skin's heat balance use the same
    reduced conductance in every branch (evaporating, dew, snow, short of water, frozen);
    the solver cannot oscillate on the switch at zero deficit; `calm` is read in one
    place and each tile of a mixed cell takes its own value; with both off the arithmetic
    is the same as before, operand for operand.
  - Three things to know, all mine by design and left as they are:
    - Under partial snow the whole land tile is resisted by the snow-free share, and the
      tile's evaporation is taken from the snow first. So thin snow sublimes against
      nearly the full resistance and lasts a little longer. A mosaic of the two shares
      would resist the soil's share only.
    - The resistance acts on top of the soil's own limit (the wetness), so a soil under
      its critical water is limited twice.
    - No bounds on either parameter: a negative resistance below about -150 s/m, or an
      infinite one under full snow, gives nonsense.
  - A gap in the tests: nothing runs the resistance through the land tile and the skin's
    solve (energy closure with it on). To add before any merge.

- **19 (05:47). The third chain's result: the land's resistance mends the land's heat
  and warms it out of the rule.** The second chain's set with `land.surface_resistance`
  = 70 s/m, closures not refitted (`night/chain-both/report.txt`, `fine-outcome3.txt`,
  `coupled-outcome3.txt`, `landbudget-both.txt`). A test, not adopted. Against the second
  chain, 10,242 cells with the sea prescribed:
  - Better: land's latent heat 62.2 to 52.6 W/m² (38) and its sensible heat 18.6 to 25.5
    (32); land's evaporation 2.15 to 1.82 mm/day (1.32) and its rain 2.68 to 2.45 (2.17);
    global sensible heat 15.3 to 17.5 (20.7), latent heat 92.3 to 89.6 (82), rain 3.19 to
    3.10 mm/day (2.69); the rain map's correlation 0.780 to 0.785 and its error 1.39 to
    1.35 mm/day; forcing 3.89 +- 0.06 and feedback 1.71 on three members.
  - Worse: land 283.15 K (282.41 +- 0.5; it was 282.42), out; the land map's error 2.81
    to 3.00 K (Siberia +2.0 K, the Amazon +1.7, Tibet +1.6); the Amazon's rain 5.96 to
    5.37 mm/day (6.35); cloud cover 0.636 to 0.621, over land 0.50 to 0.46. At 2,562
    cells the absorbed sunlight (243.0) and the shortwave cloud effect (-44.4) are out.
    The Sahara's rain is 1.38 mm/day (1.16): the gain of the two-year test did not hold.
  - Coupled, 10,242 cells, year 9: north of 50° S +0.16 K, land +0.39, the tropical ocean
    -0.62, the land map's error 4.03 K, the rain map's correlation 0.587, 50° to 70° N by
    month -2.0 to +2.5. All in. But the Arctic's months over years 5 to 9 reach +7.3 K
    in November (+5.6 in December), outside 6: the warm autumn is back, with 1.6 M km²
    of ice left in summer (1.9 without the resistance; 4.3 observed).
  - Why the land warms: the ground of snow-free land gets 20 W/m² more sunlight than
    CERES has (30 from 30° to 60° N), 17 without the resistance. Evaporating too freely
    hid that; with the resistance the land gives 34 W/m² as sensible heat and 55 as
    latent, its cloud thins further and its surface is 1 to 2 K warmer where the excess
    is largest. The fault under it is entry 12's: too little cloud and no aerosol over
    land, with a bright ground fitted to stand in at the top of the air.
  - So the ladder reads: the gust's split alone meets the rule's coupled half; the
    resistance is right in form and anchored, and is not yet a candidate, because it
    needs the sunlight over land mended first (or a refit that would hide it again).
  - Next in the queue: the aquaplanets (started 05:45), then a second realisation of the
    second chain's coupled run, to tell its pass from one run's luck (its Arctic months
    are within 0.7 K of the limit).

- **20 (06:30). The gust's split off Earth: four aquaplanets, nothing odd.** The exit
  rule's four planets at 2,562 cells, coupled, nine years, on the working set and on the
  second chain's set (`night/aqua`, `aqua-evaluate.txt`, `aqua-state.txt`; the tests' own
  bands).
  - Each planet is 0.9 to 1.1 K colder with the split (the reference 295.3 to 294.3 K),
    the same step as Earth's north of 50° S. No planet gains ice it did not have: the
    reference and the 48-hour day stay ice-free, the planet with no tilt keeps its edge
    at 76°. The 12-hour day, already frozen at its poles (fault 18), has ice from 65°
    (70° on the working set).
  - The reference passes 22 of 22 checks on both sets. Its Hadley cells are stronger
    with the split (52 and 56 against 36 and 40; the band is 20 to 80) and its southern
    jet moves off the band's edge (42.2° against 44.9°; the band ends at 45°).
  - No tilt: 13 of 13 on both, and more symmetric with the split.
  - 48-hour day: the working set fails one check and the split two, all the jets'
    latitude (they should sit 5° further poleward than the reference's and sit within
    1°; fault 5's plateau).
  - 12-hour day: the working set fails two (its Hadley cells are 0.94 and 0.96 of the
    reference's; the test wants 0.7 at most), the split one (cells 0.64 and 0.62, in; one
    belt of southern westerlies where two are wanted).
  - Three failures on each set, none new in kind. At 10,242 cells the four are owed
    after the default's switch, as before.

- **21 (07:09). The second chain's pass holds in a second realisation.** The same set and
  run with the land's albedo changed in its seventh decimal
  (`night/chain-split/coupled-10242-b`, `coupled-outcome-b.txt`). Year 9, first run then
  second:
  - North of 50° S −0.26 and −0.42 K; land −0.51 and −0.59; the tropical ocean −0.70 and
    −0.82; the land map's error 4.07 and 4.18 K; the rain map's correlation 0.593 and
    0.585; 50° to 70° N by month within 3.1 and 2.1 K.
  - The Arctic's months over years 5 to 9: worst +5.3 K (November) in the first and
    −4.7 K (March) in the second. Both inside 6, on opposite sides: the first keeps a
    warm autumn, the second a cold late winter. Northern ice 1.9 to 14.3 and 2.9 to 14.6
    M km² (4.3 to 13.3 observed).
  - So every count of the rule's coupled half is in, twice. The Arctic's months are the
    count with the least room (0.7 and 1.3 K).

- **22 (07:13). The top layer's own constant on the second chain's set: a strong lever on
  the net.** `moisture.stratosphere_factor` is 0.921, fitted before the humidity switch
  and the gust, and the top layer is now 0.8 K under its aim at 2,562 cells and 1.7 K
  at 10,242. Two values either side, two years, sea prescribed, 2,562 cells
  (`night/top-outcome.txt`), 0.89, the chain's members at 0.921, 0.95:
  - The top layer 207.7, 211.8, 216.8 K (aim 212.63): 1.5 K for each 0.01.
  - Net at the top +1.44, −0.05, −2.10 W/m²: 0.6 W/m² lost for each 0.01. The clear
    sky's outgoing longwave 265.5, 267.4, 269.5.
  - Layer 2 221.5, 219.6, 217.5 K (aim 218.41); layer 3 238.4, 237.6, 236.8 (237.23).
  - So the top layer on its aim at 2,562 cells is 0.926, and it costs 0.3 W/m² of net:
    by the night's rule of 0.6 K for each W/m² the coupled globe would be 0.2 K colder.
    On its aim at 10,242 cells it is 0.932, costing 0.65 W/m² and 0.4 K.
  - The chain did not refit this constant, so the second chain's net and its coupled
    pass are with a top layer that is too cold. A coupled run at 10,242 cells with
    0.926 is started (`night/chain-split/coupled-10242-top926`), the value the earlier
    sets were fitted to (their top layer was on its aim at 2,562 cells).

- **23 (07:52). With the top layer's constant at 0.926 the split still passes; wrap-up.**
  The second chain's set with `moisture.stratosphere_factor` = 0.926, coupled, 10,242
  cells, year 9 (`night/chain-split/coupled-10242-top926`,
  `coupled-outcome-top926.txt`):
  - North of 50° S −0.44 K, land −0.53, the tropical ocean −0.93, the land map's error
    4.10 K, the rain map's correlation 0.601, 50° to 70° N by month −2.6 to +3.1, the
    Arctic's months over years 5 to 9 between −4.6 (March) and +3.4 K, northern ice 1.7
    to 15.0 M km². Every count is in. The top layer is 0.8 K warmer than without.
  - So three coupled runs of the split pass: two with the top layer as it was, one with
    its constant refitted. The tropical ocean (−0.70, −0.82, −0.93 of 1.5) and the
    Arctic's months (5.3, 4.7, 4.6 of 6) have the least room.
  - Nothing is running. Nothing is adopted, merged or pushed; no default and no pinned
    test changed. Written up: O-88, faults 3, 7, 8, 9, 12, 15, 19 and 20, the State and
    the order of the next turns above.
  - For the user: the gust's split and the top layer's constant into the working set;
    the all-sky downward longwave's aim against the split; the default's switch; what
    follows it (the sunlight over land, or bare ice).

## Overnight log, 2026-11-23 to 24

Decisions taken without the user during the unattended night (23:50 to 07:50), newest
last, for review. Row numbers are the table's above. Nothing here changed a default or a
pinned test. Experiments are in
`output/m2.16.5/polar/` (not in git); numbers are in OBSERVATIONS under the entries cited.

1. **The monthly heat budget was not built.** The plan for row 2 began with it. The
   energy budget of the polar cap from output already on disk (top of the atmosphere
   against CERES, surface against NCEP) answered the first question, so the time went to
   experiments instead.
2. **Row 2 widened into a fault of the whole planet (O-70).** Against CERES the tropics
   gain 12 to 31 W/m² too little at the top while the latitudes beyond 50° lose 13 to 40
   too little, and in the coupled runs the heat carried poleward by atmosphere and ocean
   together is 27 to 35% below what CERES implies (4.2 PW against 5.7 at 40° N, 3.7
   against 5.7 at 40° S). The cold polar winter is where that shows most. I took this as
   the thing to work on rather than a polar fix alone. (My first figure for the atmosphere
   alone, a quarter to a third too little, leaned on NCEP's surface fluxes and overstated
   it; against published estimates it is nearer a tenth in the south and a fifth in the
   north.)
3. **A new mechanism is being built, off by default: `radiation.sun_angle`.** The
   shortwave used one fixed sun angle for the beam's path and none in reflection, so cloud,
   clear air and water reflected a low sun no more than a high one. Formulas from
   two-stream theory and a published water albedo; no new fitted constant. My choice to
   put the beam's path and the reflection under one parameter.
4. **The bound on the bottom layer's top gets a derived value in tests: 0.0085, not the
   0.04 chosen by hand at 10,242 cells (O-58).** It is how far a layer's potential
   temperature at that interface is from its mean when the layer follows 6.5 K/km through
   its mean, the profile the radiation and the surface air already use. One year at 10,242
   cells, nothing refitted: the Arctic winter's surface error goes from −7.0 to −2.8 K and
   the largest jump across the interface from 54 to 36 K. It costs sensible heat (14.4 to
   10.1 W/m²). My choice to test a value of an existing parameter rather than new code; if
   it is kept, the code should derive it from the layers at the switch of defaults.
5. **Weaker surface drag and thinner cloud sheets were tried and dropped** as levers for
   the polar winter (one year each at 2,562 cells): drag changes the winds but not the
   stress or the heat carried; the high sheet's longwave blanket warms the polar surface
   (so it is not the cause, though it is three times CERES's there); the low sheet's
   longwave cooling of the bottom layer is real but worth 1 K.
6. **A third mechanism is being built, off by default: `moisture.clouds.inversion_cover`.**
   Sun angle alone removed about a fifth of the pattern error at the top; most of the rest
   is low cloud in the wrong places (as much in the tropics as at 50° to 70°). The low
   sheet's cover is multiplied by Wood & Bretherton's (2006) observed dependence on the
   strength of the inversion above the boundary layer, 0.14 + 0.06 per kelvin, with their
   numbers as constants, not parameters. My choice of the product with the humidity ramp
   over the alternatives (a maximum of the two, or the regression alone).
7. **One refit chain for the night, on whatever passes its own test.** The rule is one
   mechanism, then the chain; a chain takes about three hours, so each mechanism is tested
   alone first (prescribed sea, then coupled at 2,562 cells) and the chain runs once.
8. **The bound and the entrainment are being made one consistent mechanism, off by
   default: `surface_layer.top_profile` (O-72).** The entrainment's speed is computed from
   the jump at the boundary layer's top, but the air it brings down was given the layer
   above's mean temperature and humidity, so it carried two to four times the heat of its
   own theory and dried the bottom layer too much. With the switch on, both the resolved
   flow and the entrained air carry the leaving layer's value at the interface, from the
   in-layer profile; no number is chosen. This replaces decision 4's hand-set 0.0085. A
   proxy with existing parameters (the bound at 0.0085 and the entrainment constant
   halved) kept the global budget within about 1 W/m² while warming the bottom layer of
   the polar winter by 2 K.
9. **Sun angle and the inversion cover are not adopted; they stay built and off.** Coupled
   at 2,562 cells with sun angle alone the Arctic Ocean goes from 1.7 to 11.4 K too cold,
   with 8.5 M km² of ice left in summer (observed 4.3) and northern land 2.5 K too cold,
   while the Southern Ocean improves by only 2 K. The sunlight the high latitudes absorbed
   in excess (14 to 17 W/m² at 50° to 90° N, gone with sun angle) was standing in for
   heat the model does not carry there. Correct radiation on top of weak transport gives
   worse maps, so both wait for the transport (rows 1, 4, 5 and O-43, O-50). A closures
   refit for the two, started as evidence on the cloud pattern, was stopped after three
   evaluations to free the machine; it has no result.
10. **`surface_layer.top_profile` passed its first test and goes to the coupled and
    fine-grid tests.** One year at 2,562 cells, nothing refitted: sensible heat 14.5 to
    18.2 W/m² (observed 20.7), rain at 20° to 30° 2.95 to 2.77 mm/day, cloud cover 0.59 to
    0.64, the humidity of layer 5 from 1.09 to 0.96 of NCEP's, the Arctic winter's surface
    from 3.2 K too cold to 0.4 K too warm. Costs: the bottom layer 0.3 K colder, the net at
    the top 1.5 W/m² lower before the closures are refitted.
11. **The thin top layer was tried again, as a test only.** O-50 names the layers as what
    limits the winds, and O-62 parked six layers with a thin top layer after a blow-up at
    10,242 cells. With today's top-layer physics, at 2,562 cells, that set gives a southern
    jet of 27.6 m/s at 47° S (observed 28.0 at 49.5°; 37 m/s on the working layers) and a
    rain map correlated 0.72 with GPCP (0.60). I am rerunning the 10,242-cell case that
    blew up. Changing the layers is not mine to decide: the radiation's constants and the
    references are built on the working layers.
12. **`surface_layer.top_profile` goes to the refit chain.** At 10,242 cells (one year,
    nothing refitted) it repeats the 2,562-cell test: sensible heat 14.4 to 17.3 W/m², the
    Arctic winter's surface from 7.0 to 3.8 K too cold, the largest jump 54 to 38 K, the
    net at the top 1.5 W/m² lower. Coupled and unrefitted it cools the globe by 2.2 K (more
    low cloud), so it cannot be judged coupled before the closures are refitted. If the
    chain keeps the rows that must be kept, it goes into the working set.
13. **The thin top layer no longer blows up, and the evidence is being gathered for a
    decision that is the user's.** Two years at 10,242 cells with the sea prescribed ran
    clean (it blew up on day 156 before today's top-layer physics): southern jet 28.5 m/s
    (observed 28.0; 38.5 on the working layers), sea-level pressure map error 4.0 hPa
    (5.2), rain map correlation 0.72 (0.57), northern stress 0.071 N/m² (0.055; observed
    0.074). The constants were not refitted for those layers. A nine-year coupled run at
    10,242 cells is the stability check. I ran this before the chain because it bears on
    what the chain's result is worth: a change of layers would mean refitting again.
14. **The thin top layer is stable coupled too; the choice of layers goes to the user with
    the evidence.** Nine coupled years at 10,242 cells ran clean. Coupled, the rain map's
    correlation is 0.57 against 0.49 and the pressure map's error 4.4 hPa against 4.8, and
    the surface westerlies sit at the observed latitudes; the Southern Ocean stays 8 to 9
    K too warm and the ocean carries no more heat, so the layers alone do not cure the
    coupled south. On observed columns the working set's longwave reads 3.3 W/m² lower in
    outgoing longwave on those layers, so adopting them means redoing the offline anchor,
    the top layer's temperature, the CO₂ forcing and both fits: about a day with the tools
    of 2026-11-23. I did not start that: it replaces the layers the user chose.
15. **An independent review of the three merged mechanisms found one small defect, now
    fixed, and two points to know.** Fixed: with sun angle on, the beam's unscattered
    share was not updated across absorbing layers, so the absorbed sunlight depended
    slightly (about 0.1 W/m²) on where the cloud sheets cut the column. To know, both by
    my design and left as they are: the entrainment keeps mixed-layer theory's jump (the
    bottom layer's mean against the air above at the interface) for its speed and for what
    it exchanges, while the resolved flow uses the in-layer profile on both sides; and the
    entrained air's humidity uses the layer above's relative humidity from the last
    moisture step. The review ran no code.
16. **The thresholds fit ended on a bound, and I took the nearby in-bounds evaluation.**
    With `surface_layer.top_profile` on, the fit of the three condensation thresholds ran
    the middle one to its upper bound (0.98) for a small gain in layer 3's humidity. By the
    rule for fits on a bound I took evaluation 9, in bounds and within the fit's noise of
    the best: 0.61, 0.93, 0.88 (they were 0.64, 0.76, 0.92). It gives layers 2 to 6 at
    1.04, 0.92, 0.98, 1.00 and 1.04 of NCEP's humidity; layer 3 stays dry (row 8's limit,
    there before). The chain resumed from the closures fit.
17. **`surface_layer.top_profile` is adopted into the working set, with its costs.** The
    chain finished at 03:38 (`output/m2.16.5/polar/chain-T/report.txt`); the set before it
    is `reference/earth/anchored.params` at commit a4737bf, and the adoption is one commit,
    so it reverts alone. Why: it removes a hand-chosen number and an inconsistency rather
    than adding a constant, it halves the fault it was built for, and rows no fit aims at
    moved the right way. After the refit, against the set before (2,562 cells, three
    members; 10,242; coupled 10,242):
    - gains: the Arctic winter's surface from 7.0 to 3.0 K too cold at 10,242 cells (13.3
      to 10.3 coupled; the Arctic Ocean's year from 5.4 to 3.4 K too cold); the feedback
      2.45 to 1.89 W/m² per K (aim 1.7; coupled warming for doubled CO₂ after nine years 2.1
      to 2.9 K); Hadley cells 55 and 45 to 63 and 48 (coupled 28 and 40 to 40 and 48); rain
      map correlation 0.57 to 0.64 at 10,242 (0.49 to 0.56 coupled), rain at 20° to 30° 2.95
      to 2.78 mm/day; layer 5's humidity 1.09 to 0.99 of NCEP's; land back in tolerance with
      the sea prescribed (282.1 K); the Southern Ocean 7.4 to 6.2 K too warm;
    - costs: the coupled planet is 0.9 K colder (globe +0.35 to −0.52 K, tropical ocean
      −0.2 to −1.0, land −1.4 to −2.3); the land map's error at 10,242 cells with the sea
      prescribed 3.15 to 3.66 K (Siberia 1.7 K warmer, now 2.3 too warm; Antarctica 1.1
      colder), 4.4 to 4.7 coupled; cloud cover 0.595 to 0.576, just outside its band; the
      jets 1 to 2 m/s faster; the Antarctic winter's surface 3.8 to 5.4 K too cold;
    - little changed: sensible heat ends at 15.6 W/m² (14.5 before; 18.2 before the refit,
      which took back most of the gain), the net at the top −1.5 W/m² and the clear-sky
      outgoing longwave 268.0 (row 9, both still out), the heat carried poleward (O-70).
    The coupled cooling is row 9 showing: the planet loses 2.5 W/m² too much with the sea
    prescribed, and with the feedback nearer the observed that now costs more kelvin, no
    longer hidden by the warm Southern Ocean. Not tuned away.
18. **Row 9 has a traceable cause, and a fifth mechanism is being built for it, off by
    default: `radiation.top_interface_profile` (O-73).** Next after the polar winter I took
    row 9, because decision 17 shows it now sets the coupled planet's temperature. Layer 2
    is 6 to 7 K too warm at 30° to 60° in both hemispheres and within 2 K elsewhere. That
    is exactly where the mean flow sinks across the top layer's base (σ 0.25). The
    dynamics carry potential temperature across an interface at the mean of the two
    layers, and there the two differ by 80 K, because the thick top layer's mean includes
    the stratosphere; the air at the interface itself is 32 K below that mean. From output
    already on disk the excess warms layer 2 by 3 to 5 W/m² (0.2 to 0.3 K a day) at 30° to
    60°, cools it as much at the equator, and does the opposite to the top layer (too warm
    in the tropics by 5.6 K, row 10). It is the fault of O-58 and O-72 at the other end of
    the column. With the switch on, the air crossing that interface carries the value of
    the in-layer profile the radiation already assumes there, and the difference is moved
    as heat between the two layers; no number is chosen. Test only: one year alone, then a
    decision; no chain tonight.
19. **The adopted set was checked off the Earth, and nothing odd shows.** The rules ask
    for each stage to be rechecked on the aquaplanets and at other rotation rates. Two
    years each on the Aqua-Planet Experiment's fixed sea at 2,562 cells, at solar days of
    24, 12 and 48 hours, with the set before and with the working set: all six ran clean.
    With `surface_layer.top_profile` the sensible heat rises from 8 to 11 W/m² to 15 to
    16, the Hadley cells strengthen at 24 and 48 hours (122 to 145 and 202 to 260 ×10⁹
    kg/s) and weaken at 12 hours (60 to 51), and they still narrow and weaken with faster
    rotation as before. Doubled CO₂ is in the chain (decision 17).
20. **`radiation.top_interface_profile` confirmed its diagnosis and goes to a second refit
    chain; it is not adopted.** Built, reviewed by me against the design, merged off by
    default (576 tests pass; off, the output is byte for byte the same). One year, the sea
    prescribed, nothing refitted but the one constant that sets the top layer's
    temperature (`moisture.stratosphere_factor` 0.946 to 0.938, to hold its 215.07 K; the
    jets do not depend on it between 0.91 and 0.946). At 10,242 cells:
    - gains: layer 2 at 30° to 60° from 6.2 and 6.9 K too warm to 2.5 and 3.6; the
      northern jet from 52.5° to 41.6° N (observed 36.9°); the northern surface stress from
      0.043 to 0.074 N/m² (observed 0.074), the southern 0.139 to 0.153 (0.187); the
      pressure map's error 4.93 to 4.19 hPa; the land map's error 3.66 to 3.24 K (it undoes
      decision 17's cost); the Hadley cells' edges 25° and 28° to 28.5° and 31° (32° and
      34°); rain map correlation 0.64 to 0.68; the Arctic Ocean and Antarctica within 0.2
      and 1.1 K of observed (were 1.8 and 3.7 too cold);
    - costs: the northern jet 6 m/s faster (32.5 against 24.7 observed) and the southern
      jet's peak at 38° S instead of 48° (observed 49.5°); the heat the atmosphere carries
      poleward at 40° N down 9% (O-70 gets worse, not better); the top layer over the
      northern cap 3.8 K colder (row 10); layers 3 and 4 up to 1 K warmer; rain 3.27 to
      3.33 mm/day; the net at the top 0.5 W/m² lower before the clouds are refitted, so it
      does not cure row 9's loss.
    Coupled at 2,562 cells, clouds not refitted, the Arctic Ocean goes from 1.7 K too cold
    to 4.6 too warm (early winter 10 to 12 K too warm) and the tropical ocean from 0.7 to
    1.6 too cold; that grid's coupled Arctic differs from 10,242's by more than this
    (O-69), so only the chain's 10,242-cell coupled run can judge it. There was time for
    the chain (04:22, about three hours), so I started it rather than leave the question
    open; decision 7's "one chain for the night" was about time. Whatever it shows, the
    adoption is left to the user: it would be the second change of the working set in one
    night, and its costs are in the winds, which the choice of layers also decides (O-62).
21. **The loss at the top has a second lead, found from observations alone, and a sixth
    mechanism is being built for it, off by default: `moisture.convection_entrainment`
    (O-74).** Decision 20 left rows 9 and 15 open: layers 3 and 4 are 1.1 to 1.4 K too
    warm, which is what the 2 W/m² of clear-sky outgoing longwave too much comes to. The
    convection relaxes a column toward a parcel of surface air lifted along the undiluted
    moist adiabat. On the observed columns (`data/reference/columns6.csv`; no run
    involved), over tropical water with air at 299 K or warmer, that adiabat is 2.8, 3.2,
    2.1 and 1.4 K warmer than the observed layers 2 to 5; real convection mixes in drier
    air on the way up. The model's tropics carry about half of that (+0.8, +1.1, +1.4,
    +0.4 K against NCEP). The mechanism is Singh & O'Gorman's (2013) entraining plume: one
    rate ε, with the layer's own relative humidity as the air mixed in. On the same
    columns ε near 0.1 per km puts layers 3 to 5 within 0.7 K and leaves layer 2 2.3 K
    too cold, so the rate is not settled; it is a constant to fix against observed columns
    outside runs, not in them. My choice to build it now rather than only propose it: the
    build is the slow part, it is off at 0, and the test (one year alone at two rates)
    gives the user a number to decide on. It also makes dry columns harder to convect,
    which may bear on the rain at 20° to 30° (row 3).
22. **The second chain's thresholds fit also ended on the bound, and I took the in-bounds
    evaluation again.** With `radiation.top_interface_profile` on, the middle threshold ran
    to 0.98 as in decision 16. I took evaluation 5, rounded: 0.59, 0.93, 0.88 (the working
    set has 0.61, 0.93, 0.88), which gives layers 2 to 6 at 1.06, 0.98, 0.96, 1.01 and 1.06
    of NCEP's humidity. Layer 3 is no longer dry (it was 0.92): the switch mends that too.
    Twice on the same bound says the middle threshold's range, or what it stands for, is
    worth a look before the next fit; I did not widen the bound. The chain resumed from the
    closures fit at 04:29.
23. **`moisture.convection_entrainment` gave no gain alone; it stays at 0 and is not
    merged.** One year at 2,562 cells at 0.05 and 0.1 per km: the tropics' layers 2 and 3
    cool by 0.3 to 0.5 K, layers 4 and 5 warm, the clear-sky outgoing longwave does not
    move (267.8 to 268.0 W/m²), and the net at the top falls by 0.4 to 0.6 W/m² through
    more high cloud. Convection fires less and the large-scale condensation does the
    heating instead. My forecast of its size was wrong, which is what testing alone is
    for. The finding from the observed columns stands (O-74). The code is on the branch
    `convection-entrainment` (commit 12c3a67, 584 tests pass), not in `dev`: the three
    mechanisms merged tonight were right in themselves and waiting on something else;
    this one did not do what it was built for. Row 9's loss is still without a cause.
24. **On the thin-top layers the working set does well and O-73's switch blows up; the
    two are alternatives.** While the chain ran I checked both of tonight's interface
    mechanisms on the layers the user may choose (three years from a cold start at 2,562
    cells, constants not refitted for those layers). With `surface_layer.top_profile` the
    thin-top set runs clean: jets 28.6 m/s at 47° S and 25.4 at 43° N (observed 28.0 at
    49.5° S, 24.7 at 37° N), pressure map error 4.37 hPa, the bottom layer within 1.8 K
    of NCEP in every band. With `radiation.top_interface_profile` on as well it blows up
    on day 157, the day of O-62's old blow-up: the switch assumes the layer under the top
    one is troposphere up to the interface, which a layer from σ 0.125 to 0.25 is not. So
    there are two ways to better winds, not to be combined as built: (a) the working
    layers with O-73's switch (northern jet's latitude and the surface stress mended, the
    jets too fast, nothing to re-anchor), or (b) the thin top layer without it (jets
    right in speed and nearly in place, about a day of re-anchoring). The dump of the
    failed run is kept.
25. **An independent review of `radiation.top_interface_profile` found no defect; two
    points to know and some gaps in its tests.** Signs, indices, units and the off path
    are as documented (the review read the code and ran nothing). To know, both by my
    design: the heat is formed with the Exner function at the interface, which conserves
    the two layers' enthalpy but moves the top layer's potential temperature 1.29 times,
    and layer 2's 0.93 times, what a literal swap of the interface value in the dynamics
    would (the bottom's correction uses the lower layer's own Exner function, a
    different convention); and with only two layers this correction and the bottom's sit
    on the same interface and simply add, so neither face value is what the air carries.
    Not tested: two and three layers, and the steps between moist-physics steps. Nothing
    changed tonight.
26. **The refit chain for `radiation.top_interface_profile` is done; my advice is to leave
    it off until the layers are chosen. Not adopted, and the working set is untouched.**
    The refit took back nothing of what the tests showed and added three costs (O-73 has
    the numbers). Kept: layer 2's warmth at 30° to 60° halved, the northern stress on the
    sea right (0.071 N/m² against 0.074), the pressure map 4.40 hPa (4.93), the land map
    3.31 K (3.66) and 4.55 coupled (4.67), the rain map 0.681 (0.643), the coupled globe
    +0.01 K and land −1.34 (−0.52 and −2.26), the Arctic's cold late winter mostly gone.
    Costs: the heat carried poleward falls again (3.87 PW at 40° N against 4.24; row 14),
    the loss at the top grows (net −1.88 W/m² against −1.46; row 9), sensible heat falls
    to 13.9 W/m² (15.6; row 8), cloud cover to 0.549 with the convective cloud constant
    2.1% of its range from its bound (the chain stops at 2%; row 12), the southern jet
    moves to 38° S (observed 49.5°), and the coupled Arctic turns too warm in autumn (+8.5
    K), loses its summer ice altogether and, at doubled CO₂, nearly all its ice the year
    round. That last one I read as a fault a map-maker would see on a warmer planet, so it
    weighs more with me than the scorecard gains. The thresholds' fit ran to the same
    bound a third time (decision 22). If the user takes the working layers with the
    switch, the fitted set is ready in
    `output/m2.16.5/polar/chain-TI/after-closures.params`; if the thin top layer, the
    switch cannot be used as built (decision 24).
27. **Why the thresholds' fit keeps running to a bound: layer 2's humidity target is 23%
    too low (O-75). Nothing changed; mending it redoes the anchor, so it is the user's
    call.** NCEP has no humidity above 300 hPa and the two scripts that build the
    references count it as zero there. The top layer was mended for this long ago; layer
    2, a third of which lies above 300 hPa, was not. Its target is 0.2668 g/kg as built
    and 0.3283 with the top layer's own extension, so the model's upper troposphere is
    about 15% too dry where the reports say 4% too moist, and the fits hold it there: the
    last two lowered the top threshold to dry layer 2 and ran the middle one to its bound
    to keep layers 3 and 4 moist. The observed
    columns the gases' longwave constants were anchored on have the same hole: with it
    filled, the working set's clear-sky outgoing longwave on those columns is 0.97 W/m²
    lower, so the constants are about 1 W/m² too opaque. By my estimate the two errors
    about cancel in a run's global mean, so this is not row 9's loss; it should show in
    the high cloud and the feedback. It also has to be mended before any re-anchoring for
    the thin-top layers, where one layer's target is zero as built.
    Tested the same morning (06:41 to 06:53, the thresholds' fit alone with layer 2's
    target corrected): the middle threshold comes off its bound (0.79, 0.90, 0.83) and
    all five layers land within 5% of their targets, four of them within 1%. With the
    closures as they are the cloud effects then jump (longwave 25.5 to 34.0 W/m²), which
    says the high cloud's threshold had been fitted low to make cloud from air that was
    too dry. So mending this means the whole chain again, after the anchor. I did not
    start that: it changes constants fixed outside the runs, which is the user's to
    agree, and it would not have fitted in the time left.
28. **The thin-top layers with the working set, at 10,242 cells: the jets' speeds are
    right there too; the heat carried poleward is not mended by the layers.** Three years
    from a cold start with the sea prescribed, constants not refitted for those layers
    (O-62 has the table beside the working layers and O-73's switch). Jets 28.0 m/s at
    53.7° S and 24.8 at 46.4° N (observed 28.0 at 49.5°, 24.7 at 36.9°), pressure map 4.38
    hPa, land map 3.10 K, rain map 0.737: as good as the switch or better on every map,
    without its loss of transport (4.29 PW at 40° N against 3.87 with the switch and 4.24
    without). But the transport stays 21 to 32% under the observed, so row 14's cause is
    not the jets' speed, as I had it; the row's "limited by the layers" is too strong.
    Costs on these layers, unrefitted: sensible heat 10.5 W/m² (14.6), rain 3.43 mm/day
    (3.27). My lean for the layers, for the user to decide: the thin top, anchored after
    O-75's hole is mended, over the working layers with the switch. The same coupled
    (06:53 to 07:31; radiation not anchored on these layers, so no verdict on them): the
    globe +1.4 K, the Arctic Ocean +6.3 with autumn 11 to 14 K too warm and no summer ice,
    the land map 5.10 K (4.67 on the working layers), the rain map 0.618 (0.556). Every
    coupled run tonight that mends the Arctic's winter ends with a warm autumn and no
    summer ice, so row 6 (the summer melt) looks like the Arctic's next fault.
29. **Wrap-up at the end of the budget (07:50).** Nothing is running. Adopted tonight, for
    review: `surface_layer.top_profile` only (decision 17; one commit to revert, b9c0ed7).
    Built and left off in `dev`: `radiation.sun_angle`, `moisture.clouds.inversion_cover`,
    `radiation.top_interface_profile`. Built and not merged:
    `moisture.convection_entrainment` (branch `convection-entrainment`). Defaults and
    pinned tests are unchanged; nothing is pushed. The user's to decide, in the order I
    would take them: (1) mending the humidity reference and redoing the anchor (O-75,
    decision 27); (2) the layers (decisions 24, 26 and 28), best decided with (1) so the
    anchor is redone once; (3) decision 17, keep or revert; (4) the exit rule (draft
    above); (5) the switch of defaults. Not done: the cause of the loss at the top (row
    9), the heat carried poleward (row 14), the tests the review asked for (decision 25),
    the bottom threshold's bound (O-75's test), and EARTH.md's row for the seasonal range
    of northern land, whose figures I could not trace to a scorecard.
