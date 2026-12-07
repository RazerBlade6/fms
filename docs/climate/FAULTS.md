# What is wrong with Earth in the model

Every fault of the model's Earth that is known to be present, ranked by what the maps need
(surface temperature, rain, seasons, ice, winds). The scorecard is [EARTH.md](EARTH.md);
the findings behind each fault are the entries of [OBSERVATIONS.md](OBSERVATIONS.md) it
cites.

**How the list is worked.** One turn takes the highest fault with a traceable cause,
changes one mechanism, tests it alone and, if it is adopted, reruns the chain
(`scripts/earth_chain.py`). A mechanism is anchored on an observation outside the fit; a
constant that a fit puts on its bound is compensating for something else (O-63). New
mechanisms stay off by default until adopted.

**State**

- **M2.16 closed on 2026-11-28** by the exit rule below. This is the list of faults the
  model carries out of M2.
- **The model:** the defaults of 2026-11-28 (O-89), six layers, judged at 10,242 cells.
  `reference/earth/pinned-2026-11-28.params` with the tag `m2.16-pin-2026-11-28` is the
  same model.
- **Figures:** 10,242 cells unless marked. "Sea prescribed" is year 3 of a run with the
  sea and its ice held at the observed; "coupled" is year 9. A difference (+1.7 K) is the
  model less the observed. A figure with a date was not re-measured on these defaults.
- **Numbers:** a fault keeps its number. 11 (the feedback to warming), 12 (the global
  cloud cover) and 15 (the coupled planet too cold outside the south) were mended by the
  defaults of 2026-11-28 and are gone from the list.
- **Left open at the close:**
  - The top layer's constant stays 0.926; a refit at 10,242 cells is untested (fault 10).
  - The clear sky's downward-longwave reference: 311.0 or 318.2 W/m² (fault 21).
  - Carried over, under "Later" in [ROADMAP.md](ROADMAP.md): the coupled ocean's stage
    (fault 1); the no-tilt, 12-hour and 48-hour aquaplanets and the coupled warming for
    doubled CO₂ at 10,242 cells on these defaults; the scorecard as a test.

## At a glance

- **1. Southern Ocean 8 K too warm, almost no ice.** Accepted as a limit; the ocean's
  stage.
- **2. Arctic winter too cold.** Inside the rule's 6 K, at its edge.
- **3. Too much rain.** 3.21 mm/day against 2.69. Open; the sea's evaporation. Over land
  a subject of M3 step 7's tuning pass.
- **4. Hadley cells weak and narrow.** The strength is accepted as a limit.
- **5. Northern jet 7° to 10° too far north.** Open; the speeds are right.
- **6. Arctic summer ice too little, winter ice too much.** 1.7 to 15.0 M km² against 4.3
  to 13.3. Open.
- **7. Land's regional pattern.** Inside the rule; Tibet, India and the Sahel cold when
  coupled; high ground cold.
- **8. Land gives too little sensible heat, too much latent.** Open; a resistance to
  evaporation is tested coupled (2026-12-04) and with the closures refitted (2026-12-05);
  it is to be adopted with the chain's refit (the user's decision, 2026-12-06).
- **9. Layer 4 is 2.5 K too warm.** Open, without a cause.
- **10. The top layer's shape, and its mean at 10,242 cells.** The shape is a limit; the
  mean is 0.4 K outside its tolerance.
- **13. Hot columns lose too much heat.** Watching; it matters for hot worlds.
- **14. Too little heat carried poleward; the top too flat.** Open; the root of faults 1,
  2, 18 and 19.
- **16. Layers 2 and 3 too dry.** Open, without a cause.
- **17. Longwave cooling falls in the wrong layers.** Open; needs a new mechanism.
- **18. A planet with a 12-hour day freezes its poles.** A known fault, not investigated.
- **19. Beyond 30° the surface absorbs too much sunlight, the tropical sea too little.**
  Its mend freezes the coupled north until fault 14 is mended.
- **20. Deserts too wet: one albedo for all land.** A subject of M3 step 7's tuning pass.
  Arid classes on a third of the observed arid land.
- **21. Downward longwave at the surface: all-sky 5 W/m² over its aim, clear-sky under.**
  Outside the exit rule; the references disagree.
- **22. The rain's seasons: dry summers in mid-latitudes, a dry winter in Siberia.** Open,
  without a cause. A subject of M3 step 7's tuning pass, with fault 23.
- **23. The land's seasons are too flat: winters too mild, by 6 to 10 K in North
  America.** Open; the winter's pressure pattern is wrong, its root not traced. Terrain
  smoothing is a lever noted for M3 step 7.
- **24. Tibet carries an ice sheet.** Seeded at the start. A world's own ice (its
  bedrock relief) leaves the plateau bare: built at M3 step 7.5, off by default; to be
  adopted with the resistance (fault 8).
- **25. The surface air temperature is not a 2 m temperature.** Open; it is also what the
  surface's exchange feels. The maps read a diagnosed 2 m temperature (M3 step 9), which
  halves the ice sheets' excess and shows the warm lands 2 K too cold.

## The faults

### 1. Southern Ocean too warm, almost no ice there

- **Now (coupled):** 282.9 K against 274.9 observed. 50° to 70° S is 7 to 9 K too warm in
  every month. Ice 0.1 to 0.6 M km² against 2.4 to 14.5. Antarctica south of 60° S +6.3 K.
- **Cause:**
  - The ocean's transports (O-47).
  - At 50° to 70° S the planet takes in 30 to 37 W/m² too much at the top, from too
    little cloud (2026-11-23; O-70, O-71).
- **Tested:** `radiation.sun_angle` takes 2 K off, and freezes the north (fault 19).
  `moisture.clouds.inversion_cover` is built and off.
- **State:** accepted as a limit by the exit rule; it goes to the ocean's stage.
- **Entries:** O-47, O-70, O-71.

### 2. Arctic winter too cold

- **Now (coupled, north of 70° N, against ERA5):** the worst month is −4.6 K on the mean
  of years 5 to 9 (late February to late March); single years reach −5.6 to −6.1 K. At
  2,562 cells: −5.4 K on that mean, −10.2 K in year 9.
- **Cause:**
  - Too little heat and moisture arrives (fault 14): the atmosphere brings 1.10 to 1.27 PW
    across 70° N against about 1.5 (Serreze et al. 2007; measured 2026-11-25).
  - From October to February the surface gets 14 to 26 W/m² too little longwave from
    above, against CERES (O-87).
- **The reference is soft:** ERA5's ice surface is 5 to 10 K too warm in clear, cold
  winter conditions (Batrak & Müller 2019; O-85).
- **Noise:** two runs of one set differ by 3 K in one year's worst month, so the rule
  reads the mean of years 5 to 9 (O-84).
- **Tested:** brighter bare ice makes the winter colder (fault 6).
- **State:** inside the exit rule's 6 K, at its edge.
- **Entries:** O-69, O-83, O-84, O-85, O-87.

### 3. Too much rain, most of all at 20° to 30°

- **Now (sea prescribed):** 3.21 mm/day against 2.69 (GPCP). At 20° to 30°: 2.76 against
  1.91. Within 10° of the equator: 5.31 against 4.54. Land 2.67 against 2.16; sea 3.42
  against 2.91. Coupled: 3.12.
- **Cause:**
  - The sea evaporates too much: 3.62 mm/day against 3.08 to 3.37 observed (O-88). Latent
    heat is 92.8 W/m² against 82.0 (fault 8).
  - Land returns 84% of its rain to the air where 61% is observed (Rodell et al. 2015;
    2026-11-26), and imports half the observed water.
  - The Hadley cells (fault 4).
- **Tested and rejected:**
  - `land.critical_wetness` at 1.0, 1.5 and 3.0: the share of land's rain evaporated goes
    0.84, 0.82, 0.79. The soil is not the lever (O-86).
  - `land.surface_resistance` at 70 s/m is tested and not adopted (fault 8): coupled, the
    globe's rain goes from 3.15 to 3.05 mm/day and the land's from 2.75 to 2.54.
  - `surface_layer.wetness_on_saturation`: a small step (land's evaporation 2.10 to 2.00
    mm/day).
- **What moved it:** the surface air's humidity (O-86) took it from 3.34 to 2.98; the
  calm-air wind of 4 m/s over the sea (O-88) brought back 0.2.
- **Over land (the reference run of 2026-12-03, against ERA5's 1991 to 2020):** North
  America 2.9 mm/day against 2.2, Europe 2.6 against 2.1, the Middle East and Arabia 1.6
  against 0.7, Africa 2.7 against 1.9, Asia 2.8 against 2.4, Australia 3.0 against 1.2;
  South America 4.4 against 4.8. At 30° to 60° the land at 1,000 to 2,000 m gets 1.8 times
  the observed.
- **The other sign:** equatorial land is too dry. The maritime continent gets 5.5 to 6.2
  mm/day against 9.0, the Amazon 5.1 against 6.7 coupled, the Congo 3.8 to 4.1 against
  4.4.
- **Priority:** subjects of M3 step 7's tuning pass (the user's decisions, 2026-12-03 and
  2026-12-04): the land's rain through the resistance (fault 8), the dry belts through
  the land's albedo (fault 20), equatorial land's rain by diagnosis.
- **State:** open.
- **Entries:** O-22, O-24, O-85, O-86, O-88, O-91, O-112.

### 4. Hadley cells weak and narrow

- **Now (sea prescribed):** strength 67 and 41 × 10⁹ kg/s (south, north) against 84 and
  75, read at σ 0.4. Edges 27.6° S and 28.1° N against 31.7° and 32.5°.
- **Now (coupled):** strength 36 and 59; edges 24.7° S and 27.9° N.
- **Cause:**
  - The width: in part layer 4's warmth (fault 9). With O-73's switch the edges reached
    28.5° and 31° (2026-11-24).
  - The strength: not investigated.
- **State:** the strength is accepted as a limit by the exit rule.
- **Entries:** O-50, O-73.

### 5. Northern jet too far north

- **Now (sea prescribed):** the northern upper jet is at 47.1° N (44.2° at 2,562 cells)
  against 36.9°. The speeds are on the observed: 27.5 and 23.8 m/s against 28.0 and 24.7.
- **Now (coupled):** 24.9 and 20.0 m/s; the southern jet at 34.5° S against 49.5°.
- **On the aquaplanets:**
  - The upper wind is a broad plateau from about 37° to 50°, with its maximum at 43° to
    47° (O-82). On the defaults the reference's jets are at 45.9° N and 46.6° S at 10,242
    cells, where the check's band ends at 45° (O-89).
  - With a 48-hour day the jets sit at 42.1° N and 41.4° S against the reference's 40.9°
    and 42.2°, where the check asks for 5° further poleward (2,562 cells, 2026-11-27).
  - With the sea fixed the upper jet does not move with the day's length (34.8° at 24
    hours, 33.0° at 12); the surface westerlies do, by 1.8° and 2.8° (O-89).
- **Cause:** layer 4's warmth poleward of 30° (fault 9): on 2026-11-24, 10° of the 15°
  then missing went with O-73's switch. Reading, untested: the jet sits at the Hadley
  cell's edge and has no room to move.
- **Mended:** the speeds, by the thin top layer (O-62) and the shortwave's pressure path
  (O-78).
- **State:** open; listed as a known fault of the aquaplanets.
- **Entries:** O-62, O-73, O-78, O-82, O-89.

### 6. Arctic summer ice too little, winter ice too much

- **Now (coupled, years 5 to 9):** least 1.7 to 3.2 M km² against 4.3; most 15.0 to 15.7
  against 13.3. Month 8 (late October to late November) is +3.4 K on the five-year mean.
  The ice is 1.6 m thick at winter's end. At 2,562 cells, year 9: 3.7 to 13.6 M km².
- **Cause (the heat budget of the cap north of 70° with the ice held at the observed,
  2026-11-25; O-83):**
  - Snow on the ice was too dark. Mended: `ocean.ice.snow_albedo` 0.80, CERES's clear-sky
    value over pure sea ice.
  - Cloud traps too much longwave at the top: the longwave cloud effect is 33 to 44 W/m²
    against CERES's 8 to 17. At the surface the cloud adds about what is measured (O-85).
  - Warm air over the ice in winter: 13 to 18 W/m² of heat goes down onto the surface.
  - Bare ice is 0.48 with no ponds; from late June to late September pure ice stays 0.06
    to 0.09 too dark against CERES.
- **Tested and rejected:** bare ice at 0.55 (`ocean.ice.albedo_limit` 0.653, 0.355): least
  ice 4.7 M km², but the most is 16.3 and the worst winter month −5.1 K; the globe does
  not move (2026-11-26, O-86).
- **Candidates, untested:** the coupled snow's amount and early melt (70 to 79 kg/m² at
  winter's end against 110 measured, Warren et al. 1999); land's snow albedo (0.65); the
  high cloud sheet over the cap.
- **State:** eased (the summer ice was 0.0 before the snow's 0.80). Open.
- **Entries:** O-36, O-38, O-83, O-84, O-85, O-86.

### 7. Land's regional pattern

- **Now:** the land map's error is 2.87 K with the sea prescribed and 4.10 K coupled (the
  rule: at most 4.5).
- **Where (sea prescribed):** Greenland +2.7 K, Tibet −1.7, the Sahel −1.5, India −1.4. At
  2,562 cells Tibet is +5.5 K.
- **Where (coupled):** Tibet −5.8 K, India −3.9, the Sahel −3.5, South-East Asia −2.2.
  30° S to 30° N is 1.3 to 1.7 K too cold in every month. East China's coldest month is
  5.0 K too cold and South-East Asia's 2.4 K (air temperature against ERA5, the reference
  run); neither with the sea prescribed.
- **The skin (coupled, year 12, against ERA5's own skin at the model's height):** the land
  at 30° S to 30° N is 2.6 to 2.7 K too cold, at 30° to 50° N 2.1 K, Australia 4.1 K; all
  ice-free land 1.6 K. Canada at 50° to 70° N is 3.1 K too warm. The 2 m air is 2.0 to
  2.1 K too cold at 30° S to 30° N (fault 25).
- **High ground (three-year normals, against ERA5 on the terrain grid):** between 30° S
  and 30° N the land over 3,000 m is 4.8 K too cold coupled and 2.8 K with the sea
  prescribed. Of that, 1.3 K is the downscaling's rate (O-97). Tibet is fault 24.
- **Cause:** the coupled tropics' cold; one albedo for all land (fault 20).
- **State:** inside the rule.
- **Entries:** O-61, O-88, O-112.

### 8. Land gives too little sensible heat and too much latent

- **Now (globe, sea prescribed):** sensible heat 15.4 W/m² against 20.7; latent heat 92.8
  against 82.0 (Wild et al. 2015).
- **Now (all land with its ice sheets, as Wild et al. count it; O-88):** sensible heat
  18.6 W/m² against 32; latent heat 62.2 against 38. Coupled: 16.3 and 63.8.
- **Cause:** the soil bucket has no resistance to evaporation. Land's net radiation is
  near CERES's (91 against 85 W/m² on snow-free land); its split is the fault.
- **Mended:** the surface air took the bottom layer's mean humidity, so evaporation saw
  air too dry. `surface_layer.air_humidity_profile` took the globe's sensible heat from 9
  to 18 W/m² (O-86); with the calm-air wind over the sea it is 15 to 17 (O-88).
- **Tested, not adopted:** `land.surface_resistance` at 70 s/m (FAO-56's reference
  grass), in series with the air's on the vapour leaving snow-free land. It is off by
  default. Figures of 2026-12-04 at 10,242 cells, on ice-free all-land cells where they
  are the land's.
  - **Coupled (twelve years, against the same run without it):**
    - over all land with its ice sheets, latent heat 63.8 to 52.6 W/m² (38) and sensible
      16.3 to 24.3 (32): latent stays 15 over, sensible 8 under;
    - on ice-free land, latent heat 69.0 to 55.5 W/m², sensible 22.9 to 32.4;
    - the land's rain 2.75 to 2.54 mm/day (ERA5: 2.25), the share of it evaporated 0.80
      to 0.73, runoff 0.59 to 0.75 mm/day;
    - the fifty rivers' summed flow 550,000 to 686,000 m³/s (Dai & Trenberth: 670,000);
      the Amazon from 0.30 to 0.37 of the observed, the Congo from 0.16 to 0.35;
    - over 41 gauged basins (35.4 million km²; ERA5's rain on the same cells, Dai &
      Trenberth's flow at the stations): evaporation 2.57 to 2.13 mm/day (2.12), rain
      3.20 to 2.93 (3.32), the share evaporated 0.80 to 0.73 (0.64). There the
      evaporation is the observed and the rain is 12% short (fault 3);
    - the land 0.47 K too cold to 0.43 K too warm, its map's error 4.06 to 3.87 K; the
      land's skin at 30° S to 30° N from 2.6 to 2.7 K too cold to 1.5 to 1.9 K (fault 7);
    - the same Köppen class as ERA5 on 44.4 to 47.5% of the land, as Peel et al. on 40.5
      to 40.8% (under two points is no gain, O-93).
  - **Its costs, coupled:**
    - the globe 0.71 to 1.08 K too warm; cloud cover 0.655 to 0.637 (0.674);
    - Greenland 3.0 to 5.4 K too warm; the 2 m air of Canada at 50° to 70° N 2.6 to
      4.0 K too warm and of the US east of the Rockies 1.0 to 2.8 K;
    - the Arctic's ice at its least 2.4 to 1.3 million km² (4.3; fault 6);
    - the Amazon's rain 5.2 to 4.5 mm/day (7.0);
    - rivers already over go further: at the mouth the Niger from 2.1 to 3.6 times the
      observed, the Zambeze 2.1 to 4.3, the Paraná 1.5 to 2.1;
    - the Great Lakes stop spilling, and Chad's closed lake grows from 86,000 to
      247,000 km²; Turpan's shrinks from 276,000 to 45,000 km² (O-120).
  - **Sea prescribed (three years):** latent heat 66.5 to 55.5 W/m², sensible 26.0 to
    33.4; the land's rain 2.67 to 2.44 mm/day; the rivers' flow 574,000 to 659,000 m³/s.
    The land warms from 0.14 to 0.55 K too warm and its map's error rises from 2.73 to
    2.97 K; the Amazon's 2 m air goes from 0.2 to 1.5 K too warm. The classes' score
    does not move beyond its noise (48.4 to 47.4% against ERA5).
  - **The turned Earth (coupled, twelve years):** the land's rain 3.01 to 2.72 mm/day,
    the share of it evaporated 0.77 to 0.68, latent heat 66.5 to 52.6 W/m², sensible
    27.3 to 37.3; the arid classes from 15.8 to 21.3% of the land; the globe 0.43 K
    warmer.
  - **At 2,562 cells, coupled, 0, 70 and 140 s/m:** the land's rain 2.79, 2.58 and
    2.43 mm/day; latent heat 66, 54 and 48 W/m²; the rivers' flow 547,000, 704,000 and
    837,000 m³/s; the same class as ERA5 on 43.1, 47.1 and 47.0%.
  - **Doubled CO₂ (2,562 cells), without it and with it:** the forcing with the sea
    prescribed 3.87 ± 0.03 and 3.82 ± 0.11 W/m², the feedback 1.74 W/m² per K both; the
    coupled warming 3.17 and 2.69 K.
  - **The targets kept from M2.16, sea prescribed (O-106):** at 10,242 cells the land's
    temperature leaves its tolerance (0.55 K over its aim, 0.5 allowed). At 2,562 cells
    three leave theirs: the land's temperature (0.2 to 0.7 K over), absorbed sunlight
    (241.9 to 243.0 W/m²) and the shortwave cloud effect (−45.2 to −44.2 W/m²).
  - **With the closures refitted (a trial of 2026-12-05; no default changed):** the fit
    is aimed at the default model's own values of its thirteen targets, so that it puts
    back what the resistance moved and nothing else. It takes
    `moisture.clouds.convective` from 0.047 to 0.245 and the other seven closures by 1 to
    4%. A second fit, aimed at the template's values, reaches the same targets by other
    constants; its long runs are in O-122. Each figure below: the resistance alone,
    then refitted by the first.
    - **Sea prescribed, 2,562 cells (three members):** absorbed sunlight 243.0 to
      242.0 W/m² and the shortwave cloud effect −44.2 to −45.0, back inside their
      tolerances; the land's temperature 283.14 to 283.07 K, still out; the net at the
      top −0.29 to −0.75 W/m², out; the forcing of doubled CO₂ 3.82 to 3.80 W/m², the
      feedback 1.74 to 1.76 W/m² per K.
    - **Sea prescribed, 10,242 cells:** absorbed sunlight 242.1 to 241.1 W/m², the
      shortwave cloud effect −44.7 to −45.6, the net at the top +0.15 to −0.31; the land
      stays 0.55 K over its aim.
    - **Coupled:** the globe 1.08 to 0.60 K too warm (0.71 without the resistance) and
      the land +0.43 to −0.14 K; the Arctic's ice at its least 1.3 to 1.8 million km²;
      the 2 m air of Canada at 50° to 70° N 4.0 to 2.9 K too warm. The water keeps its
      gains: the rivers' flow 686,000 to 664,000 m³/s, the share of the rain evaporated
      0.73 both ways, the same class as ERA5 on 47.5 to 47.4% and as Peel et al. on 40.8
      to 41.5%.
    - **Its costs, coupled:** the tropical sea 0.6 to 1.1 K too cold (the exit rule
      allows 1.5); the shortwave cloud effect −48.1 to −49.5 W/m² (−45.7), its map's
      correlation 0.57 to 0.52; the rain map's correlation 0.61 to 0.58 (the rule's floor
      is 0.55); the Amazon's rain 4.5 to 4.2 mm/day (7.0); the Great Lakes still do not
      spill.
    - **The turned Earth (coupled):** the globe's 0.43 K of warming goes to 0.03 K; the
      land's rain 2.72 to 2.68 mm/day; the arid classes 21.3 to 21.9% of the land.
    - **Doubled CO₂, coupled at 2,562 cells:** the warming 2.69 to 3.04 K (3.17 without
      the resistance).
    - **What the fit does not reach:** the land's cloud. Its shortwave cloud effect goes
      from −28.7 to −26.4 W/m² with the resistance and back to −27.6 refitted (CERES:
      −33.8); the sea's is made stronger in its place (−52.0, −51.5, −52.2).
  - **The biomes get wetter while the classes get drier (O-104):** deserts and xeric
    shrubland go from 22 to 14% of Earth's land and temperate forest from 13.5 to 22%.
  - **As the default** it changes two tests that assert a default of 0 and the pinned
    results of four more; no invariant fails and the slow test tier passes.
  - **What it does not move:** Australia's rain (3.0 mm/day against 1.2) and the arid
    classes' share (11 to 12% against 26%). A reading, not traced: the dry belts' rain
    is brought in from the sea (faults 3, 4 and 20).
  - An earlier test (2026-11-28, sea prescribed) warmed the land 0.75 K, out of its
    tolerance; land's radiation was then about 10 W/m² over CERES's (faults 19 and 21).
- **Tested and rejected:** `land.critical_wetness`: not the lever (fault 3).
- **State:** open. Whether the resistance is adopted is decided together with Tibet's
  seed rule (fault 24), once that is measured (the user's decision, 2026-12-04).
- **Entries:** O-61, O-85, O-86, O-88.

### 9. Layer 4 too warm

- **Now (sea prescribed, against NCEP):** layer 4 (σ 0.4 to 0.6) +2.5 K; layer 2 +0.9;
  layer 3 +0.4; layers 5 and 6 −0.4 and −0.7. Coupled, layer 4 is +0.6 K on a colder
  planet.
- **Where:** poleward of 30° (2.3 to 3.7 K before the calm-air wind's split; under 0.5 K
  between 30° S and 30° N).
- **What is known:**
  - Layer 4 does not answer to its own radiative heating: 5.1 W/m² less longwave cooling
    moves it 0.15 K (O-79).
  - None of twelve convection, condensation, re-evaporation and surface-exchange
    constants moves layers 3 and 4 by more than 0.5 K; the layers' spacing gives 0.5 K
    (O-77).
- **Mended:** the clear sky's loss at the top (266.6 W/m² against 266.0), the net at the
  top (+0.10) and the cold of layers 5 and 6, by the surface air's humidity and the
  calm-air wind (O-86, O-88).
- **Cause:** unknown. Suspects: where the longwave's cooling falls (fault 17); the heat
  not carried poleward (fault 14).
- **State:** open.
- **Entries:** O-77, O-79, O-86, O-88.

### 10. The top layer's shape, and its mean at 10,242 cells

- **Now (the layer above σ 0.125, against NCEP's mass mean, 90° to 60° S through 60° to
  90° N):** −13.5, −6.2, +5.7, −4.1, −15.3 K.
- **The mean:** 211.76 K against 212.63 ± 0.5, out by 0.4. At 2,562 cells, where
  `moisture.stratosphere_factor` was fitted, it is 212.56 K.
- **Sensitivity (10,242 cells, sea prescribed):** 0.921 gives 210.97 K, 0.926 gives
  211.76, 0.9315 gives 212.83; the net at the top falls 0.07 W/m² for each 0.001.
- **Cause:** one layer above σ 0.125, without the stratosphere's circulation.
- **State:** the shape is accepted as a limit. The mean is an open decision: a value near
  0.929 would put both grids inside the tolerance (interpolated, untested) for about 0.2
  W/m² of net.
- **Entries:** O-60, O-73, O-89.

### 13. Hot columns lose too much heat

- **Now:** 350 W/m² at 330 K, after stalling at 261 from 300 to 310 K. Line by line
  (Goldblatt et al. 2013) gives 292 to 298 at 330 K and 276 at 310 K.
- **Cause:** the single top layer warms with the surface.
- **State:** watching; accepted as a limit by the exit rule. It matters for hot worlds.
- **Entries:** O-65.

### 14. Too little heat carried poleward; the top of the atmosphere too flat

- **Now (coupled, the atmosphere):** 3.40 PW north at 40° N against 5.44 (CERES with
  NCEP).
- **Sea prescribed (2026-11-24):** 3.98 PW at 40° N and 3.99 at 30° S against 5.44 and
  5.93.
- **Net at the top (2026-11-23):** −8 to −25 W/m² in the tropics, +14 to +35 beyond 50°,
  against 0.
- **Cause:**
  - The winds, limited by the layers (O-50), which drive the ocean's share too (O-43).
  - Cloud sits in the wrong places (O-71).
  - Not the jets' speed: with the jets on their observed speeds it is still 21% to 32%
    low (O-62).
- **What waits on it:** the sunlight absorbed in excess beyond 30° stands in for the heat
  not carried there, so `radiation.sun_angle` and `moisture.clouds.inversion_cover` stay
  off (fault 19).
- **State:** open, not diagnosed further.
- **Entries:** O-43, O-50, O-70, O-71, O-89.

### 16. Layers 2 and 3 too dry

- **Now (sea prescribed):** 0.044 and 0.269 g/kg against 0.058 and 0.328 (NCEP, extended
  above 300 hPa): 0.77 and 0.82 of NCEP's. Coupled: 0.033 and 0.221.
- **Where:** layer 2 holds 0.56 and 0.57 of NCEP's at 30° to 60° S and N, and about all of
  it between 30° S and 30° N.
- **What is known:** the thresholds' fit runs its top threshold towards the upper bound
  trying to moisten them, which is a sign of compensation (O-86).
- **Cause:** unknown.
- **State:** open.
- **Entries:** O-68, O-75, O-86.

### 17. Longwave cooling falls in the wrong layers

- **Now (a saturated column at 290 K, against line by line, Goldblatt et al. 2013;
  `scripts/line_by_line_check.py`):** on the six layers layer 2 cools −0.1 W/m² against
  8.4 and layer 4 cools 65.2 against 46.4. Water alone sends 10 to 23 W/m² too much down
  to the surface.
- **Cause:** the water bands' four shares pile the cooling into the layer near 255 K; the
  CO₂ band emits to space from too high. The outgoing longwave itself is within 6 W/m²
  from 260 to 290 K.
- **Tested and rejected:**
  - As a target of the anchor: the fit could not hold it with the observed downward
    longwave (O-76).
  - `radiation.water_rotation` (the rotation band's own strength): it meets line by
    line's cooling offline (RMS 5.9 W/m² against 11.3), but the observed downward
    longwave falls 4.8 W/m² and the loss at the top grows 2.2 (O-79). Built and off.
- **Also:** the constants hold on the six default layers only. The same column's outgoing
  longwave is 8.3 and 11.1 W/m² higher on four and six layers than on two (O-81).
- **State:** open; mending it needs more strengths in the water bands and the CO₂ band.
- **Entries:** O-76, O-79, O-81.

### 18. A planet with a 12-hour day freezes its poles

Not Earth: the reference aquaplanet with its day halved.

- **Now (coupled, year 9; the defaults of 2026-11-24, O-82):** sea ice from about 77°
  (72° at 2,562 cells); poles at 256 to 261 K. The 24-hour reference has no ice and poles
  at 278 K.
- **On the defaults of 2026-11-28:** run at 2,562 cells only, with the top layer's
  constant at 0.921: ice from 65°, poles at 244 K, and the globe 2.2 K colder than its
  reference.
- **Cause:** not investigated; the suspect is fault 14. The atmosphere's own answer to
  rotation is intact: with the sea fixed its Hadley cells are 0.44 and 0.45 of the
  reference's.
- **State:** a known fault.
- **Entries:** O-53, O-82, O-127.

### 19. Beyond 30° the surface absorbs too much sunlight, the tropical sea too little

- **Now (sea prescribed; sunlight absorbed at the surface, model less CERES EBAF):**
  - Sea: 30° S to 30° N −25.1 W/m²; 30° to 60° N +13.7; 30° to 60° S +13.9; north of 60° N
    +19.3.
  - Snow-free land: +2.4 in all; 30° to 60° N +7.1; north of 60° +5.1.
  - All cells: 30° to 60° N +9.4; 60° to 90° N +12.4; the globe −3.4.
- **Cause:** the cloud's shortwave effect is 12 W/m² too strong over the tropical sea and
  5 to 8 too weak from 30° to 60°, and the low sun is reflected no more than the high one.
  It is fault 14's flat top seen at the ground.
- **Tested and rejected:** `radiation.sun_angle` (the beam's path and the reflection
  follow the sun's angle; no refit; 2,562 cells):
  - Sea prescribed: the excess from 30° to 60° N goes +9.9 to +6.0 W/m², north of 60°
    +13.0 to +2.0, the tropical sea −24.9 to −10.2. The net at the top falls to −1.28 W/m²
    and land cools 1.2 K.
  - Coupled: the Arctic Ocean is 13 K too cold, northern ice 10.9 to 18.9 M km², 50° to
    70° N 2 to 10 K too cold in every month.
- **State:** the sun's angle stays off until the heat is carried poleward (fault 14).
- **Entries:** O-70, O-87, O-88, O-89.

### 20. Deserts too wet: one albedo for all land

- **Now (sea prescribed):** the Sahara gets 1.07 mm/day against 0.18; the Sahel 3.05
  against 1.59; Tibet 2.46 against 1.33; India 4.26 against 3.07. Land has one albedo
  (0.24); CERES's clear-sky surface albedo is 0.36 over the Sahara and 0.14 to 0.16 over
  the rain forests.
- **Tested and rejected:** `land.dry_brightening` (snow-free land brightens as its soil
  dries): the Sahara's rain falls 1.78 to 1.10 mm/day, so the lever is real. The soil's
  wetness of the moment is the wrong carrier: the forests stay bright, India loses its
  monsoon and the land map's error rises from 3.3 to 3.8 K. On an unmerged branch.
- **Built, off by default (step 7.7):** `land.dry_brightening` with the year's mean
  wetness as the carrier, anchored on CERES (0.207 brighter at a wetness of 0, none from
  0.40). Measured with nothing refitted (O-126):
  - The Sahara's rain falls from 1.11 to 0.41 mm/day (sea prescribed), and the arid
    classes grow from 13 to 17% of the land (coupled).
  - Snow-free land is then too bright (0.28 against CERES's 0.19), the coupled globe
    cools 0.7 K and India's rain halves.
- **In classes (the reference run, against Peel et al.'s map):** arid classes cover 11% of
  the land against 30%. Australia has them on 1.5% of its land against 78%, North America
  on 0.2% against 15%, South America on 0.9% against 15%, Asia on 8% against 24%, Africa
  on 31% against 57%. Hot desert is found on 30% of its area and cold desert on 3%.
- **Cause (reading, untested):** land's albedo follows its vegetation, a slow state. M3
  plans vegetation as an output; this says its albedo should feed back.
- **State:** open. A subject of M3 step 7's tuning pass: a land albedo that follows the
  year's mean wetness (the user's decision, 2026-12-04). Built and measured; not adopted.
- **Entries:** O-88, O-90, O-112, O-126.

### 21. Downward longwave at the surface: all-sky over its aim, clear-sky under

- **Now (sea prescribed):** all-sky 346.7 W/m² against 341.5 ± 2 (Wild et al. 2015, from
  stations); CERES EBAF-Surface computes 346.4. Clear-sky 305.8 against 311.0 (NCEP) or
  318.2 (CERES).
- **So:** cloud adds 40.9 W/m² in the model, against 30.5 (Wild less NCEP) or 28.2
  (CERES). The clear sky sends too little down and cloud covers for it.
- **What moved it:** the calm-air wind of 4 m/s over the sea warmed and moistened the
  lower air: the clear-sky figure rose from 300.7 to 305.9 W/m² and the all-sky one went
  over its aim (O-88).
- **Tested:**
  - Asked to meet 341.5, the closures' fit removes cloud (cover 0.636 to 0.610): the aim
    and the cloud cover pull against each other (O-88).
  - `radiation.sun_angle` lowers it to 344.0 (fault 19).
- **State:** outside the exit rule's first item. The aim stays 341.5; the clear sky's
  reference is not decided.
- **Entries:** O-66, O-87, O-88.

## On target, to be kept

Checked after every adopted change with `scripts/earth_chain.py`, sea prescribed. Each
line: the aim and tolerance, then the three members' mean at 2,562 cells, then 10,242.

- **Net at the top:** +1.0 ± 1.5 W/m²; −0.32; +0.10.
- **Clear-sky outgoing longwave:** 266.0 ± 1.0 W/m²; 267.7 (out); 266.6.
- **Absorbed sunlight:** 241.4 ± 1.5 W/m²; 242.0; 241.3.
- **Longwave cloud effect:** 25.5 ± 1.5 W/m²; 25.4; 25.4.
- **Shortwave cloud effect:** −45.7 ± 1.0 W/m²; −45.2; −45.6.
- **Cloud cover:** 0.674 ± 0.080; 0.635; 0.637.
- **Land surface temperature:** 282.41 ± 0.50 K; 282.62; 282.46.
- **Precipitable water:** 24.16 ± 1.00 kg/m²; 24.48; 24.79.
- **Forcing of doubled CO₂:** 3.90 ± 0.15 W/m²; 3.76; 3.83.
- **Feedback (aim about 1.7 W/m² per K, no tolerance):** 1.77; 1.65.
- **Out on both grids:** the downward longwave, 341.5 ± 2.0 W/m²; 346.4; 346.7 (fault 21).
- **Out at 10,242 cells:** the top layer, 212.63 ± 0.50 K; 212.56; 211.76 (fault 10).

A rule of thumb for the coupled planet (O-88): with the sea prescribed, each W/m² of net
at the top moves the coupled globe north of 50° S by about 0.6 K, with no error near a net
of +1.0. No fit holds the net, so it is checked at each step of the chain.

## Exit rule

M2.16 was to close when, at 10,242 cells on the defaults, the items below held. It was
closed on 2026-11-28, ahead of the deadline, with the state each item gives.

1. **Sea prescribed:** the targets above are inside their tolerances and the net at the
   top is within 1.5 W/m² of +1.0. _Now: met but for faults 21 and 10._
2. **Coupled, year 9:** the globe north of 50° S within 1 K; land and the tropical ocean
   within 1.5 K; the land map's error at most 4.5 K; the rain map's correlation at least
   0.55; no season of the Arctic or of northern land more than 6 K off, the Arctic's
   months read on the mean of years 5 to 9. _Now: met (−0.44 K, −0.53 K, −0.93 K, 4.10 K,
   0.60, −4.6 K)._
3. **Accepted as limits, written up and not mended in M2.16:** the Southern Ocean and its
   ice (fault 1), the top layer's shape (fault 10), hot columns (fault 13), the Hadley
   cells' strength (fault 4).
4. **The rechecks pass:** the aquaplanets, two other rotation rates, and doubled CO₂ with
   a coupled warming of 2 to 4.5 K. _Now: accepted as passing on 2026-11-25 with faults 5
   and 18 listed (O-82). On the defaults of 2026-11-28 the slow test tier passes and the
   reference aquaplanet passes 20 of 22 measures at 10,242 cells, missing on the jets'
   latitude (fault 5); the other planets and the coupled doubled CO₂ are not rerun at
   10,242 cells (O-89)._
5. **At the deadline (2026-12-02)** whatever is still outside 1 and 2 is listed in
   EARTH.md as a known fault, and mechanisms not adopted stay off. _Applied at the close:
   faults 21 and 10 are listed; `radiation.sun_angle`, `moisture.clouds.inversion_cover`,
   `radiation.water_rotation` and `radiation.top_interface_profile` stay off._

### 22. The rain's seasons: dry summers in mid-latitudes, a dry winter in Siberia

- **Now (the reference run, against Peel et al.'s map):** dry-summer classes (Cs, Ds)
  cover 11% of the land against 3% and are right on 1 to 15% of it. Europe has them on 16%
  of its land, where cold and humid Dfb is observed.
- **Siberia:** dry-winter Dwc covers 4.4% of the land and is right on 18%. The winter's
  rain there is half the observed (O-90).
- **Dry seasons are not dry (against ERA5, both runs):** India's winter gets 1.6 to 1.9
  mm/day against 0.4, South-East Asia's 2.6 to 3.6 against 1.1, northern Australia's dry
  season 0.8 to 0.9 against 0.07. The Sahel's rains begin three months early.
- **Cold-season rain:** western and boreal North America get about twice the observed from
  December to March.
- **Cause:** not traced. The classes compare the driest and wettest months of the two
  halves of the year, so an excess in one season makes the other read as dry.
- **State:** open.
- **Entries:** O-90, O-112.

### 23. The land's seasons are too flat: winters too mild, worst in North America

- **Now (air temperature against ERA5, land under 1,000 m; coupled is the reference run,
  the prescribed sea three-year normals):**
  - North America east of the Rockies, 42° to 52° N: the coldest month is 6 to 10 K too
    warm coupled and 6 to 9 K with the sea prescribed.
  - Eurasia, 48° to 58° N: the excess grows eastward, from 1 K at 5° to 20° E to 5.4 K at
    50° to 90° E (3.4 K prescribed).
  - All land at 30° to 60°: 2.4 to 4.3 K coupled, 1.3 to 3.1 K prescribed.
- **The range:** boreal Canada's yearly range is 21 to 24 K against 34. North of 45° N
  the land's range is 4 to 5 K short, and its cycle peaks 6 to 15 days late. No land has
  a month under −38 °C.
- **Summers:** with the sea prescribed the warmest month is 2 to 4 K too warm in the
  continents' interiors; coupled it is 2 K too cool at 15° to 45° N, under northern seas
  1 to 2 K too cold.
- **In classes:** temperate where cold is observed. Cfb for Dfb on 5% of Europe, Cfa for
  Dfa on 3% of North America; cold classes cover 51% of Europe against 69%.
- **Traced (2026-12-03, the sea prescribed unless said):**
  - **The warmth is the skin's too.** Boreal Canada's skin is 8 to 9 K too warm in winter
    at 2,562 cells. The diagnostic (fault 25) adds 1.5 K to the air's there, 2 K in
    Eurasia, and 5 to 7 K in East Siberia, whose skin is not too warm.
  - **The winter's pressure pattern is wrong** in each of six winters looked at, on both
    grids and with either sea. Western Canada is 8 to 13 hPa too low, the Aleutian low 3
    to 9 hPa and the Icelandic low 5 to 11 hPa too shallow, the Siberian high 3 to 10 hPa
    too strong.
  - **Pacific air crosses the continent.** The surface wind over western Canada is 3 to
    4 m/s from the west against 0.6. At 45° to 60° N the winter's zonal-mean wind is
    2.8 m/s against 1.4 (coupled). Canada's and the interior's winter precipitation is
    twice the observed.
  - **No winter inversion.** At 60° to 70° N the bottom layer is 1.4 K colder than the
    skin where it is observed 4.3 K warmer (coupled, zonal means against NCEP and ERA5).
    The bottom layer itself is 3 to 5 K too cold at 50° to 70° N in winter.
- **Tested:**
  - **The barrier is a part of it.** With no smoothing the Rockies' crest rises from
    1,620 to 1,940 m at 10,242 cells (ERA5: 2,520 m). Boreal Canada's winter excess falls
    from 8.4 to 9.1 K to 6.0 K and the interior's from 7.3 to 6.4 K. At 2,562 cells
    (1,240 to 1,710 m) both fall by 1 to 2 K. The pressure pattern stays.
  - **The soil's slab is not.** At 0.3 m in place of 1 m nothing moves.
  - **The surface air's profile** at 2 K/km in place of 6.5 takes 2 to 3 K off the air's
    excess, mostly as the diagnostic's own shift. It deepens Canada's low to 11 hPa and
    raises the globe's rain from 3.18 to 3.41 mm/day.
- **Cause:** the winter's circulation; its root is not traced. The northern jet stands 7°
  to 10° too far north (fault 5).
- **For M3 step 7's tuning pass (the user's decisions, 2026-12-03 and 2026-12-04):** a
  subject with fault 22, diagnosed first. Terrain smoothing is the lever noted; its cost
  on the surface winds is measured before it is tested.
- **State:** open.
- **Entries:** O-112, O-114.

### 24. Tibet carries an ice sheet

- **Now (10,242 cells, over 3,000 m at 27° to 40° N, 75° to 104° E: 2.59 million km²; the
  maps' 2 m temperature against ERA5's):**
  - 23 of the plateau's 48 climate cells over 3,000 m are ice sheets in the reference run,
    12 with the sea prescribed.
  - The warmest month is 9.3 K too cold coupled and 7.0 K with the sea prescribed (ERA5:
    +8.1 °C); the year is 6.6 K too cold coupled.
  - The classes agree with ERA5's on 20% of the plateau's area coupled and 28% with the
    sea prescribed. The albedo is 0.59 coupled.
- **Cause:**
  - Land that starts below 267 K starts as a sheet (O-39), and the start temperature falls
    with height. The two cells so seeded at 2,562 cells melt; at 10,242 cells the rule
    seeds 40 of the 48 and about half stay.
  - With nothing seeded the model grows no sheet there.
- **The mend (M3 step 7.5, off by default; the user's decisions of 2026-12-05):** a world
  gives its own starting land ice by its bedrock relief (`bedrock`, DESIGN.md); Earth's
  comes from ETOPO 2022's bedrock file. Coupled, defaults against the bedrock's ice:
  - Sheets on the plateau 23 against 0; Antarctica's 265 against 266, Greenland's 37
    against 34 (ERA5's frost climate on the model grid: 271, 34, none on Tibet).
  - Warmest month 9.3 against 4.1 K too cold; the year 6.6 against 2.8 K.
  - Classes like ERA5's on 20 against 66% of the plateau; albedo 0.59 against 0.38.
  - India's year 2.9 against 2.3 K too cold; its wettest four months' rain 6.6 against
    6.5 mm/day: no change of the monsoon's rain is seen.
  - Land at 30° to 50° N, the year: 1.7 against 1.2 K too cold.
  - All land's classes like ERA5's 44.4 against 45.1%; like Peel et al.'s 40.5 against
    40.2% (O-124).
  - Scorecard: land map's error 4.06 against 3.78 K; rain map's correlation 0.600 against
    0.619; the globe north of 50° S −0.35 against −0.31 K.
  - The Indus's flow at its mouth, model over observed: 2.02 against 1.40.
  - Sea prescribed: sheets 12 against 0; warmest month 7.0 against 0.8 K too cold; classes
    like ERA5's 28 against 73%; the land map's error 2.73 against 2.84 K.
- **Costs of the mend:**
  - The plateau's rain is 2.78 mm/day coupled and 3.07 with the sea prescribed (ERA5
    2.05), from 1.86 and 1.75.
  - The Arctic's worst month (surface north of 70.3° N less ERA5's skin, mean of the last
    five years) is +6.3 K in autumn against the exit rule's 6 K; on the defaults that month
    is +3.6 K. The spring's cold error, −5.5 K on the defaults, about halves. One run's
    final year differs from its five-year mean by up to 1.5 K in a month.
  - With the sea prescribed the land's temperature is 282.81 K against 282.55 K, nearer the
    edge of the kept target (282.41 ± 0.5). The other kept targets do not move; faults 21
    and 10 stay outside as before.
- **With the resistance at 70 s/m (coupled):**
  - Alone it leaves 22 sheets on the plateau; its warmest month is 8.4 K too cold, its
    classes like ERA5's 26%.
  - With the bedrock's ice: 0 sheets, warmest month 3.0 K too cold, year 1.6 K, classes
    72%, albedo 0.35, rain 2.44 mm/day; all land's classes 49.9% (ERA5), 43.5% (Peel).
  - The Arctic's autumn month is +5.9 K with the resistance and +6.8 K with both; the
    Arctic's least ice 1.25 and 1.00 million km² (observed 4.25; defaults 2.36).
  - The Indus's flow is 2.64 with the resistance and 1.06 with both.
- **Nothing seeded (coupled, `land.ice_sheet_start_temperature=0`):**
  - Tibet has none. The plateau's warmest month is 3.9 K too cold, its classes 67%: as
    with the bedrock.
  - The model glaciates Antarctica by itself (249 of its 271 half-land cells) and only
    Greenland's upper half (17 of 57, all above 1,275 m; the other 40 melt out every
    summer). A seed holds Greenland's lower flank; unseeded it is 4.0 K too warm against
    2.2 K with the rule (O-123).
- **Turned Earth (every run ended cleanly; mass and energy conserved as in the
  reference):**
  - With the rule: 13 sheet cells, all on the turned plateau (4,449 to 4,828 m). Nothing
    seeded: 3, there, grown by themselves.
  - Carrying Earth's ice turned with its terrain (379 land cells start as sheets on its
    tropical plateaus): none of those is a sheet at year 12; its 6 sheets are on the turned
    plateau and grew by themselves. A sheet the climate cannot hold fades.
  - The globe's surface temperature is the same: 290.25, 290.36 and 290.44 K.
- **Priority:** after the resistance and the land's water (the user's decision,
  2026-12-04).
- **State:** open; the mend is built and measured. It is to be adopted, before the
  resistance (fault 8), and `worlds/earth.world` gains the key (the user's decisions of
  2026-12-06); until then it is off.
- **Entries:** O-39, O-113, O-123, O-124, O-125.

### 25. The surface air temperature is not a 2 m temperature

- **Now:** the surface air's field is the lowest layer's mean temperature brought down
  the convective lapse rate, whatever the air's stability. Over the year it stands 9.9 K
  above the skin over Antarctica, 8.7 K over Greenland and 0.8 K on ice-free land. ERA5's
  2 m temperature stands 2.0 K above its skin over Antarctica, 2.8 K over Greenland and
  0.5 K below it on the land north of 60° S.
- **A 2 m temperature is diagnosed for the maps** (M3 step 9), and they read it by
  default; `--climate-temperature surface-air` keeps the old reading. It changes no run.
  On the twelve-year run of 2026-12-04, against ERA5's 2 m temperature on the terrain
  grid, with the surface air's reading in brackets:
  - the land's error is 4.03 K rms (4.86), its coldest month 1.0 K too warm (2.8);
  - Antarctica is 9.4 K too warm (13.6), Greenland 2.2 K (6.0), the land north of 70° N
    2.5 K (5.1), East Siberia's coldest month 0.05 K (3.7);
  - the warm lands are colder: 30° S to 30° N 1.9 to 2.2 K too cold (1.2 to 1.3), 30° to
    50° N 1.7 K (0.7), Tibet 8.2 K (4.9; fault 24).
- **The classes agree a little less with it:** the same class on 44.5% of the land
  against ERA5 (46.0%) and 40.4% against Peel et al. (40.7%). The surface air's excess
  hid a part of the warm lands' cold skin (fault 7).
- **What it leaves:**
  - Over the ice sheets it stands 5.5 K above the skin on Antarctica and 4.6 K on
    Greenland: the exchange it reads is fed by the surface air above. The model holds no
    inversion to bring down (fault 23).
  - Canada's coldest month is 9.8 K too warm (11.0 with the surface air).
- **What still reads the surface air:** the surface's exchange of heat. The scorecard
  reads the skin.
- **State:** open for the exchange; a change to what it feels is not scheduled. The maps
  read the 2 m temperature (the user's decision, 2026-12-04).
- **Entries:** O-114, O-121.
