# Observations, part 2: M3

Limitations, risks and parked ideas of M3 (hydrology, climate and vegetation). Every M3
entry goes here. [OBSERVATIONS.md](OBSERVATIONS.md) holds O-1 to O-89 and stays as it is.

Each entry says what is seen or expected, why it matters and when to revisit, in a few
lines. Numbers continue from O-90 and never change. A resolved entry shrinks to one line.

The entries of 2026-11-29 were written before anything of M3 was built. They are
expectations until the step named in each has measured them.

## What the climate does to the maps

### O-90: The model's Earth has half the observed arid land

_Open; measured at step 3 at 10,242 cells; a candidate for step 7's week. Fault 20. The
coupled scores are the reference run's of 2026-12-03 (twelve years, five-year normals);
the regions' figures and the prescribed sea's are from three-year normals._

- **Score.** The reference run's Köppen classes match ERA5's on 46.0% of the land and its
  first letter on 75.9%. With the sea prescribed: 48 to 50% and 79 to 80%. The climate
  grid's ceiling is 90% and 96% (ERA5 through the same grid).
- **Against Peel et al.'s own map** the reference run scores 40.7% and 69.3%; the
  prescribed sea 41 to 42% and 73%. ERA5 through the same grid scores 70% and 87% there,
  which is what a faultless model would get (O-105).
- **Arid land.** The arid group covers 11% of the land coupled and 14% prescribed, where
  ERA5 has 26.5% and Peel et al.'s map 30%. The Sahara is 56% desert, 33% steppe and 11%
  savanna (all desert in ERA5), on 0.8 to 1.1 mm/day of rain against 0.09. The Sahel is
  78% savanna on 2.3 to 3.0 mm/day against 1.1.
- **Inner Australia** is temperate (Cfa, Cwa, Csa) where desert is observed: 2.3 mm/day
  against 0.76.
- **The excess is the summer's.** The Sahara gets about 3 mm/day in the two months after
  the June solstice where 0.3 is observed, the Sahel 7.6 against 4.2, and inner Australia
  3.4 to 3.7 mm/day in southern summer against 1.1 to 1.9: over land the summer rain
  reaches too far poleward. The dry seasons are near the observed.
- **Elsewhere.** Siberia is Dwc where Dfc is observed: its winter rain is half the
  observed and its summer rain half as much again, which meets the dry-winter rule. India and South-East Asia are partly temperate, their coldest month under 18 °C
  in the coupled run (fault 1). Tibet is frozen (EF) coupled, 3 K too cold (fault 7).
- These are the subtropics' rain (step 7) and the coupled ocean's faults, read as classes.
- Cause of the wet deserts, untested: one albedo for all land. Albedo by vegetation is the
  first slice of the stretch item.

### O-91: Rivers carry less water than observed, and the Amazon a third

_Open; measured at step 5.6 on the reference run's five-year normals (10,242 cells,
coupled); a candidate for step 7's week. Faults 3 and 8._

- The land's runoff is 0.59 mm/day, 31,900 km³ a year: 21% of the land's rain. Dai &
  Trenberth (2002) give 37,288 km³ a year reaching the sea, 35% of the land's rain. The
  land's rain is too high and too much of it evaporates.
- By river, against their flows at the mouth:
  - The Amazon carries 64,000 m³/s of 210,000, on a basin of the right area.
  - The Changjiang carries 1.4 times its flow and the Plata 1.08.
  - The Mississippi carries 1.04 times, with the upper Great Lakes (O-116).
  - The Niger carries 3.3 times, with Lake Chad's overflow and the Sahel's excess rain.
- Of their 50 largest rivers, 9 have a mouth flow within 20% and 15 within 50%
  (`scripts/river_basins.py`). The 50 sum to 408,000 m³/s over the model's 46 mouths
  against 670,000.
  - Starved: the humid tropics and the north's wet rivers. The Congo carries 0.17 of its
    flow, the Orinoco 0.24, the Yenisey 0.37, the Mekong 0.49.
  - Too full: the Indus 2.5 times, the Zambezi 2.4, the Nelson 2.4, the Mackenzie 2.0,
    the Amur 1.8, the Yukon 1.4.
- At 100 m³/s, rivers cover 17% of the land's area and reach the sea at 1,070 mouths.
- One year's normals differ from the five years': the Mississippi's ratio by 0.3, the
  mouths within 20% by three.
- A river threshold or a lake rule fitted to the model's Earth would hide this and be
  wrong on every other world. Thresholds come from outside the model's runoff.

### O-92: Earth with the sea prescribed is not what an imagined world gets

_Resolved 2026-12-03: Earth's reference run for M3 is the coupled one (the user's
decision). The prescribed sea's scores are in O-90._

### O-93: Class boundaries move with the years in the window

_Watching; measured at steps 2.3 and 3. The default run ends with five true-time years and
the window is five (the user's decision, 2026-12-03)._

- A default run has five true-time years after its last ocean jump (years 8 to 12 with
  currents), which the default window, `--normal-years 5`, holds. A window that reaches
  back before the jump is warned of. The first year after a jump is not set apart: in a
  nine-year run monthly zonal means differ between any two adjacent years from 5 to 9 by
  0.5 to 0.8 K and 0.3 to 0.4 mm/day, years 8 and 9 among them.
- That scatter moves cells across thresholds. Two adjacent windows of one coupled Earth at
  2,562 cells give the same Köppen class on 65% of the land at one year, 72% at three, 82%
  at five and 86% at fifteen; the same first letter on 92%, 94%, 97% and 97%; the same
  biome on 75%, 81%, 88% and 90%. At 10,242 cells two three-year windows agree on 76%
  (94%) and on 82% by biome, on the turned Earth as on Earth.
- The score against ERA5 rises with the window: 37% of the land at one year, 44% at
  three, 45% at five, 46 to 47% at fifteen and thirty. The first letter's score does not
  move (75 to 76%). Against Peel et al.'s map the same: 34%, 39%, 40%, and 40 to 41%, the
  first letter 70% throughout.
- So five years settle the first letter and the biome to within a few points of what
  fifteen do, and leave about a fifth of the land's full classes to chance. A change in
  the score under about two points is not a gain.
- The coupled run also drifts in true time: its surface air warms by 0.12 K a decade over
  years 10 to 39 at 2,562 cells, with 0.05 K of scatter about that (O-44). Two windows
  fifteen years apart differ by 0.16 K in the global mean beside their scatter.

### O-112: Where the classes miss: the dry belts, the seasons of the rain, the high ground

_Open; measured on the reference run of 2026-12-03 (coupled, twelve years, five-year
normals, 10,242 cells) against Peel et al.'s map. Faults 3, 7, 20 and 22 to 24._

- **By region** (the same class, the same first letter). ERA5 scores 59 to 82% and 82 to
  95% on the same regions.
  - Antarctica 91% and 100%; Greenland 84% and 98%.
  - North America 45% and 66%; South America 42% and 73%; Africa 39% and 65%.
  - Europe 35% and 72%; Asia 27% and 69%; the Middle East and Arabia 23% and 70%.
  - Australia 18% and 24%.
- **Arid land** is the largest loss in every region: North America 0.2% of its land
  against 15%, South America 0.9% against 15%, Asia 8% against 24%, Africa 31% against
  57%, the Middle East 58% against 83%, Australia 1.5% against 78%.
  - Hot desert is found on 30% of its area, the steppes on a tenth, cold desert on 3%.
  - Where the run does say hot desert, it is right on 99%.
- **The seasons of the rain.** Dry-summer classes (Cs, Ds) cover 11% of the land against
  3% and are right on 1 to 15% of it. Dry-winter Dwc covers 4.4% and is right on 18%
  (Siberia). Fault 22.
- **Winters.** Temperate classes stand where cold ones are observed: Cfb for Dfb on 5% of
  Europe, Cfa for Dfa on 3% of North America. Fault 23.
- **Tropics.** The first letter is right on 88 to 93% of tropical land. Rainforest (Af)
  keeps its class on 46%; the rest is monsoon and savanna.
- **Height.** The same class on 42% of the land under 500 m, 16% at 1,000 to 2,000 m and
  3% over 3,000 m. The map is part of that (O-105): against ERA5 the run scores 44%, 29%
  and 37% on those heights. Tibet is O-113.
- **Latitude.** The weakest belts are 30° to 45° N (20% and 47%) and 15° to 30° S (20%
  and 33%), each with two thirds more rain than observed.

### O-113: Tibet carries an ice sheet at 10,242 cells

_Open; traced on 2026-12-03. A mend is built and measured at step 7.5 (2026-12-06), off by
default; fault 24 holds its figures._

- Land that starts below 267 K starts as an ice sheet (O-39). The start temperature falls
  with height, so the rule seeds the Tibetan plateau. At 2,562 cells it seeds two cells,
  which melt; at 10,242 cells the plateau stands higher and the sheets stay.
- In the reference run 23 of the plateau's 48 climate cells over 3,000 m are sheets in the
  final year, under some 900 to 3,300 kg/m² of snow; with the sea prescribed, 12. No other
  land outside Antarctica and Greenland has one.
- The plateau's albedo is 0.59 coupled. Its warmest month is 9.3 K too cold coupled and
  7.0 K with the sea prescribed (2 m temperature against ERA5's +8.1 °C).
- The plateau's classes match ERA5's on 20% of its area coupled and 28% with the sea
  prescribed.
- **The test:** two cold starts of one year at 10,242 cells, with the rule and with no
  land seeded.
  - The rule seeds 40 of the plateau's 48 cells over 3,000 m.
  - With the seed those cells keep 830 kg/m² of snow through the summer, and their skin
    is at −6.5 °C in the warmest three months (their air at +0.3 °C).
  - Without it they are bare from spring to autumn, their skin at +7.7 °C and their air at
    +7.0 °C; the winter's snow stays under 40 kg/m². ERA5's warmest month there is
    +8.1 °C.
- **No local test of the climate tells Tibet from Greenland.** On bare ground in the first
  unseeded year, the warmest month's air at the median is +9.0 °C over Greenland's seeded
  cells and +6.5 °C over Tibet's. A seed that asked for the cold to outlast the summer
  would drop Greenland before Tibet (O-123).
- **The monsoon (step 7.5, coupled):** India's wettest four months' rain is 6.6 mm/day
  with the rule and 6.5 with a bare plateau: no change is seen. The one-year test's India
  (6.9 with the seed, 8.3 without) is a single year and settles nothing.

### O-114: Gaps beside the rain's amount and the high ground: candidates for step 7

_Open; gathered on 2026-12-03 before step 7's week, against ERA5: the coupled figures are
the reference run's, the prescribed sea's from three-year normals. The first two were
traced that day (faults 23 and 25); the others are not._

- **Decided by the user on 2026-12-03:**
  - A 2 m temperature for the maps alone is roadmap step 9, built before step 7.
  - Terrain smoothing is noted as a lever on the winter for step 7, not scheduled; its
    cost on the surface winds is measured before it is tested.
  - Tibet's seeded ice sheet is step 7's second subject (O-113).
- **Continental winters are too mild, most of all in North America** (fault 23).
  - East of the Rockies at 42° to 52° N the coldest month is 6 to 10 K too warm coupled
    and 6 to 9 K with the sea prescribed.
  - Across Eurasia at 48° to 58° N the excess grows eastward to 5.4 K at 50° to 90° E.
  - Boreal Canada's yearly range is 21 to 24 K against 34. No land has a month under
    −38 °C, where ERA5 has 0.4% of it.
  - Traced: the winter's pressure pattern is wrong, with a low over western Canada and
    Pacific air crossing the continent; the barrier's height is a part (the Rockies' crest
    is 1,620 m in the model against 2,520 m in ERA5, the Andes' 1,570 m against 3,800 m,
    O-30); the soil's slab is not. The pattern's root is open (fault 23).
- **The surface air temperature is not a 2 m temperature** (fault 25). It is the lowest
  layer's mean brought down the convective lapse rate, whatever the air's stability.
  - It stands 9 to 10 K above the skin over Antarctica for most of the year, 7 to 8 K over
    Greenland, and 3 to 4 K at 60° to 75° N in winter.
  - Antarctica's air is 13 K above ERA5's 2 m temperature, where its skin is 6 K too warm
    (fault 1).
  - The classes and the biomes read this field.
- **The seasons over land lag and are flat.** The yearly cycle peaks 6 to 15 days late
  over the northern continents in both runs. Its range is 4 K short north of 45° N.
- **Two errors cancel in the coupled summer.**
  - With the sea prescribed the warmest month is 2 to 4 K too warm in the continents'
    interiors: the US Midwest +3.9 K, eastern Europe +3.6, Central Asia +4.1.
  - Coupled, the northern seas are 1 to 2 K too cold and the warmest month at 15° to
    45° N is 2 K too cool. Land with a warmest month over 22 °C is 57% against 62%, and
    tundra spreads south.
  - Mending the ocean will show the first.
- **East Asia's winter is too cold when coupled:** East China's coldest month by 5.0 K,
  South-East Asia's by 2.4 K. Neither with the sea prescribed (fault 7).
- **Equatorial land is too dry, against the rain's general excess** (fault 3). The
  maritime continent gets 5.5 to 6.2 mm/day against 9.0, the Amazon 5.1 against 6.7
  coupled, the Congo 3.8 to 4.1 against 4.4. A mend that only dries the land worsens it.
- **Dry seasons are not dry** (fault 22). India's winter gets 1.6 to 1.9 mm/day against
  0.4, South-East Asia's 2.6 to 3.6 against 1.1, northern Australia's dry season 0.8 to
  0.9 against 0.07. The Sahel's rains begin three months early. Western and boreal North
  America get about twice the observed rain from December to March.
- **The soil's store empties in the tropical dry season.** The Congo's soil falls from 80%
  of its 150 kg/m² to 9 to 15%, and 91 to 95% of its rain evaporates. So the biome rule
  finds no rainforest where the rain is near the observed (O-104, O-31).
- **Snow.** The northern land's snow outside Greenland covers 37 to 40 million km² at its
  peak and 1 million at its least. No record of snow cover is held to judge it by.

### O-121: What the 2 m air temperature reads, and what it shows

_Open; built at step 9. Earth's figures are from the twelve-year run of 2026-12-04, against
ERA5's 2 m and skin temperatures (fault 25)._

- **It reads the exchange the fluxes used,** between the skin and the surface air taken
  at 10 m. Where the surface air is too warm for its height, over an inversion, half of
  that excess stays: 5.5 K above the skin over Antarctica against ERA5's 2.0.
- **The profile is Geleyn's (1988) with one change:** the neutral term takes the heat's
  own roughness length, as this model's exchange does. The paper uses one length.
- **A cell's normal is its land tile's.** A coastal cell's sea is not in it.
- **Four samples a day,** as the surface air's normal (O-96).
- **On ice-free land it equals the skin over the year** (−0.0 K; ERA5 −0.5 K north of
  60° S). In the tropics it is 0.2 K below the skin against ERA5's 0.9, over Australia 0.4
  against 2.3. A reading, not traced: land that evaporates too much warms less by day
  than the real land does (fault 8).
- **It shows the warm lands' cold more fully than the surface air did** (fault 7), and
  the classes agree a little less with it: 1.1% of the land becomes right against ERA5's
  classes and 2.6% was right before. The largest moves are Cfa to Cfb, Aw to Cwa and the
  hot-summer classes to warm-summer.
- Over the sea it is 1.4 K below the skin.

## Statistics and classification

### O-94: Model months are not calendar months

_Watching; measured at step 3.3 on ERA5._

- A month is a twelfth of the year's days, counted from the March equinox: month 1 is 20
  March to 19 April on Earth, 12 days ahead of April. Köppen's rules and the reference
  maps use calendar months, with April to September as the northern summer. The model's
  halves are months 1 to 6 and 7 to 12.
- ERA5 classified both ways agrees on 93.9% of the land by class and 98.8% by first
  letter. The loss is inside the cold group: the model's months give two points more Dfb
  and 2.4 fewer Dfc, through the count of months above 10 °C.
- The model is scored against ERA5 classified by the model's months, so this is not
  charged to it. Against Peel et al.'s map, which is of calendar months, it is: ERA5 by
  calendar months matches that map on 72.2% of the land and by the model's months on
  70.1% (the first letter on 87% either way).
- On an eccentric orbit equal slices of time are not equal slices of season: months 1 to
  6 are not the half-year between the equinoxes.

### O-95: Köppen's rules are written in Earth's units

_Watching; the choices of step 3.1 are Claude's, for review._

- The thresholds are millimetres per Earth year and per calendar month. Mean rates become
  totals per twelfth of Earth's year on every planet (`koppen::monthly_totals`), so a long
  year does not read as wet nor a short one as dry.
- A year of 20 solar days makes a month 1.7 days long: its mean is weather. The window's
  years (`--normal-years`) are the only averaging; a floor in days is not built.
- Summer is the warmer of the two fixed halves, and a tie takes the first. With no tilt
  the choice is noise; near the equator of a tilted planet there are two summers a year
  and the halves stay fixed. Every finite input gets a class.
- Where Peel et al. are silent: a hottest month of exactly 10 °C is polar, "70% of the
  rain" is at least 70%, and a rainless year takes the threshold 2 MAT + 14, so a rainless
  place is arid down to a mean of −7 °C.
- Another surface pressure or CO₂ changes what a temperature threshold means for plants.
  Not attempted.

### O-96: Statistics kept beside the model must not change the run

_Watching; built at step 2.2. Runoff per cell is built at step 5.3, and rain, snowfall and
evaporation from totals at step 10._

- The monthly normals are kept outside the stepper (`fms_sim::RunNormals`), fed from the
  run's samples. The model's state is the same to the bit whatever the window.
- Restart files gain the `climatology.*` arrays: 9 fields × cells × (1 + 12 × the window's
  years) × 8 bytes, 45 MB at 10,242 cells with the default window of five years. A file
  from before them loads with an empty window, as does one whose rain, snowfall and
  evaporation were sampled. A run split anywhere by a restart gives the same normals as
  one that never stopped; they cross only an exact continuation.
- **Fluxes are summed, states are sampled.** Rain, snowfall, evaporation, runoff and open
  water's evaporation are made from totals the physics sums over every step, so they
  count every kilogram. The temperatures, the soil water and the snow are means of about
  four samples a day. Each month weighs the same, so the annual mean of a sampled field
  differs from the final year's by about 0.001 K.
- Air temperature and rain are the whole cell's, there being one column of air. Soil water
  and snow are the land tile's.
- **Every all-land cell's water balances** (twelve years at 10,242 cells, from the
  restart file's totals): rain and snow less evaporation less runoff is the change of the
  cell's soil water and snow to 4 × 10⁻⁹ kg/m², 1 part in 10¹³ of its rain. That holds
  on each of Earth's 1,554 all-land cells and the turned Earth's 1,517, ice sheets among
  them, with the start's seeded snow counted (O-39).
- On five years of normals the rain less the evaporation less the runoff of an all-land
  cell with no snow is 0.018 mm/day rms on Earth and 0.019 on the turned Earth, 0.2% of
  a cell's rain at the median. The largest is 0.072 and 0.080 mm/day, within the 0.082
  that the bucket's 150 kg/m² allows over the window. Sampled, the rms was 0.17 and 0.16
  (3.4% and 3.1%).
- Made from totals, the three normals give another class on 6.0% of Earth's land and
  7.4% of the turned Earth's; on Earth the commonest moves are between the tropical
  classes. Earth's agreement with ERA5 and Peel et al. does not move (44.4% and 40.5%;
  sampled 44.5% and 40.4%).
- **A cold run's first month misses its first step.** The model takes step 1 as it is
  built, and the totals are first read then, while the normals' clock stands at step 0.
  Month 1 of year 1 is short by that step's water (0.06 kg/m² of evaporation at one cell
  of a test world), for all five summed normals. No default window holds that month.
  It is mended at step 8 (the user's decision, 2026-12-04).
- A month ends on the first sample at or after its end, so months cover unequal spans and
  the yearly mean weighs the twelve equally. Yearly runoff from the normals is therefore
  not exactly the budget's:
  - 1.1% high on a test world with a 20-day year at 162 cells, where a month is 40 steps
    and samples are 6 steps apart. Weighted by each month's span the two agree to 1 part
    in a billion.
  - On Earth at 10,242 cells a month holds about 126 samples; the error is estimated under
    0.2%, not measured.

## The terrain grid

### O-97: Downscaling adds height, not weather

_Watching; measured at step 1.2 on ERA5 (`fms-climate observed`), land, at 10,242 cells._

- **Temperature:** the correction is measured from the height the atmosphere sees
  (smoothed by ten passes and spread over coastal sea, O-30), not from the cell's mean
  height, along the model's own 6.5 K/km (`surface_layer.air_lapse_rate`).
  - It cuts the annual error from 1.37 K to 0.55 K. The best single rate, 5.75 K/km,
    gives 0.52 K.
  - The rate that fits is 4.9 to 5.7 K/km in the tropics, 6.2 to 6.5 in mid-latitudes and
    5.1 to 5.2 at the poles, and lowest in northern winter (O-58).
  - Where the heights differ by 500 m or more (4.5% of the land) the model's rate is 0.3 K
    too cold. Antarctica keeps about 1 K.
  - Where they differ by under 100 m the error is still 0.35 K: the interpolation's own.
  - On the tropics' high ground the model's rate is too steep. ERA5 comes back 1.3 K too
    cold over 3,000 m between 30° S and 30° N and 1.6 K in the high Andes, where tundra
    then covers 52% against 38%. Outside the tropics it comes back within 0.2 K.
- **Rain:** interpolated, then scaled so each climate cell keeps its mean. Rain uniform
  inside a climate cell would miss 10% of the variance of the land's annual rain (17% at
  2,562 cells). Rain shadows and windward slopes narrower than a climate cell are absent
  (O-34), so mountain classes and the sources of rivers are smeared. Finer orographic rain
  is under Later.
- **Coasts:** interpolating between climate cells carries maritime air inland and
  continental air out to islands, by up to a cell. Coastal land errs 1.5 times the
  interior. A climate cell's rain is shared among its land and sea children alike, so the
  land's total is 0.6% low (1.0% at 2,562 cells) while the globe's is exact.

### O-98: Flat ground, terraces and grid directions in routing

_Watching; flats settled at step 5.1._

- Steepest descent has no direction on a flat: real plains, and the terraces of an 8-bit
  heightmap, whose steps are (max − min)/255, tens of metres. A flat drains across itself
  to its lower edge, and a flat with none is a floor with one pit
  ([DESIGN.md](DESIGN.md), Flow routing).
- A river can leave a cell in six directions only, five at the twelve pentagons. Long
  straight reaches along grid lines and parallel rivers on uniform slopes are the
  hydrology's grid imprint, as O-1 is the dynamics'.
- Cell areas vary by up to 1.76× (O-2): flow is accumulated as volume, not as a count of
  cells.
- In `drainage`, and in `run` with `--no-lakes`, every hollow is taken as full: real
  closed basins overflow (O-116). In `run` the climate fills them (O-120).

### O-99: The sea mask and the routing must agree

_Watching; steps 5 and 6._

- Hollows below sea level smaller than 0.005% of the sphere are land (the Qattara
  Depression, the Dead Sea; O-11). To the routing they are closed basins below zero.
- The Caspian is sea at level 0 in the mask. Its true surface is 28 m lower and it has no
  outlet, so its rivers end at "the sea" and its low shore is flooded.
- For Superior and Baikal ETOPO holds the lake bed (O-11), so they are depressions to
  fill. Whether it does for every lake is unchecked. A heightmap that holds lake surfaces
  gives flats instead.

### O-100: Lakes need an evaporation the model does not output

_Resolved at steps 6.1 and 6.3: open water's evaporation is a monthly normal and the
lakes are made from it. What stays open is in O-119 and O-120._

### O-101: The terrain grid's cost

_Watching; measured at step 1.3 on a busy machine._

- The default terrain grid has 256,002 cells, about 48 km apart on Earth. The plan's 1.6
  million (19 km) builds in 37 s where the default takes 7 s.
- Routing the default grid takes 0.013 s and 1.6 million cells 0.09 s. `fms-climate
  drainage` at 1.6 million cells takes 18 s and peaks at 2.7 GB.
- The terrain-grid climate holds 48 monthly values a cell: 101 MB at the default and
  630 MB at 1.6 million, where the whole process peaks at 3.7 GB. Building it takes 0.03 s
  and 0.13 s; with its maps and tables, half a second of a run.
- Twelve months of a field per terrain cell do not fit a CSV. `land_climate.csv` holds the
  land cells' annual values and classes (6 MB at the default grid). The months need a
  binary file that the scripts and the viewer both read (step 8).
- A 1,024-pixel map has 39 km pixels at the equator. Rivers one cell wide need drawing as
  lines, or wider maps.

### O-109: A mirrored world differs from its mirror at 128 terrain cells on the equator

_Watching; the tie-break was adopted on 2026-12-03 (the user's decision), and six pinned
tests were re-taken._

- A terrain centre exactly between climate centres takes its parent by the candidates'
  positions ([DESIGN.md](DESIGN.md), Grids), so a mirrored or turned world gets mirrored
  or turned parents. Before, round-off chose, and 1,062 of 256,002 terrain cells differed
  between a world and its mirror.
- Left: 128 terrain centres on the equator at the default grids, each tied between a
  climate cell and that cell's own mirror image. They go to the lower index. A terrain
  cell shared between two parents would settle them; it is not built.
- Runs made before the change hold other terrain statistics: on Earth the land fraction of
  299 climate cells differs by up to 0.08 and the mean height of 459 by up to 74 m.
- A restart file from before the change is refused, its land and sea differing from the
  run's: the 2,562-cell files of `output/m3-base` among them.

### O-110: A terrain-grid total counts each climate cell by its children's area

_Resolved at step 5.4 (the user's decisions, 2026-12-03): runoff keeps each climate cell's
volume, spread evenly over its land terrain cells, and rain keeps each cell's mean rate.
The two areas differ by 8.0% less to 8.7% more at the default grids._

### O-116: One height per cell puts some of Earth's rivers at the wrong mouths

_Open; measured at steps 5.2 and 5.2.1 (`fms-climate drainage`,
`scripts/river_basins.py`). The routing reads each cell's lowest point (the user's
decision, 2026-12-03)._

- A cell's mean height buries a gorge narrower than the cell: the basin behind it is a
  hollow, and it overflows at the lowest mean pass, which can be elsewhere. A cell's lowest
  point follows the valley floor, and loses a ridge or a pass that lies inside one cell.
- **Against Dai & Trenberth's (2002) 50 largest rivers**, the drainage area within 20% and
  within 50%:
  - At the station, 256,002 terrain cells (48 km): 33 and 41 on the lows, 22 and 31 on the
    mean. At 1.6 million (19 km): 38 and 45, against 29 and 36.
  - At the mouth: 23 and 34 against 19 and 29, and 35 and 41 against 24 and 39.
- **Mended by the lows at 48 km:** the Congo, Lena, Yenisey, Ob, Rhine, Niger, Ogooué,
  Fraser, Nelson, Kolyma and Uruguay; the Amur and the Xijiang reach their own mouths.
- **Wrong on the lows:**
  - The upper Great Lakes spill at Chicago into the Mississippi, and the St. Lawrence has
    half its basin. ETOPO holds the lakes' beds, and the pass lies inside one cell.
  - The Mekong loses its upper basin to the Irrawaddy, which also holds the Salween. The
    upper São Francisco turns north, the upper Missouri reaches Hudson Bay, and the
    Fraser's mouth is the wrong inlet.
  - Lake Chad, the Tarim and the Aral overflow, into the Niger and the Caspian: closed
    basins are step 6's.
- With every hollow full, 4.0% of the land lies below its filled level, in 680 pits; on
  the mean, 10.5% and 2,071.
- **Coarse heightmaps.** An 8-bit copy of Earth at 10 km pixels holds no gorges. Its lows
  score 25 and 35 at the station against its mean's 22 and 34: some rivers mend and six
  others break (the Yukon, the Danube).
- 6,683 land cells have a low below sea level: they hold some sea, or a fjord.
- The lows are read from the heightmap a second time: 3.8 s on Earth.
- Ice sheets route as land: the surfaces of Antarctica and Greenland carry drainage
  lines.
- **Parked:** routing the heightmap's own pixels and tracing each cell's main river from
  that, as river models do, would mend what one height per cell cannot. About three days.

### O-117: Ice sheets keep their snow: nothing flows off them

_Open; seen at step 5.4. Ice sheets are under Later._

- Snow on land grows by 2,790 km³ in the reference run's final year (88,000 m³/s). It
  falls on the ice sheets and never becomes runoff: there is no ice flow, calving or melt
  at the base.
- Tibet's seeded ice sheet (fault 24) holds its snow the same way.
- The ice sheets' edges do run off, as rain and melt: 138 river mouths south of 60° S
  carry 37,300 m³/s, 1,180 km³ a year, where Antarctica's observed runoff is near zero.
  The coupled Southern Ocean is 8 K too warm (fault 1), and a climate cell's runoff is
  spread evenly over its land, ice included.

### O-118: What the discharge leaves out

_Open; built at step 5.4, measured at 5.6 on five-year normals._

- A month's runoff is that month's flow at the mouth: nothing is delayed. A long river's
  monthly peak comes weeks to months early.
- Runoff is the soil bucket's overflow and nothing else: there is no groundwater to feed
  a river through its dry season. With no delay either, rivers stop:
  - 972 of Earth's 1,070 river mouths fall below 100 m³/s in at least one month, and 63
    of the 117 above 1,000 m³/s. On the turned Earth, 960 of 1,189 and 70 of 176.
  - The Mississippi's months run from 61,000 m³/s down to 620; the Niger is dry for four.
  - `rivers.csv`'s `months_flowing` reports this as it is. The yearly means are not
    affected.
- Every hollow overflows until step 6 (O-116).
- On a world with no sea the routing's one outlet is a land cell: its own share of the
  runoff is in no flow.
- River water reaching the sea is not given to the model's ocean, which has no salinity
  and no limit to its water: no run changes.

### O-119: Open water has no ice, no heat store and no effect on the air

_Open; built at step 6.1. Earth's figures are from the reference run continued two years
(10,242 cells, one year of normals)._

- The measure is a water surface in balance with each step's radiation and air. It
  follows the day and the season at once, never freezes and keeps water's albedo all
  year.
- The air above it is the land's own: a lake neither cools nor moistens it. Lakes as
  water surfaces in the GCM are a stretch item.
- What it evaporates is in no budget of the model's water.
- **Earth:**
  - Over the land it is 3.8 mm/day, 1.38 m a year, against the land's own 2.2 mm/day and
    its rain's 2.8. The most is 7.3 mm/day, in the Sahara.
  - It is more than the rain on 71% of the all-land cells, and less than the land's own
    evaporation on 3.6% of them.
  - Chad's cell gives 2.3 m a year, Victoria's 1.5, Eyre's 2.1; Superior's 1.05, Baikal's
    0.86, with 5 to 6 mm/day in their summer.
- Against the lakes' measured evaporation the warm ones are near and the cold ones 1.8 to
  1.9 times too high:
  - Chad 2.07 to 2.27 m a year (Bouchez et al. 2016), Victoria 1.54 (Vanderkelen et al.
    2018);
  - Superior 0.56 (Do et al. 2020, its monthly medians of 1950 to 2019 summed), Baikal
    0.47 (Fedotov et al. 2021, 14.7 km³ a year over 31,500 km²).
  - No source is held for Eyre.
- The solve costs 2.4% of a 2,562-cell run's loop, and nothing measurable at 10,242 cells.

### O-120: What the lakes leave out, and what Earth's show

_Open; built at step 6.3. Earth's figures are from the twelve-year run of 2026-12-04
(10,242 cells, five years of normals); those without lakes are the reference run's, whose
normals are the same._

- **A lake floods whole terrain cells.** A narrow lake comes out too large: Baikal's
  holds 69,200 km², against the lake's 31,500 (Herdendorf 1984). An open lake's loss is
  too high
  by as much. A closed lake's area is its inflow over its loss rate, so only its place
  is affected.
- **Many hollows are no lakes.** A shallow hollow of one cell on a floodplain fills and
  counts as a lake of 2,000 km²; so does a fjord's floor inside a land cell. On Earth 342
  of the 531 lakes are one cell, on 508,000 km², and 101 stand below sea level. The maps
  draw every lake; `lakes.csv` gives each one's cells, level and depth.
- **Each month passes on.** A great lake evens its outflow over the year; here the
  Angara and the Great Lakes' outflow keep their inflow's seasons. One of the missing
  delays of O-118.
- **The extent is the year's.** A lake neither shrinks in its dry season nor carries
  water from one year to the next.
- **The parent climate cell's rain and open-water evaporation are taken as they are,**
  whatever the lake's height: the Dead Sea and Turpan lie far below their cell's mean.
- **A lake never adds water.** Where open water loses less than the land, or snow builds
  up, a flooded cell yields its runoff as when dry.
- What the lakes lose is in no budget of the model's water and does not reach its air
  (O-119).
- **Earth:**
  - 384 open lakes on 2.25 million km² lose 28,700 m³/s; 147 closed lakes on 0.70 million
    km² lose 20,300; 102 dry pans. The sea receives 962,100 m³/s of 1,011,200 of runoff,
    4.9% less.
  - Closed basins are 17.4% of the land. Earth's cover a fifth of its land (Wang et al.
    2018).
  - The land's excess rain (fault 3) shows as lakes. The hollow of Turpan and the eastern
    Tarim holds a closed lake of 276,000 km². Chad stands closed at 86,300 km², on 4,300
    m³/s, below an open lake of 48,500 km². The Makgadikgadi pans are an open lake of
    62,500 km².
  - The Great Lakes are one open lake of 303,000 km², against the five lakes' 244,000
    (Herdendorf 1984). It loses 2,600 m³/s, 0.27 m a year, where the real lakes gain 0.23
    m a year of rain over evaporation (Do et al. 2020): the cold lakes' excess of O-119.
    Its outflow leaves by the Mississippi (O-116), which loses 14% of its flow.
  - Baikal passes on 830 m³/s of the 1,520 it receives, against the Angara's 1,870
    (Fedotov et al. 2021).
  - The Niger's mouth falls from 20,300 to 12,600 m³/s as Chad's basin leaves it (6,100
    in Dai & Trenberth). The Indus loses 20%, the Zambeze 13% and the Amur 6%.
  - The Nile never reaches the sea. The routing turns it west out of its valley into the
    Western Desert's hollows (O-116); 4,900 m³/s enter a lake at 25° N, 31° E, and the
    last 900 end in a closed lake at 27° N, 28° E. Its 3.19 million km² count as a
    closed basin, 2.1% of the land. Without lakes 5,300 m³/s reach the sea west of the
    delta.
  - Of the fifty rivers, 7 are within 20% of the paper at the mouth and 14 within 50%;
    without lakes 9 and 15.
  - **A single year's lakes are not the five years'.** On the third year after the
    reference run, with one year of normals, Chad was 216,000 km² on 10,400 m³/s, Turpan's
    lake overflowed and Baikal passed on 1,690 m³/s.
- The lakes cost 0.1 s at 256,002 terrain cells.

## Worlds

### O-102: The turned Earth has nothing to be compared with

_Watching._

- It runs coupled only, because the prescribed sea is Earth's, so it carries the coupled
  run's faults.
- It catches rules keyed to Earth's hemispheres, calendar or latitudes, and results that
  are implausible. It cannot show that a result is right.
- ETOPO is the ice surface: Antarctica and Greenland become tropical plateaus 2 to 3 km
  high. Ice sheets are seeded from the start temperature (O-39).
- Its sea covers 70.82% of the sphere against Earth's 70.83% at 256,002 terrain cells, so
  the turn keeps the terrain's areas.
- The turn fixes the map's longitudes by the point's meridian: a spin about the new pole
  is not offered.
- Its classes and biomes at step 4 read as a world's: rainforest classes round the
  equatorial coasts of what was Antarctica, tundra on its plateau, ice only on the top of
  what was Greenland, deserts in the subtropics, a boreal belt in the north. Polar land is
  6% of it against Earth's 17%.
- Its rivers at step 5.6 read as a world's:
  - Runoff is 0.72 mm/day, 23% of its land's rain (Earth: 0.59 and 21%). Rivers cover 22%
    of the land and reach the sea at 1,189 mouths, none south of 60° S.
  - The largest carries 45,000 m³/s to the equator at 113° E. Six of the eight largest
    reach the sea within 14° of the equator; two of them stop for two to four months of
    their dry season.
  - The largest basin, 4.9 million km², drains to 82° N and carries 180,000 m³/s in its
    melt month, seven times its yearly mean.
  - What was Antarctica drains outward down the ice surface on every side.
- Its lakes at step 6.5 (twelve years, five of normals) read as a world's:
  - 378 open lakes on 3.68 million km² lose 43,600 m³/s; 173 closed lakes on 0.39 million
    km² lose 14,000; 56 dry pans. Closed basins are 19.1% of the land. The sea receives
    4.6% less than the runoff.
  - The two largest lakes, 453,000 and 367,000 km², lie north of 60° N, lose 0.2 m a year
    and pass on four fifths of their inflow.
- Its 2 m air temperature at step 9.3 reads as Earth's does:
  - Over the year the land's is 0.1 K below the skin, the sea's 1.4 K below, the ice
    sheets' 5.0 K above.
  - It is 0.8 K below the surface air's reading on the terrain grid, 1.1 K in the coldest
    month and 3.1 K north of 70° N. The classes move on 7.3% of the land, the first letter
    on 4.0%.

### O-103: Planets far from Earth's gravity and sunlight blow up at the default step

_Open; known gaps in `crates/cli/tests/planets.rs` (`cargo gaps`); diagnosed at steps 0.5
and 0.6, the start mended at 0.7._

- With the default step, gravity 1, 3.7 and 30 m/s² and stars of 1.2 and 2 L☉ blow up on
  the idealized continent at 642 cells: gravity 3.7 in its third year, the others within
  days. Radius 1,000 to 20,000 km, gravity 14.5 and 20 m/s², 0.5 and 0.8 L☉ (frozen) and
  a 0.4 L☉ star at 0.63 AU run.
- The diagnosis below was made with the start's lapse rate per metre
  (`lapse_rate_with_gravity = false`), under which gravity 3.7 blew up within a month. The
  stars are unaffected by the switch.
- The step is the cause for all but gravity 1. The default step is about three times the
  explicit limit (3,600 s at 642 cells, 2,057 s at 2,562).
  - At about half of it (`--max-wind 240`), gravity 3.7 and 30 and 1.2 L☉ run, and give
    the same climate at both grids.
  - 1.5 and 2 L☉ need about a third (`--max-wind 480`, tried at 642 cells).
- What they are when they run, after three years at half the step (a third for 1.5 and
  2 L☉): gravity 3.7, 334 K; gravity 30, 250 K with an albedo of 0.49; 1.2 L☉, 326 K;
  1.5 L☉, 363 K; 2 L☉, 409 K.
- Gravity 1 never runs: from a start of 285 K it blows up within three days at the
  default step, at half of it and at a quarter. With the single column's lapse rate per
  metre the start was 1,146 K: the temperature its two layers may differ by then grows as
  gravity falls, 46 K on Earth and about 450 K at 1 m/s². Scaled with gravity, the default
  since step 0.7, the start is 285 K, and 303 K for 321 K at gravity 3.7.
- The stepper applies the physics lagged over two steps, which is stable while the step
  times the fastest physics rate is below 1. The step is set from the wind alone.
- Hot wet air (1.2 L☉ and gravity 3.7, at 326 to 338 K): the unstable term is the moist
  convection's relaxation. With `moisture.convection_time` at two or four times its 2 hours
  they run at the default step, at 642 and at 2,562 cells; slowing the condensation alone
  does nothing. On Earth's planet the fourfold time moves the albedo from 0.273 to 0.295.
- Hotter air (1.5 and 2 L☉, at 363 to 409 K): with the slower convection 1.5 L☉ lasts 51
  days and 2 L☉ five. A second term is not named.
- Thin air (gravity 30): at 642 cells the unstable term is the entrainment into the thin
  bottom layer. Without it the run lasts 100 days for 1.6, and with a bottom layer twice as
  thick it runs. At 2,562 cells the blow-up comes at day 31 in the middle layers, and the
  thicker bottom layer does not prevent it: a second term, not named.
- Not the cause, by test: the terrain; the physics interval (physics every 53 minutes on a
  1,054 s step runs); the semi-implicit reference temperature (450 K for 300 K changes
  nothing); the three lapse rates of the 3-D physics; the air's mass per area; the
  condensation's relaxation; the surface drag (a third of it does not help gravity 30).
- PLAN §4.1 supports gravity from 1 to 30 m/s² and stars from 0.05 to 20 L☉. A world
  inside those ranges can stop with an error where a frozen or runaway climate is the
  valid result.
- The larger planet (`worlds/larger-planet.world`) runs coupled at 2,562 cells and is cold:
  270.5 K against the turned Earth's 290.2 K at the same sunlight, sea ice on 33% of the
  sea, water vapour 9.0 kg/m² against 23.2. At one surface pressure, more gravity is less
  air and less water vapour above each square metre; how much colder that should make it
  is unchecked (O-19).
- A star is its luminosity and distance only. Its colour is not modelled.
- The physics' constants are fitted on Earth and hold on the default layers only (O-81).
  The ocean's coefficients are Earth's, scaled by rotation alone.

### O-108: What a moved sea level leaves unchanged

_Watching; steps 5 and 6._

- The ocean's depths are parameters, not the terrain's: a sea placed in a narrow gap
  between heights can be a metre deep on the map and the model's ocean is as deep as ever.
- A placed level's target is part of the restart fingerprint, so a run with a placed level
  restarts as a warm start from a run with the same level given.
- `terrain.elevation` and `terrain.surface_height` can leave their declared ranges
  (−12,000 to 10,000 m and 0 to 10,000 m) on a world with the sea far from the
  heightmap's zero. The ranges are used for display only.
- Ice sheets, lakes and rivers do not follow the sea level: steps 5 and 6 route to
  whatever sea this gives.

### O-127: The 12-hour aquaplanet's second belt of westerlies flips by the year, and the slow test reads one year

_Open; measured on 2026-12-07 and 2026-12-08. The refit's constants are not defaults.
Whether they become so, and what the slow tier's test holds, are the user's decisions.
Fault 18, O-82._

- **The test.** `a_shorter_day_narrows_the_hadley_cells_and_adds_a_belt_of_westerlies`
  (slow tier) runs the coupled aquaplanet with a 12-hour day at 2,562 cells for twelve
  years. It wants a second belt of surface westerlies in one hemisphere at least, in the
  last year. It fails with the closures step 7.6 refitted.
- **What the second belt is.** A polar maximum of the lowest layer's wind, poleward of 66°
  and up to 4.5 m/s, never a mid-latitude belt. The cap's mean wind poleward of 70°
  changes sign in 3 of 10 pairs of years.
- **It is the atmosphere's own.** With the sea fixed and no ice (two years, the fixed-sea
  test's planet) the 12-hour planet has it and the 24-hour reference has not, with either
  set of closures. Hemispheres with it (the defaults, then the refit):
  - 2,562 cells, three members: 2 of 6 and 3 of 6.
  - 10,242 cells, one run: 0 of 2 and 1 of 2.
- **Coupled, the count flips from year to year** (the defaults, then the refit; years 8 to
  12, in true time after the ocean's last jump):
  - Hemisphere-years with two belts at 2,562 cells, three members: 14 of 30 and 9 of 30.
  - At 10,242 cells, one run: 7 of 10 and 3 of 10.
  - Years in which the test's assertion would hold at 2,562 cells: 10 of 15 and 9 of 15.
  - The last year alone, both grids: 7 of 8 hemispheres and 1 of 8.
- **No one closure carries the coupled difference** (2,562 cells, three members, years 8
  to 12): with the convective constant alone refitted 10 of 30 hemisphere-years have the
  belt, with the other closures alone 9 of 30.
- **The main belts stay.** At 10,242 cells, coupled, they are at 40.8°S and 42.8°N on the
  defaults and at 43.7°S and 43.1°N with the refit, at 6.6 to 7.1 m/s. The Hadley cells
  end at 19° in both.
- **Claude's reading.**
  - The refit leaves the atmosphere's answer to a shorter day as it is.
  - Coupled, it shows the belt less often. That comes in through the sea and its ice
    (fault 18): the refit's planet is 0.1 to 0.3 K colder, with a little more ice.
  - The test reads one year of a count that flips. On the defaults it would fail in a
    third of the years.
- **Why it matters.** `cargo t3` must pass after an adoption (step 7's guard rail), and no
  test is weakened.

## Vegetation

### O-104: The biome rule borrows its limits for another measure, and the model's tropics are too dry for forest

_Open; built at step 4, its numbers checked against the paper on 2026-12-03. The list is
in [FMSMAP.md](../FMSMAP.md) (the user's decision, 2026-12-03)._

- **The rule.** Twelve biomes, from Köppen's thermal limits and the model's own soil water
  and snow over the growing months ([DESIGN.md](DESIGN.md)). It is not read off the Köppen
  class, and it differs where the soil says more than the rain: the Sahara is 84% desert
  by its soil where Köppen's rules make 44% of it steppe and savanna (O-90), and inner
  Australia is shrubland and desert where Köppen makes it temperate.
- **The numbers are the paper's.** The growing threshold (5 °C) and the five moisture
  limits (0.18, 0.33, 0.65, 0.80, 0.95) are values of Prentice et al. (1992), Table 1.
- **Their use is not.**
  - The paper's moisture is the year's actual over equilibrium evaporation, from its own
    soil bucket. The rule's is the soil's share of free evaporation over the growing
    months.
  - 5 °C is the base of the paper's degree-day sums, not a threshold for a month.
  - The paper has limits the rule leaves out: scrub and dry woods from 0.28, tropical
    raingreen trees from 0.45, boreal conifers from 0.75. Its warm grassland lies below
    its scrub (0.18 to 0.28), and a cool place under 0.33 is semi-desert.
- **No rainforest.** The model's Earth has tropical rainforest on 0.7% of its land. The
  Amazon's index is 0.76 and the Congo's 0.46 against the limit of 0.95: the Amazon is
  savanna and seasonal forest, the Congo savanna. The limit is the paper's (rain forest
  where rain meets over 95% of demand), so the measure or the model's dry soils (faults 3
  and 8) are at fault.
- **Names.** A dry boreal place is "temperate grassland"; a warm place under snow all year
  is ice.
- **The index reads the soil, not the evaporation.** With `land.surface_resistance` at
  70 s/m the soil stays wetter, and the rule gives wetter biomes where the Köppen classes
  get drier (fault 8): deserts and xeric shrubland go from 22 to 14% of Earth's land and
  temperate forest from 13.5 to 22%. The turned Earth moves the same way.
- The biome list is a contract with `fms-editor` and `fms-civ`
  ([FMSMAP.md](../FMSMAP.md)). Changing it touches three modules.
- Without feedback land keeps one albedo, and O-90 stands.

### O-126: The dry brightening with nothing refitted: the deserts dry, the land is too bright

_Open; measured at step 7.7 (2026-12-08). The mechanism is off by default and its adoption
is the user's decision. Fault 20, O-90. [DESIGN.md](DESIGN.md) holds the mechanism and its
anchor._

- **What was run.** Step 7.6's model (`land.surface_resistance` at 70 s/m with its
  refitted closures, the bedrock's ice) with `land.dry_brightening = 0.207` and
  `land.dry_wetness = 0.4`, the anchor's values. `land.albedo` stays at its fitted 0.2404.
  Each pair of figures: without the brightening, then with it.
- **Sea prescribed (10,242 cells, year 6):**
  - The Sahara's rain: 1.11 and 0.41 mm/day (ERA5 0.05). Arabia's: 1.19 and 0.81 (0.27).
  - Arid classes: 16.4 and 18.7% of the land (Peel et al. 30%).
  - Classes like ERA5's: 48.0 and 53.6%. Like Peel et al.'s: 40.8 and 46.1%.
  - The land's temperature: 283.20 and 282.43 K (aim 282.41 ± 0.5).
  - The net at the top: −0.32 and −1.18 W/m². The absorbed sunlight: 241.86 and
    239.62 W/m². Both leave their tolerances.
- **Coupled (10,242 cells, year 12):**
  - The globe: 289.20 and 288.47 K. Every coupled limit of M2.16's exit rule holds; the
    land's year is at −1.01 K of 1.5 and the tropical sea at −1.25 K of 1.5.
  - Arid classes: 13.1 and 16.7% of the land.
  - Classes like ERA5's: 48.8 and 48.9%. Like Peel et al.'s: 42.9 and 44.2%. Classes move
    on 30% of the land, as much becoming wrong as right.
  - The Sahara's rain: 0.88 and 0.35 mm/day. Its 2 m air is 3.9 K too cold (0.3 without).
  - India's rain: 3.09 and 1.47 mm/day (ERA5 3.00). The Sahel's: 3.16 and 1.58 (0.95).
  - The warming for doubled CO₂ at 2,562 cells: 2.74 and 3.12 K.
- **The turned Earth** runs cleanly. Its globe: 290.27 and 289.07 K. Arid classes: 22.0
  and 26.9% of its land. Two cells north of 60° join its 13 sheet cells.
- **Open: the level.** Snow-free land's mean albedo is 0.241 and 0.281 (CERES 0.188).
  `land.albedo` is a closure the chain fits, and it has not been refitted with the
  brightening on.
  - With `land.albedo` at the anchor's wet end (0.155) and nothing else moved, sea
    prescribed: the mean albedo is 0.190, the land warms to 283.86 K, its rain rises from
    2.41 to 2.70 mm/day and the Sahara's stays at 1.11.
- **Open: the feedback.** Dry land brightens, cools the air above it and dries further.
  - Ice-free land with a year's mean wetness under 0.1: 3.4 and 9.5% on Earth, 9.4 and
    21.3% on the turned Earth.
  - India's wetness falls to 0.22 and its albedo is 0.349 against CERES's 0.150. The
    wetness of the moment as the carrier lost India's monsoon too (fault 20).
- **Claude's reading.** The lever works and is too strong on a level fitted without it.
- **Next (the user's decision, 2026-12-08):** a trial refit of the closures with it on,
  before it is judged for adoption (roadmap 7.7.4).

## Process

### O-105: Reference data and its licences

_Open for steps 5 to 7; the Köppen map measured at step 3.4._

- `reference/earth/` holds committed tables derived from data. A Köppen map, river
  discharges or lake areas go there only if the licence allows redistribution. Otherwise
  they stay in `data/` behind a fetch script.
- Peel et al.'s map is held with the paper under `docs/sources/M3/`, outside the
  repository: the paper names "a Creative Commons License" without its terms. Only scores
  and shares derived from it are written down.
- Candidates, licences unchecked: Beck et al. 2018 (a Köppen map), Dai & Trenberth 2002
  (river discharge), HydroLAKES.
- **Two reference maps differ.** ERA5's classes of 1991 to 2020 and Peel et al.'s map of
  station records agree on 72% of the land by class and 87% by first letter, on the
  terrain grid and by calendar months. Brought through the climate grid by the model's
  months, ERA5 scores 70% and 87% at 10,242 cells and 68% and 86% at 2,562. That is the
  ceiling of a run's score against Peel et al.'s map.
- They differ in the mountains (the Andes, the Rockies, Tibet and Central Asia), on
  Africa's plateaus (Aw in ERA5, Cwa in Peel et al.), in eastern Siberia (Dfc against
  Dfd) and at the deserts' margins. ERA5 has 26.6% arid land on the land both hold, where
  Peel et al. have 30.1%.
- The terrain grid is no limit here: one class per cell holds 96% of the 0.1° map's area.
- **On high ground Peel et al.'s map is the weaker of the two.** It interpolates stations
  without their heights. Over 3,000 m ERA5 agrees with it on 13% of the land by class and
  26% by first letter. On Tibet it has no tundra where ERA5 has 73%: no run can score
  there.

### O-115: A run with no unresolved wind over land stops at its first step

_Open; found on 2026-12-03 in a sensitivity run._

- `surface_layer.calm_over_land = 0`, a value its description allows, stops a run from a
  cold start within seconds: the air starts at rest, the exchange's speed is then zero
  over land, and a bound is asked of a number that is not one.
- No default is touched. A floor on the exchange's speed would mend it.

### O-106: The time-boxed week can reopen the tuning loop

_Resolved 2026-12-04: the resistance moved the kept targets (fault 8), and the user made
step 7 a tuning pass ending 2026-12-18, with the chain's refit after each adoption._

### O-111: The pinned hash sees whole numbers only in its top bits

_Watching; found at step 4.2._

- The tests' pin folds each value's 64 bits into the hash and multiplies. A product's low
  bits depend only on its factors' low bits, and a whole number held as an `f64` has its
  low 48 bits zero.
- So a pin of classes, masks or other whole numbers changes only in its top 16 bits when
  they change: about one change in 65,000 would pass unseen. Pins of values with full
  mantissas (land fractions, temperatures) are not affected.
- The Köppen classes and the biomes are pinned by bytes as well. Earlier pins are as they
  were.

### O-107: The run's move into `fms-sim` comes last

_Watching; step 8._

- Steps 2 to 6 add calls to the CLI's loop. Each must be a call into library code with no
  logic in the CLI, so the move carries them unchanged.
- The move is guarded by the CLI's pinned outputs and the slow test tier. It sits at the
  end of M3, where time is shortest, and M5 depends on it.

### O-122: Two refits of the closures reach the same targets by different constants

_Open; measured at step 7.4 (2026-12-05), its long runs on 2026-12-06. It bears on step
7's guard rail, the chain's refit of the closures after each adoption._

- **What is seen.** With `land.surface_resistance` at 70 s/m, the eight closures were
  fitted twice from today's defaults, at 2,562 cells with the sea prescribed:
  - aimed at the default model's own values of the thirteen targets (the mean of three
    members): `moisture.clouds.convective` goes from 0.047 to 0.245, the rest move by 1 to
    4%;
  - aimed at the template's values (CERES's): the convective constant goes to 0.078, the
    low cloud's albedo from 0.537 to 0.548, its critical humidity from 0.653 to 0.641,
    the water vapour's absorption from 0.138 to 0.135.
- **Both stay inside their bounds and land close together.** On three members each the
  shortwave cloud effect is −45.0 and −45.7 W/m², the land's −27.6 and −27.8, the land's
  temperature 283.07 and 283.10 K.
- **They differ in what they cost.** The net at the top is −0.75 and −1.07 W/m² (−0.49 on
  the defaults; −0.5 is the tolerance's edge). The forcing of doubled CO₂ is 3.80 and
  3.67 W/m²; the second is outside its tolerance.
- **Their long runs (2026-12-06; 10,242 cells; the first fit, then the second):**
  - Sea prescribed: the net at the top is −0.31 and −0.54 W/m² (the rule's edge is
    −0.5); the land's temperature is 282.96 and 283.00 K, outside its tolerance both
    ways as with the resistance alone (fault 8).
  - Coupled: the globe is 0.60 and 0.73 K too warm, the tropical sea 1.09 and 0.89 K too
    cold. The Arctic's least ice is 1.84 and 1.15 million km² (1.25 with the resistance
    alone; observed 4.25).
  - Coupled, the map correlations: the shortwave cloud effect's 0.524 and 0.553, the
    rain's 0.581 and 0.602 (0.564 and 0.600 on the defaults).
  - The classes agree with ERA5's on 47.4 and 46.7% of the land and the rivers' summed
    flow is 664 and 630 thousand m³/s (670 observed): the same within the scatter
    (O-124). The land's heat split is the same.
  - The coupled warming for doubled CO₂ at 2,562 cells is 3.04 and 2.72 K.
  - The turned Earth runs cleanly with both.
- **Why it matters.** The targets do not say which constant should move; the fit's start
  and its path do. A refit after an adoption is not one answer: the second keeps the
  cloud's and the rain's patterns and the tropical sea nearer the defaults', the first
  keeps more of the Arctic's ice and the net at the top.
- **The template's fit also moves the defaults with nothing changed.** On 2026-11-28 it
  lowered its cost from 15.9 to 8.2 from today's defaults and ended with the low cloud's
  albedo on its bound; that result was not taken.
- **Decided by the user on 2026-12-06:** the guard rail's refit uses the first fit's
  aims, the values the targets had before the adoption.

### O-123: Unseeded, the model glaciates Antarctica and only Greenland's upper half

_Watching; measured at step 7.5 (2026-12-06). A world that gives no bedrock keeps the
temperature rule (the user's decision, 2026-12-06). Fault 24, O-39._

- **Earth with nothing seeded (coupled, `land.ice_sheet_start_temperature=0`):**
  - Antarctica: 249 of its 271 half-land cells are sheets at year 12.
  - Greenland: 17 of 57, all above 1,275 m; the other 40 melt out every summer (warmest
    month +5.5 °C at the median).
  - Tibet and elsewhere: none.
- **What it means.** A seed holds Greenland's lower flank (37 sheets with the rule, 34
  with the bedrock). A world that gives no bedrock still needs a seed for a Greenland, and
  the temperature rule that gives it is the one that seeds Tibet.
- **The turned Earth:**
  - With the rule: 13 sheet cells, all on the turned plateau at 4,449 to 4,828 m.
  - With nothing seeded: 3, on the turned plateau at 4,706 to 4,828 m, grown by
    themselves.
  - Carrying Earth's ice turned with its terrain (379 land cells start as sheets on its
    tropical plateaus): none of those is a sheet at year 12; its 6 sheets are on the
    turned plateau and grew by themselves.
  - All ended cleanly, mass and energy conserved as in the reference; the globe's surface
    temperature is the same (290.25, 290.36 and 290.44 K).

### O-124: The class score's run-to-run scatter

_Open; seen at step 7.5 (2026-12-06). It bears on the thresholds of step 7's exit rule.
O-93 gives the window's scatter; this is the run-to-run scatter._

- The coupled runs with the bedrock's ice and with nothing seeded both have a bare Tibet
  and differ only in polar ice. Their Köppen classes differ on 21% of the land.
- Their all-land scores are 45.1% against 47.9% (ERA5's) and 40.2% against 43.0% (Peel et
  al.'s).
- The largest move is the BSh/BWh edge, 1.7% of the land.
- Claude's reading: one pair of runs does not resolve an all-land score to better than
  about three points.

### O-125: The bedrock key's small limits

_Watching; from step 7.5's implementation (2026-12-06). DESIGN.md holds the key._

- The mask acts on a cold start only; with `--restart` the file is still read and not
  used.
- A bedrock raster of another size than the heightmap can show thin spurious ice at coasts;
  ETOPO's two files share a grid.
- The seeded pack is the rule's 1,000 kg/m² whatever the ice's real thickness.
