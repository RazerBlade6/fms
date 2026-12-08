# Roadmap

What we've done and what we're doing next: only what, never how, why or results. How
things work is in [DESIGN.md](DESIGN.md), open issues (O-n) are in
[OBSERVATIONS.md](OBSERVATIONS.md) (M3's, from O-90, in
[OBSERVATIONS-2.md](OBSERVATIONS-2.md)), and what is wrong with the model's Earth is in
[FAULTS.md](FAULTS.md). Every step ends with an automated test or a visual check. A
finished step is one or two lines.

**Next:** M3 step 7.6.1.

## M1 — Foundations

- [x] Workspace, lints and CI; the icosahedral SCVT mesh with its geometry, TRiSK weights
  and Hilbert ordering; the two-level grid and point location; the field registry,
  scheduler and calendar; planet, orbit and insolation, tested against analytic values;
  the headless CLI.

## M1.5 — Tooling and visibility

- [x] Portable math (`fms-math`) and golden-hash tests; wind arrows; per-system timing;
  criterion benchmarks; API docs in CI; astronomical seasons.

## M2 — Headless GCM

- [x] 0–1. Point probe; Earth heightmap import with sub-grid statistics.
- [x] 2–4. TRiSK operators; the explicit shallow-water model (Williamson cases 2, 5, 6);
  the semi-implicit leapfrog with the RAW filter and a Helmholtz solver.
- [x] 5–7. The two-layer dry core; hyperdiffusion, energy and mass diagnostics, blow-up
  detection; the Held–Suarez benchmark.
- [x] 8–9.5. Semi-grey radiation on a slab aquaplanet; moisture (humidity transport,
  convection, condensation, clouds); the N-layer vertical structure.
- [x] 10. Boundary layer and land surface: surface drag and entrainment; land and ocean
  tiles, the land's energy balance, soil bucket and snow; sub-grid orographic rain and
  drag; the BOMEX and DYCOMS column cases.
- [x] 11. Two-layer slab ocean and sea ice: two-band albedo, sea ice with snow as a third
  tile, ice sheets on land, freeze-dry low cloud; the Earth reference values
  (`reference/earth`); the test tiers.
- [x] 12. Ocean heat transport by currents: Ekman and Sverdrup transport, Gent–McWilliams
  eddies, the ocean mask and basins, wind-driven gyres.
- [x] 13. Multi-rate scheduling: a step that divides the solar day; radiation and ocean
  transport on their own intervals (`--solar-day`, `--year-days`, `--ocean-interval`).
- [x] 13.5. Restart files: save and resume bit for bit; warm starts with changed settings.
- [x] 14. Idealized planets: circulation diagnostics; the grid-imprint check (O-1); the
  aquaplanet with Earth's tilt, without tilt, and at slow and fast rotation (O-52, O-53).
- [x] 15. Performance pass: the timing report and benchmark run; thread scheduling,
  allocation, operator fusion, solver, physics and sampling; the yardstick for trades of
  accuracy for speed, and the trades adopted ([BENCHMARKS.md](BENCHMARKS.md)).
- [x] 16. Earth benchmark, part 1, with a tuning pass: the prescribed sea, the references
  and `scripts/scorecard.py`; the longwave anchored on observed columns outside runs; the
  fault list worked as a loop and closed by its exit rule on 2026-11-28
  ([EARTH.md](EARTH.md), [FAULTS.md](FAULTS.md)). What was left is under Later.

## M3 — Hydrology, climate and vegetation
Every step is shown on Earth and on one imagined world.
M3 closes on 2026-12-27; what is unfinished then goes under Later.
- [x] 0. Worlds from a file (`--world`): every planet setting, sea level, a
  turned heightmap and the turned Earth; other planets run within limits, their
  blow-ups diagnosed and the start's lapse rate scaled with gravity (O-103)
- [x] 1. Downscaling onto the terrain grid: temperature along the model's lapse rate,
  rain with each climate cell's mean kept; measured on ERA5 (`fms-climate observed`)
- [x] 2. Rolling monthly normals of six fields, kept beside the run and carried in
  restart files (`--normal-years`)
- [x] 3. Köppen–Geiger classification by Peel et al.'s (2007) criteria, on the terrain
  grid as a map and tables; the model's agreement with Earth's classes from ERA5 and with
  Peel et al.'s own map (`scripts/koppen_agreement.py`, `scripts/build_peel_koppen.py`)
- [x] 4. Vegetation from the climate, as an output: twelve biomes from the growing season,
  soil water and snow, as a map and tables
- [x] 5. Flow routing, depression filling and river extraction (`fms-routing`, shared with
  `fms-geo`): drainage on each cell's lowest point, runoff as a seventh monthly normal,
  discharge and rivers as a map and tables; Earth's rivers reported against Dai &
  Trenberth (2002) (`fms-climate drainage`, `scripts/river_basins.py`)
- [x] 6. Lakes and basins: what open water evaporates as an eighth monthly normal;
  hollows that fill, spill and merge (`fms-routing`); open lakes, closed lakes, dry pans
  and closed basins from the climate, on the river map, a basins map and a table
  (`--no-lakes`)
- [x] 9. A 2 m air temperature diagnosed for the maps alone, from the surface layer's own
  exchange: a ninth monthly normal that the Köppen classes and the biomes read
  (`--climate-temperature`); the run's physics does not
- [x] 10. Monthly normals of rain, snowfall and evaporation made from totals the physics
  sums over every step and carries in restart files
- [ ] 7. Earth benchmark, part 2, with a tuning pass ending 2026-12-18: the coupled run's
  Köppen agreement with ERA5's classes and with Peel et al.'s map, its rivers and its
  basins measured, tuned under an exit rule and reported
  - [x] 7.1 The resistance on `dev`, off by default
  - [x] 7.2 Measured with the sea prescribed and coupled, on Earth and the turned Earth
  - [x] 7.3 Rechecked with doubled CO₂ and by `cargo t3`; brought for adoption
  - [x] 7.4 The resistance's trial refit: the closures refitted with it, no default
    changed, measured on Earth and the turned Earth; the land's split of its rain
    measured like for like
  - [x] 7.5 Tibet's ice: a world gives its starting land ice by its bedrock relief
    (`bedrock`), off by default; measured on Earth and the turned Earth, with it and with
    nothing seeded; brought for adoption together with the resistance
  - [ ] 7.6 The two adoptions and the land's water
    - [ ] 7.6.1 Earth's world file gives its land ice by its bedrock
    - [ ] 7.6.2 The resistance on by default, the closures refitted
    - [ ] 7.6.3 The reference run, the scorecard and the faults restated
    - [ ] 7.6.4 A biome moisture index that reads evaporation, off by default, measured
      and brought for adoption
  - [ ] 7.7 The dry belts: a land albedo that follows the year's mean wetness
    - [x] 7.7.1 The albedo's contrast between dry and wet land anchored on CERES,
      outside any run (`scripts/anchor_land_albedo.py`)
    - [x] 7.7.2 The mechanism on `dev`, off by default
    - [x] 7.7.3 Measured with the sea prescribed and coupled, on Earth and the turned
      Earth; brought for adoption
    - [ ] 7.7.4 A trial refit of the closures with the brightening on, and its coupled
      check
  - [ ] 7.8 The northern winter and the rain's seasons diagnosed; terrain smoothing
    tested once its cost on the surface winds is measured
  - [ ] 7.9 Equatorial land's rain diagnosed
  - [ ] 7.10 The benchmark reported: classes, rivers and basins against the observed
- [ ] 8. The climate run as a library in `fms-sim`, with the climate results
  as fields the viewer reads; a cold run's summed
  normals count its first step
- Stretch, not blocking:
  - [ ] Evolving vegetation, feeding back on albedo, roughness and soil water
  - [ ] Lakes become water surfaces in the GCM

## M4 — Determinism, persistence and long runs
- [ ] 1. Determinism audit: fixed-order reductions, per-system RNG streams,
  bit-identical replay across thread counts (O-41); across operating systems,
  one test in CI, and the promise is dropped if it fails
- [ ] 2. Versioned resume saves; mid-run save/load continues bit-identically
- [ ] 5. Accelerated spin-up on a background thread, with progress and cancel
- Stretch, not blocking (they go with M3's evolving vegetation):
  - [ ] 3. Climatology learning during full-GCM runs
  - [ ] 4. Long runs: a few GCM years alternating with a century or more of
    vegetation, to ~10,000 years (PLAN §4.7)
  - [ ] 6. Validation: long runs match GCM-stepped runs over shorter spans

## M5 — Viewer
View only; the viewer code is shared with `fms-geo`.
- [ ] 1. App shell (eframe + wgpu), sim on its own thread
- [ ] 2. Globe and equirectangular renderers
- [ ] 3. Map modes, colormaps and legends for every field
- [ ] 4. Contours, if time allows
- [ ] 5. Time controls and HUD
- [ ] 6. Cell inspector with annual graphs
- [ ] 7. Live overlays: wind, currents, clouds, precipitation, snow, sea ice,
  first as plain map modes; animated wind, then currents and clouds, if time
  allows
- [ ] 8. Read-only planet panel
- [ ] 9. Open heightmaps and saved runs, resume runs
- [ ] 10. CD: pushes to `main` build a GitHub Release for all three platforms
- [ ] 11. Four preset worlds

## Later
- [ ] Carried over from M2.16:
  - [ ] The coupled ocean and sea ice (was 16.8): heat transport (O-43), the Southern
    Ocean (O-47), gyres and straits (O-45, O-46), the tropics (O-51), sea ice (O-36,
    O-38), the spin-up preset against true time (O-44)
  - [ ] The no-tilt, 12-hour and 48-hour aquaplanets and the coupled warming for doubled
    CO₂ rerun at 10,242 cells on the final defaults (O-52, O-53, O-89)
  - [ ] The yardstick's members rerun on the final defaults (O-59)
  - [x] Timings on the six default layers at 2,562 and 10,242 cells (O-55)
  - [ ] The scorecard as a test
- [ ] For the `fms` family:
  - [ ] `.fmsmap` v0 ([FMSMAP.md](../FMSMAP.md)): `fms-climate` runs from an
    `.fmsmap` file, and the viewer opens one
  - [ ] Export climate results into `.fmsmap`, including the variability,
    storm and flood statistics `fms-civ` reads
  - [ ] Layer states for imported layers (PLAN §4.9), with their validation:
    unstable drawn deserts fade, stable ones persist
- [ ] Planets far from Earth at the default step: the step bounded by the
  physics' rates, or the stiff tendencies limited (O-103)
- [ ] 20,252 cells: the Earth scorecard and the tuned constants judged there
- [ ] About a dozen preset worlds
- [ ] Port the hot loops to wgpu compute shaders
- [ ] Tidal locking, moons, extreme obliquity
- [ ] Ice sheets and ice ages, for runs towards 100,000 years (after M2.16
  and M4):
  - [ ] Equilibrium ice worlds: surface mass balance replacing the snow pack
    on ice sheets, shallow-ice flow, bedrock sinking, and the atmosphere's
    surface height following the ice, alternated with the GCM until the
    sheets settle
  - [ ] Transient cycles: tilt, eccentricity and precession that vary over
    time, and a rule tying CO₂ to ice volume
  - [ ] Sea level following ice volume, with land fractions and the ocean
    mask changing during a run
  - [ ] Ice thickness as an `.fmsmap` layer
- [ ] Mountain glaciers and snow lines on the fine grid, from temperature and
  snowfall against elevation
- [ ] Finer orographic rain when downscaling onto the fine grid
- [ ] Carbon–weathering thermostat: CO₂ drifting with temperature and land
  area on long-run steps
- [ ] Volcanic eruptions and impact winters as events that dim sunlight for a
  few years
- [ ] Sea-ice drift by wind and currents
