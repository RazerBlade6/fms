# Roadmap

What we've done and what we're doing next. How things work is in
[DESIGN.md](DESIGN.md), and open issues (O-n) are in
[OBSERVATIONS.md](OBSERVATIONS.md). Every step ends with an automated test or
a visual check.

**Next:** M2.16: whether the gust split by surface joins the working set
([FAULTS.md](FAULTS.md), faults 9 and 15), then the switch of the default and the
close-out; the tuning pass ends on 2026-12-02.

## M1 — Foundations
- [x] 1. Cargo workspace, rustfmt, clippy and CI
- [x] 2. Icosahedral SCVT mesh
- [x] 3. Mesh geometry, TRiSK weights, CSR neighbours, Hilbert-curve ordering
- [x] 4. Two-level grid and point location
- [x] 5. Field registry
- [x] 6. Scheduler, sim clock and calendar
- [x] 7. Planet parameters, orbit and insolation
- [x] 8. CLI: headless runs, field PNGs, insolation GIF
- [x] 9. Insolation tests against analytic values

## M1.5 — Tooling and visibility
- [x] 1. Portable math (`fms-math`) and golden-hash tests
- [x] 2. Wind visualization (Perot reconstruction, arrows)
- [x] 3. Per-system timing
- [x] 4. Criterion benchmarks
- [x] 5. API docs in CI
- [x] 6. Astronomical seasons

## M2 — Headless GCM
- [x] 0. Point probe (CSV and line chart at one location)
- [x] 1. Earth heightmap import with sub-grid statistics
- [x] 2. TRiSK discrete operators
- [x] 3. Explicit shallow-water model (Williamson cases 2, 5, 6)
- [x] 4. Semi-implicit leapfrog, RAW filter, Helmholtz solver
- [x] 5. Two-layer dry dynamical core
- [x] 6. Hyperdiffusion, energy and mass diagnostics, blow-up detection
- [x] 7. Held–Suarez benchmark
- [x] 8. Semi-grey radiation on a temporary slab aquaplanet
- [x] 9. Moisture: humidity transport, convection, condensation, clouds
- [x] 9.5. N-layer vertical structure
- [x] 10. Boundary layer and land surface
  - [x] 10.1. Boundary layer: four layers, 10 m wind, surface drag,
    entrainment, dissipative heating, layering-independent shortwave
  - [x] 10.2. Land surface
    - [x] 10.2.1. Terrain in the climate run; idealized continent
    - [x] 10.2.2. Land and ocean tiles
    - [x] 10.2.3. Land energy balance: skin over a soil store
    - [x] 10.2.4. Soil water bucket and runoff
    - [x] 10.2.5. Snow on land
    - [x] 10.2.6. Sub-grid orographic rain and drag
    - [x] 10.2.7. Single-column BOMEX and DYCOMS cases
    - [x] 10.2.8. Earth run and close-out
- [x] 11. Two-layer slab ocean and sea ice
  - [x] 11.1. Two-layer ocean in `fms-ocean`, no ice
  - [x] 11.1.5. Early performance pass (2.6× at 2.5k cells)
  - [x] 11.1.6. Test tiers and a shorter ocean spin-up
  - [x] 11.2. Two-band surface albedo
  - [x] 11.3. Sea ice as a third tile
  - [x] 11.4. Snow on sea ice
  - [x] 11.5. Aquaplanet ice-albedo runs
  - [x] 11.6. Ice-sheet surface on land
  - [x] 11.7. Antarctic experiments; freeze-dry low cloud adopted (O-33)
  - [x] 11.8. Earth run and close-out; terrain, jump and seeding defaults kept
  - [x] 11.9. Earth reference values (`reference/earth`) and a comparison script
- [x] 12. **Ocean heat transport by currents** (PLAN §4.3)
  - [x] 12.1. Ekman transport: wind stress from the atmosphere, mass fluxes
    across edges, the deep layer's return flow and upwelling
  - [x] 12.2. Sverdrup transport near the equator, limited for slow rotators
  - [x] 12.3. Gent–McWilliams eddy transport; eddy coefficients that scale
    with rotation
  - [x] 12.4. Aquaplanet runs against Bhatnagar et al. 2026: heat transport
    in PW by component, equatorial cold tongue, ice edge, against transport
    off
  - [x] 12.5. Ocean mask and basins (O-11)
  - [x] 12.6. Wind-driven gyre streamfunction per basin; western
    intensification in a closed basin
  - [x] 12.7. Gyre heat transport in the climate run
  - [x] 12.8. Earth run and close-out
- [x] 13. **Multi-rate scheduling**: `dt` from the CFL limit and a design
  maximum wind (O-13), rounded to divide the solar day; radiation and ocean
  transport every ~3 h (PLAN §4.6).
  - [x] 13.1. Step divides the planet's solar day, at least 24 steps a day;
    `--solar-day`, `--year-days`
  - [x] 13.2. Radiation every whole number of steps, within 3 h and an eighth
    of the day
  - [x] 13.3. Ocean transport every whole number of steps (the radiation's interval by default), under the mean wind; `--ocean-interval`
  - [x] 13.4. Close-out
- [x] 13.5. **Restart files**: save a spun-up state and start runs from it
  (a plain state dump; the versioned format is M4.2).
  - [x] 13.5.1. Restart file reader and writer; save and load for the dynamics, resuming bit for bit
  - [x] 13.5.2. Save and load for the physics, ocean and sea ice, resuming bit for bit
  - [x] 13.5.3. `run --save-restart` and `--restart`; warm start with changed settings
  - [x] 13.5.4. Close-out
- [x] 14. **Idealized planets**: aquaplanet, no tilt, fast and slow rotation,
  with assertions on zonal-mean wind and temperature; grid-imprinting check in
  long-run Held–Suarez, with a fix if visible (O-1).
  - [x] 14.1. Circulation diagnostics: overturning streamfunction, Hadley-cell
    edge, jets and cell counts in the `held-suarez` and `run` outputs
  - [x] 14.2. Grid-imprinting check in a long Held–Suarez run (O-1)
  - [x] 14.3. Imprinting fix: not needed for the dry dynamics (O-1)
  - [x] 14.4. Reference aquaplanet with Earth's tilt: trades, jets, Hadley
    edge, equator-to-pole contrast, the rain belt's seasonal swing
  - [x] 14.5. No tilt: no seasons, mirrored hemispheres, rain belt on the
    equator; grid imprint in the rain too small to fix (O-1, O-52)
  - [x] 14.6. Slow rotation: wider Hadley cell, jets further poleward, smaller
    contrast (O-53)
  - [x] 14.7. Fast rotation: narrower Hadley cell, a second belt of westerlies,
    larger contrast (O-53)
  - [x] 14.8. Close-out
- [ ] 15. **Performance pass**: speed 2 (one model week a second, 294 steps/s)
  for the full climate run (`fms-climate run`) at 2,562 cells. The default
  20,252 cells is timed at the start and at the end, and gets a target at the
  close-out if one is in reach (O-8, O-12, O-13, O-29, O-54).
  - [x] 15.1. Timing report in `run`: time per phase and solver
    iterations; a fixed benchmark run from a restart file
  - [x] 15.2. Baseline at 2,562 cells: thread counts, a profile, where the
    kernel time goes (O-54); first timing at 20,252 cells
  - [x] 15.3. Thread scheduling: fewer and larger parallel regions, small ones
    serial; the run sizes its thread pool to the grid and keeps idle threads
    spinning on large grids (O-12, O-54)
  - [x] 15.4. Allocation: scratch buffers reused, per-cell vectors on the
    stack, no allocation in a step (O-29)
  - [x] 15.5. Operator fusion in the dynamics and transport (O-12)
  - [x] 15.6. Helmholtz solver: cheaper iterations (O-13)
  - [x] 15.7. Column physics and radiation
  - [x] 15.8. Ocean, sea ice and the run's own sampling; the step's
    single-threaded loops on the pool at large grids
  - [x] 15.9. Close-out: final timings on a cold machine (346 steps/s at 2,562
    cells, 71 at 20,252); the target at 20,252 cells set at half of speed 1 and met

  On the branch `performance`: accuracy for speed. Each trade is judged
  against the model of 15.9, and the branch is merged or dropped at 15.17.
  - [x] 15.10. Thread priority on macOS: the time loop on a thread of the
    pool with a higher quality-of-service class than the others, so the
    step's serial stretches stay on a fast core (O-54). Measured at 1% of a
    step and not adopted
  - [x] 15.11. The yardstick: nine-year Earth runs of the unchanged model that
    differ only by a negligible change in CO₂, ten at 2,562 cells and eight at
    10,242; `scripts/yardstick.sh` runs a trial and compares it with them. A
    member against the others has 0 to 2 of 42 scalars standing out at 2,562
    cells; a run with CO₂ doubled has 21
  - [x] 15.12. A time step sized for a design wind of about 100 m/s instead
    of 120. Measured and not adopted: 12% faster at 2,562 cells with 2 scalars
    and 3 patterns standing out, and the run blew up at 10,242 cells (O-56)
  - [x] 15.13. The gyres solved every five days instead of daily. Adopted as
    the run's default (`--ocean-gyre-interval`): 2.4% of a run, within the
    members' own differences
  - [x] 15.14. The Helmholtz solver's tolerance 1e-6 instead of 1e-8 (O-13).
    Adopted as the default of the CLI's runs (`--solver-tolerance`): 3.1% of a
    run, within the members' own differences
  - [x] 15.15. The column physics on its own step of about half an hour,
    whatever the grid's step. Adopted (`--physics-interval`): 12% of a step
    at 10,242 cells, nothing at 2,562; with 15.13 and 15.14, 0 of 42 scalars
    and 1 of 91 patterns stand out at 10,242 cells
  - [x] 15.16. Saturation, Planck emission and powers from tables: kept,
    about 14% of a one-thread step at 2,562 cells, 0 of 42 scalars and 0 of 91
    patterns stand out. Coarser steps for the convective parcel: not adopted
    (4.6 K against the rule of 0.05 K), and the parcel lift's error at the
    lifting condensation level parked (O-57)
  - [x] 15.17. Close-out: the trades kept, together, against the model of
    15.9: 395 against 351 steps/s at 2,562 cells, 178 against 132 at 10,242,
    109 against 77 at 20,252 (0.88 of speed 1); the climate within the
    members' own at 2,562 cells, and at 10,242 cells except for 15.15's small
    warming, which is accepted (O-59); a nine-year run at the default step
    blew up at 10,242 cells (O-56). The branch merged
- [ ] 16. **Earth benchmark, part 1**, against `reference/earth` plus ERA5
  winds and temperatures aloft, with a tuning pass. The atmosphere and land
  are tuned with the sea held at observed temperatures, then the ocean is
  coupled. Experiments run at 2,562 cells and 10,242 cells has the final say.
  - [x] 16.1. The bottom layer's cold under polar inversions (O-58): the
    inversion watch and `--bottom-budget` in `run`; the heat crossing the bottom
    layer's top bounded at 4%; three nine-year runs at 10,242 cells with no jump over
    63 K (O-56)
  - [x] 16.2. Instruments and baseline: the prescribed sea (temperature and ice
    from observations) and the parameter overrides in `run`; sea-level pressure,
    10 m wind, seasonal maps, clear-sky fluxes, heating by process and eddy
    fluxes in the outputs; the NCEP layers and fluxes and the gridded references;
    `scripts/scorecard.py` and `EARTH.md`, with the baseline at 2,562 and 10,242
    cells (O-42)
  - [x] 16.3. Defects under the tuning: the parcel lift (O-57) and dry-soil
    buoyancy (O-32) fixed behind parameters that are off until reviewed; the
    energy residual explained (O-48); Held–Suarez surface winds and eddy
    fluxes against resolution, hyperdiffusion and layers (O-17, O-50, O-62)
  - [ ] 16.4. Radiation budget, sea prescribed: clear-sky longwave and the
    surface's downward longwave (O-19, O-24), clear-sky shortwave, the cloud
    effects' global sizes (O-25)
  - [ ] 16.5. Winds, sea prescribed: trades, westerlies and their stress,
    jets and temperatures aloft, subtropical highs (O-16, O-26, O-43)
  - [ ] 16.6. Water cycle, sea prescribed: evaporation and sensible heat,
    convective and large-scale rain, the subtropics and deserts, the Amazon,
    the rain belt and monsoons, orographic rain (O-22, O-24, O-32, O-34,
    O-35)
  - [ ] 16.7. Clouds' patterns and the land surface: cloud by region (O-25,
    O-35), land's seasonal range (O-31), snow and ice sheets (O-33, O-39),
    terrain smoothing (O-30)
  - [ ] 16.8. The coupled ocean and sea ice: heat transport (O-43), the
    Southern Ocean (O-47), gyres and straits (O-45, O-46), the tropics
    (O-51), sea ice (O-36, O-38), the spin-up preset against true time
    (O-44), the global temperature (O-23)
  - [ ] 16.9. Close-out, judged at 10,242 cells: idealized planets and doubled
    CO₂ rerun (O-52, O-53), the yardstick's members rerun (O-59), timings
    (O-55), the scorecard as a test, and the review of M2

## M3 — Hydrology, climate and vegetation
- [ ] 0. A heightmap importer, and `fms-climate` runs from a heightmap file
- [ ] 1. Downscaling onto the fine grid with a lapse-rate correction
- [ ] 2. Rolling monthly temperature and precipitation statistics
- [ ] 3. Köppen–Geiger classification, with agreement against Peel et al. 2007
- [ ] 4. Vegetation from the climate, as an output
- [ ] 5. Flow routing, depression filling, river extraction (routing in the
  crate shared with `fms-geo`)
- [ ] 6. Lakes and basins on the map
- [ ] 7. Earth benchmark, part 2: the Köppen agreement measured and reported,
  with no threshold; rivers and basins plausible; one week, time-boxed, on the
  subtropics' rain
- [ ] 8. Climate results in the form the viewer reads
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
- [ ] For the `fms` family:
  - [ ] `.fmsmap` v0 ([FMSMAP.md](../FMSMAP.md)): `fms-climate` runs from an
    `.fmsmap` file, and the viewer opens one
  - [ ] Export climate results into `.fmsmap`, including the variability,
    storm and flood statistics `fms-civ` reads
  - [ ] Layer states for imported layers (PLAN §4.9), with their validation:
    unstable drawn deserts fade, stable ones persist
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
