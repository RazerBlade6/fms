# Roadmap

What we've done and what we're doing next: only what, never how, why or results. How
things work is in [DESIGN.md](DESIGN.md), open issues (O-n) are in
[OBSERVATIONS.md](OBSERVATIONS.md) (M3's, from O-90, in
[OBSERVATIONS-2.md](OBSERVATIONS-2.md)), and what is wrong with the model's Earth is in
[FAULTS.md](FAULTS.md). Every step ends with an automated test or a visual check. A
finished step is one or two lines.

**Next:** M3 steps 1 to 4, in stages.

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
Every step is shown on Earth and on one imagined world. Steps 1 to 4 are worked
together, in stages.
M3 closes on 2026-12-27; what is unfinished then goes under Later.
- [x] 0. Worlds from a file (`--world`): every planet setting, sea level, a
  turned heightmap and the turned Earth; other planets run within limits, their
  blow-ups diagnosed and the start's lapse rate scaled with gravity (O-103)
- [ ] 1. Downscaling onto the fine grid with a lapse-rate correction
  - [ ] 1.1 The operator on synthetic worlds: temperature with a lapse rate, rain
    with each climate cell's total kept
  - [ ] 1.2 Observed Earth on the model's grids (`fms-climate observed`): the
    lapse rate and the rain's form measured against ERA5
  - [ ] 1.3 In the run: temperature and rain on the terrain grid, as maps; the
    terrain grid's cost measured (O-101)
  - [ ] 1.4 Shown on Earth and the turned Earth at 10,242 cells
- [ ] 2. Rolling monthly temperature and precipitation statistics
  - [ ] 2.1 The rolling monthly normals on synthetic series
  - [ ] 2.2 In the run: sampled, written, and kept in restart files, with the
    run's state unchanged (O-96)
  - [ ] 2.3 The window and Earth's reference run measured (O-92, O-93)
- [ ] 3. Köppen–Geiger classification, with agreement against Peel et al. 2007
  - [ ] 3.1 The classifier: Peel et al.'s criteria, a class for every input
    (O-95)
  - [ ] 3.2 In the run: classes on the terrain grid, as a map and a table
  - [ ] 3.3 Earth's classes from ERA5 by the same criteria: calendar against
    model months (O-94), the climate grid's ceiling, and the model's agreement
  - [ ] 3.4 Agreement against Peel et al.'s own map
- [ ] 4. Vegetation from the climate, as an output
  - [ ] 4.1 The family's biome list drafted, and the rule that reads a biome off
    the climate's growing season, soil water and snow (O-104)
  - [ ] 4.2 In the run: biomes on the terrain grid, as a map and a table
  - [ ] 4.3 Shown on Earth and the turned Earth at 10,242 cells
- [ ] 5. Flow routing, depression filling, river extraction (routing in the
  crate shared with `fms-geo`)
- [ ] 6. Lakes and basins on the map
- [ ] 7. Earth benchmark, part 2: the Köppen agreement measured and reported,
  with no threshold; rivers and basins plausible; one week, time-boxed, on the
  subtropics' rain
- [ ] 8. The climate run as a library in `fms-sim`, with the climate results
  as fields the viewer reads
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
  - [ ] Timings on the six default layers (O-55)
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
