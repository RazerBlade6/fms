# Roadmap

What we've done and what we're doing next: only what, never how, why or results. How
things work is in [DESIGN.md](DESIGN.md), open issues (O-n) are in
[OBSERVATIONS.md](OBSERVATIONS.md), and what is wrong with the model's Earth is in
[FAULTS.md](FAULTS.md). Every step ends with an automated test or a visual check. A
finished step is one or two lines.

**Next:** M2.16's close-out (the tuning pass ends on 2026-12-02), then the review of M2.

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
- [ ] 16. **Earth benchmark, part 1**, against `reference/earth`, with a tuning pass. The
  atmosphere and land are tuned with the sea held at observed temperatures, then the
  ocean is coupled. Experiments run at 2,562 cells and 10,242 cells has the final say.
  - [x] 16.1. The bottom layer's cold under polar inversions: the heat crossing its top
    bounded (O-56, O-58).
  - [x] 16.2. Instruments and baseline: the prescribed sea, parameter overrides, the
    references, `scripts/scorecard.py` and [EARTH.md](EARTH.md) (O-42).
  - [x] 16.3. Defects under the tuning: the parcel lift (O-57), dry-soil buoyancy (O-32),
    the energy residual (O-48); Held–Suarez against resolution and layers (O-50, O-62).
  - [x] 16.4. Radiation budget, sea prescribed: the longwave anchored on observed columns
    outside runs; the shortwave and clouds fitted to CERES (O-19, O-63, O-64).
  - [ ] 16.5. The fault list worked as a loop ([FAULTS.md](FAULTS.md)), in place of the
    steps planned on the winds, the water cycle, and the clouds and land: one mechanism a
    turn, tested alone, then the refit chain (`scripts/earth_chain.py`). The defaults
    switched on 2026-11-24, 2026-11-26 and 2026-11-28. Ends on 2026-12-02 by the exit
    rule.
  - [ ] 16.8. The coupled ocean and sea ice: heat transport (O-43), the Southern Ocean
    (O-47), gyres and straits (O-45, O-46), the tropics (O-51), sea ice (O-36, O-38),
    the spin-up preset against true time (O-44), the global temperature (O-23)
  - [ ] 16.9. Close-out, judged at 10,242 cells: idealized planets and doubled CO₂ rerun
    (O-52, O-53), the yardstick's members rerun (O-59), timings (O-55), the scorecard as
    a test, and the review of M2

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
