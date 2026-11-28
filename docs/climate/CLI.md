# Headless CLI (`fms-climate`)

`fms-climate` builds a world, runs it with no GUI, and renders fields as
equirectangular PNGs and GIFs. Output goes to `output/` by default (gitignored).
Use a release build: grid construction is ~10× slower in debug.

```sh
cargo build --release -p fms-climate
./target/release/fms-climate --help
```

## Commands

| Command | What it does |
|---|---|
| `fms-climate fields` | List every field: grid, element, units, size, description |
| `fms-climate dump -f NAME [-f NAME …]` | Run, then write `output/NAME.png` for each field |
| `fms-climate dump --all` | Same, for every field |
| `fms-climate animate [-f NAME]` | Run and write `output/NAME.gif`; defaults to a year of `planet.daily_insolation` |
| `fms-climate patterns` | Write analytic test fields to `output/patterns/`: solid-body and Rossby–Haurwitz winds, vorticity, stream function and an edge scalar. Checks that rendering of edge, vertex and vector fields is right |
| `fms-climate basins` | Print the sea mask's bodies and the ocean's basins for the world's terrain; write `sea_bodies.csv`, `basins.csv`, `basin_cells.csv` and PNGs of `terrain.sea`, `terrain.land_fraction` and `ocean.basin`; `--gyres` also solves the gyres for an analytic Earth-like zonal wind stress (trades, westerlies, polar easterlies, symmetric about the equator) and prints per connected component the basins, landmass groups, unknowns, iterations, residual and min and max Ψ in Sv, the ten largest landmasses' Ψ, and the Drake Passage transport; it writes `ocean.gyre_streamfunction.png` (zero is white, cells under half ocean are grey, and the colour range is capped at the 90th percentile of magnitude, the legend giving the largest value), `gyre_vertices.csv` and `gyre_groups.csv` |
| `fms-climate probe --lat LAT --lon LON -f NAME [-f NAME …]` | Record fields at one location over time; write a CSV and a line chart to `output/probe_<LOCATION>.{csv,png}` |
| `fms-climate williamson --case N` | Run Williamson shallow-water test case 2, 5 or 6 on the climate grid; write a GIF of the surface height and final-state PNGs to `output/williamsonN/` |
| `fms-climate baroclinic` | Run the two-layer dry core on a sheared jet seeded with small waves; write a GIF of surface pressure and final-state PNGs to `output/baroclinic/` |
| `fms-climate held-suarez` | Run the Held–Suarez dynamical-core benchmark; write zonal-mean profiles (CSV and chart), a summary, maps and a GIF to `output/held_suarez/` |
| `fms-climate params` | List every physics parameter that `run --set` and `--params` can change, one `name = value` per line with the value a run with the same options would use (106 names). The output is itself a valid `--params` file |
| `fms-climate radiation-check --columns FILE` | Feed the model's clear-sky radiation a file of columns and compare its outgoing longwave with CERES's and its downward longwave at the surface with NCEP's; see [Radiation check](#radiation-check) |
| `fms-climate run` | Run the model driven by radiation and moisture over slab ocean and land tiles on the world's planet; write final-year zonal means, a summary with the energy and water budgets, annual-mean maps and a GIF to `output/climate/` |

### Cell, edge and vertex fields

Fields are drawn per cell, so other elements are resampled first. The legend
title says which:

| Field | Drawn as |
|---|---|
| Cell | as is |
| Vertex | kite-area-weighted average onto cells (`… AT CELLS`) |
| Edge scalar | length-weighted average of each cell's edges (`… AT CELLS`) |
| Edge normal component (winds, currents) | vector rebuilt at cell centres (Perot's method); colour shows speed (`… SPEED`) and arrows show direction |

### Time

The world starts at the northern vernal equinox, at midnight at longitude 0.

- `dump --days D --hours H` runs `D` days plus `H` hours before rendering.
- `animate --days D --frames N` spreads `N` frames evenly over `D` days. The
  default span is one planet year.

The legend's date stamp is the time the fields were computed, which is the last
completed step. It ends with the northern hemisphere's astronomical season
(`N SPRING` …), which changes at the equinoxes and solstices.

After simulating, `dump` and `animate` print a timing report to stderr:
throughput (steps/s and simulated days/s), then each system's run count, total
time, mean time per run and share of all system time.

### Images

| Option | Default | Meaning |
|---|---|---|
| `--width W` | 1024 | Width in pixels; the map is `W × W/2`, plus a legend strip |
| `--range MIN,MAX` | data range | Fixed colour range (GIFs use one range for all frames) |
| `--smooth` | off | Blend between cell centres instead of drawing each cell flat. Prettier, but hides the true resolution. Ignored for categorical fields |
| `--out-dir DIR` | `output` | Where files go |
| `--fps N` | 12 | GIF frame rate (`animate` only) |
| `--vectors FIELD` | none | Overlay arrows from a vector field on any map, e.g. wind over temperature |
| `--no-arrows` | off | Draw no arrows, even for vector fields |
| `--arrow-spacing PX` | 28 | Approximate distance between arrows. Arrows thin out towards the poles so they stay evenly spaced on the sphere, and their length scales with speed (the legend gives the full-length speed) |

Colours come from each field's colour-scale hint. Elevation uses separate ocean
and land ramps, with sea level as a hard boundary. Non-finite values are magenta.

### World size

| Option | Default | Cells |
|---|---|---|
| `--terrain-frequency` | 160 | 256k (400 gives 1.6M) |
| `--climate-frequency` | 32 | 10k (16 gives 2.5k, 45 gives 20k) |
| `--steps-per-day` | 48 | 30-minute base step on Earth |

### Planet

| Option | Default | Meaning |
|---|---|---|
| `--co2 PPM` | 420 | Atmospheric CO₂, 0–100,000 ppm |
| `--surface-pressure BAR` | 1.013 | Surface pressure, 0.1–10 bar |
| `--obliquity DEG` | 23.44 | Axial tilt |
| `--eccentricity E` | 0.0167 | Orbital eccentricity |
| `--solar-day H` | 24 | Solar day, noon to noon, in hours, 4–240 |
| `--year-days D` | 365.2422 | Length of the year in solar days, 20–5,000 |

Values outside the ranges are clamped with a warning (PLAN §4.1).

### Terrain

Without a heightmap the world is a blank ocean, 4000 m deep everywhere.
`--continent` (accepted by every command) makes the terrain one idealized
rectangular continent with a mountain ridge near its west coast.
`--heightmap FILE` (likewise) makes a global equirectangular heightmap the
terrain. Reading worlds from `.fmsmap` files arrives with M3 step 0:

| Option | Meaning |
|---|---|
| `--heightmap FILE` | A GeoTIFF (`.tif`, `.tiff`) or greyscale PNG (`.png`) covering the whole globe, north up. Values are metres above sea level, negative below |
| `--heightmap-range MIN,MAX` | PNG only: the elevations (m) of black and white. 8- and 16-bit PNGs both work |

For Earth, `scripts/fetch-etopo.sh` downloads ETOPO 2022 (60 arc-second, ice
surface, about 470 MB) to `data/`, which is gitignored:

```sh
./scripts/fetch-etopo.sh
fms-climate dump -f terrain.elevation --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif
```

GeoTIFFs must be in latitude/longitude. Both pixel-is-area and pixel-is-point
(grid-registered) files work, and a repeated column at +180° is dropped. Plain
TIFFs with no georeferencing are read like a PNG. Files much finer than the grid
are box-averaged while reading, down to about 4 pixels per terrain-cell spacing,
which keeps memory low. Each terrain cell then takes the area-weighted mean of
the pixels inside it, or a bilinear sample at its centre if the file is so
coarse that no pixel centre falls inside.

The importer sets `terrain.elevation`. These fields are derived from it:

| Field | Grid | Meaning |
|---|---|---|
| `terrain.slope` | terrain | Surface slope (m per m; the sea surface is flat) |
| `terrain.sea` | terrain | 1 where the cell is sea: at or below zero, in the world ocean or a body of at least 0.005% of the sphere |
| `terrain.land_fraction` | climate | Fraction of the cell that is land (not sea, see `terrain.sea`) |
| `terrain.surface_height` | climate | Mean surface height: land, or sea level over ocean |
| `terrain.surface_height_stddev` | climate | Spread of surface height inside the cell (sub-grid mountains) |
| `terrain.mean_slope` | climate | Mean slope of the terrain cells inside |

### Shallow-water test cases

`fms-climate williamson` runs the single-layer shallow-water model (the core the GCM is
built from) on the climate grid, using the standard test cases of Williamson
et al. (1992). It ignores the planet: the cases fix Earth's radius, rotation
and gravity.

| Case | Flow | Standard length | What to look for |
|---|---|---|---|
| 2 | Steady zonal flow in geostrophic balance | 5 days | Nothing should change; `sw.height_error` shows the error against the exact solution |
| 5 | Zonal flow over a 2 km conical mountain | 15 days | A Rossby wave train downstream of the mountain (30° N, 90° W) |
| 6 | Rossby–Haurwitz wave, wavenumber 4 | 14 days | The pattern moves east at ~11.6°/day without changing shape |

| Option | Default | Meaning |
|---|---|---|
| `--case N` | required | 2, 5 or 6 |
| `--alpha DEG` | 0 | Case 2: tilt of the flow relative to the poles (45 sends it over the pentagons) |
| `--days D` | the case's standard length | How long to run |
| `--frames N`, `--fps N` | 61, 12 | GIF frames (including the start) and speed |
| `--semi-implicit` | off | Step with semi-implicit leapfrog (implicit gravity waves, RAW filter) instead of RK4. The step is then limited only by the wind and the Coriolis term: 5–7× longer |
| `--courant C` | 0.5 (RK4), 0.6 (semi-implicit) | Time step as a fraction of the stability limit. For RK4 the limit is gravity waves plus wind; semi-implicit uses the case's peak wind over the run |

Outputs: `sw.surface_height.gif` (with wind arrows), and PNGs of the final
`sw.surface_height`, `sw.vorticity`, `sw.wind` and, for case 2,
`sw.height_error`. The run prints the time step, speed, and the relative change
in total mass (round-off) and energy (a tiny change from the time stepping).
Semi-implicit runs also print the mean conjugate-gradient iterations per step.
Use `--climate-frequency` for resolution, and a small `--terrain-frequency`
(e.g. 90) to skip building the unused fine grid.

### Baroclinic storms

`fms-climate baroclinic` runs the two-layer dry dynamical core (semi-implicit, with
∇⁴ hyperdiffusion) on the climate grid. It starts from a zonal jet in
gradient and thermal-wind balance (faster aloft, colder poles), seeds zonal
waves 4–8 at 45° N and S, and lets baroclinic instability grow them into
mid-latitude storms. They become visible after about 5 days, peak around
day 17, and then slowly decay. There is no surface friction yet (that comes
with Held–Suarez), so the eddies drive lower-layer westerlies of 40+ m/s,
and polar surface pressure falls to ~840 hPa to balance them.

| Option | Default | Meaning |
|---|---|---|
| `--shear U` | 30 | Upper minus lower layer wind at the equator (m/s). Unstable above ~11 m/s |
| `--stability K` | 40 | Upper minus lower layer potential temperature (K) |
| `--seed K` | 0.5 | Amplitude of each seeded wave (K) |
| `--days D` | 30 | Simulated days |
| `--frames N`, `--fps N` | 121, 12 | GIF frames and speed |
| `--max-wind U` | 120 | Design maximum wind for the time step (m/s) |
| `--diffusion-order N` | 4 | Hyperdiffusion order: 4 (∇⁴), 6 or 8 |
| `--e-folding H` | auto | Damping time of the shortest resolved wave (hours). Default: the strongest the step allows with a 2× margin (about 5 h at 20k cells). See [OBSERVATIONS.md](OBSERVATIONS.md) O-17 |
| `--inviscid` | off | No hyperdiffusion: fronts and vortices collapse to the grid scale |
| `--solver-tolerance T` | 1e-6 | Relative residual at which the Helmholtz solver stops (the library's default is 1e-8). Also applies to `fms-climate held-suarez` and `fms-climate run`. See [OBSERVATIONS.md](OBSERVATIONS.md) O-13 |

Outputs in `output/baroclinic/`:
- `dyn.surface_pressure.gif`, with lower-layer wind arrows;
- PNGs of the final `dyn.surface_pressure`, `dyn.theta_lower`,
  `dyn.vorticity_lower`, `dyn.wind_upper` and `dyn.wind_lower`;
- `diagnostics.csv`, four samples per day. Columns: total mass, θ, kinetic
  and total energy, the energy removed by diffusion so far, the relative
  drifts, the energy-budget residual (energy change not explained by
  diffusion, i.e. time-stepping error), max wind, and the surface-pressure
  and θ ranges;
- `timing.csv` and `solver.csv`, the timing report below.

After the time loop, `baroclinic`, `held-suarez` and `run` print a timing
report to stderr: the steps, the threads (and how many spin when idle) and
the cells, the loop's wall time by phase (ms a step, share, calls), then the
Helmholtz solver's iterations by vertical mode, for this run's steps only. Phases marked `∥` run side by side, so their times overlap.
`timing.csv` has the phases as `phase,level,side_by_side,seconds,calls`, the
first row the whole loop with the steps as its calls; `solver.csv` has a row
per mode. `run` ends with a line splitting the whole run into setup, time
loop and output.

The state is checked after every step. The run stops if any value isn't
finite, a wind passes the step's Courant limit (`--max-wind` / 0.6, about
200 m/s by default), or surface pressure or θ leaves generous physical
bounds. The error says what failed, where and when. A dump goes to
`output/baroclinic/blowup/`:
- `report.txt`: the problem, its location, the run settings, the last
  healthy state's extremes, and the last 12 diagnostics samples;
- `diagnostics.csv`;
- PNGs of the last healthy state.

The GIF up to that point is written as usual.

### Held–Suarez benchmark

`fms-climate held-suarez` runs the standard test of dry dynamical cores (Held &
Suarez 1994) on the layered model (two layers by default). Temperature relaxes toward a zonally
symmetric equilibrium (warm equator, cold poles, a 200 K stratosphere), and
Rayleigh friction damps winds near the surface. Starting from rest, jets and
baroclinic eddies develop by themselves. After a spin-up, the run averages
the zonal-mean climate. The forcing is averaged over each layer's mass, so
with two layers the lower gets friction at 0.3/day and the upper none.

| Option | Default | Meaning |
|---|---|---|
| `--days D` | 1200 | Simulated days, including spin-up |
| `--spinup D` | 200 | Days left out of the statistics |
| `--ice-sheet-start-temperature K` | 267 | Land whose start temperature is below this begins as an ice sheet (O-39) |
| `--terrain-smoothing N` | 10 | Smoothing passes over the terrain the atmosphere sees; 0 for plain cell means (unstable on Earth, O-33) |
| `--freeze-dry-humidity Q` | 0.003 | Specific humidity (kg/kg) below which low cloud thins; 0 for none |
| `--bands N` | ~1 per grid spacing | Latitude bands for zonal means |
| `--imprint-block D` | 50 | Days per block for the grid-imprint check |
| `--movie-days D` | 30 | The GIF covers the last `D` days |
| `--frames N`, `--fps N` | 121, 12 | GIF frames and speed |
| `--max-wind U` | 80 | Design maximum wind for the time step (m/s) |
| `--diffusion-order N`, `--e-folding H`, `--inviscid` | 4, auto, off | Hyperdiffusion, as for `fms-climate baroclinic` |
| `--levels S,…` | 0.5 (`fms-climate run`: 0.125,0.25,0.4,0.6,0.85) | Interior layer interfaces in σ, top down: `0.125,0.25,0.4,0.6,0.85` is the climate's six layers, thin at the top and with a thin bottom one (the climate's boundary layer), `0.25,0.5,0.85` the four it had until 2026-11-24, `0.2,0.4,0.6,0.8` five equal ones (at most 16 layers) |

With more than two layers, "upper" in the maps, tables and charts means the
layer holding 250 hPa (the jets) and "lower" the lowest layer.

The benchmark run is `fms-climate held-suarez --terrain-frequency 64 --climate-frequency 32`
(10k cells, ~30 minutes). Total energy settles by about day 300 (the free
atmosphere relaxes over 40 days), so the default 200-day spin-up, HS94's,
leaves a small upward drift in the energy budget. Outputs in
`output/held_suarez/`:
- `zonal_mean.csv` and `zonal_mean.png`: time-mean zonal-mean eastward wind
  and temperature in each layer, and surface pressure, by latitude, then each
  layer's `dyn.wind_east_lN`, `dyn.wind_north_lN` (m/s) and `dyn.temperature_lN` (K),
  with `l1` the top layer;
- `eddy_fluxes.csv`: the eddy fluxes of momentum and heat by band and layer, as for
  `fms-climate run` without the humidity columns;
- `overturning.csv` and `overturning.png`: time-mean northward mass flux
  (kg/s, summed from the top down; positive is northward aloft) at each
  interior layer interface, one row per latitude-band boundary;
- `circulation.csv`: the summary's circulation measures as `measure,value` rows:
  `hadley_strength_kg_s`, `hadley_latitude_deg`, `hadley_edge_deg`, `cells`, `trades_edge_deg`, `jets`,
  `jet_speed_m_s`, `jet_latitude_deg`, `westerly_belts`, `westerlies_speed_m_s`,
  `westerlies_latitude_deg`, each with a
  `_south` and a `_north` row;
- `imprint.csv`: one row per field (`surface_pressure`, `temperature_lower`,
  `east_wind_upper`, `north_wind_lower`), in the field's units (Pa, K, m/s). Columns:
  `field`, `units`, `samples_a`, `samples_b`, `rms`, `zonal`, `noise`, `covariance`,
  `persistent`, `correlation`, `locked`, `covariance_even_even`,
  `covariance_even_odd`, `covariance_odd_even`, `covariance_odd_odd`, `transient`,
  `pentagon`, `ring`, then `wave_1` to `wave_12`;
- `imprint.<field>.png`: the time mean minus its local zonal mean, for each of
  the four fields;
- `imprint.<field>.locked.png`: the part of that with the grid's symmetry, same
  colour range;
- `summary.txt`: the jets in each hemisphere, how far north and south
  differ, the overturning cells, Hadley-cell edge, where the trades end,
  and the energy budget after spin-up in W/m² (Newtonian heating,
  friction, diffusion and the time-stepping residual), and a grid-imprint block;
- `diagnostics.csv`, the GIF of surface pressure over the last days, and maps
  of the final state, as for `fms-climate baroclinic`, including the blow-up dump.

The `--max-wind`, `--diffusion-order`, `--e-folding`, `--inviscid`,
`--solver-tolerance` and `--levels` options also apply to `fms-climate baroclinic` (two layers only; its
design wind defaults to 120 m/s) and `fms-climate run`.

A caution on `--levels` for `fms-climate run`. The model's defaults (the working set, see
below) are fitted on the six default layers. On other layer counts the longwave gives a
different answer: the same column cut into four and into six layers has an outgoing
longwave 8.3 and 11.1 W/m² above its two-layer value (it was 2.3 and 4.9 with the old
constants), so a moist run on fewer layers is not the tuned model
([OBSERVATIONS.md](OBSERVATIONS.md) O-81).

### Climate

`fms-climate run` runs the layered model (six layers by default since 2026-11-24, the
bottom one a boundary layer with surface drag, bulk fluxes and entrainment; its physics
assumes a thin bottom layer, see `--levels`) driven by sunlight, radiation and
moisture (evaporation, convection, condensation, rain and snow, clouds)
instead of an idealized forcing ([DESIGN.md](DESIGN.md)), on the world's planet: its
orbit, day length, gravity, CO₂ and surface pressure (`--co2`,
`--surface-pressure`, the sea-level value). The atmosphere flows over the
world's terrain (`--continent`, `--heightmap`), lightly smoothed
([OBSERVATIONS.md](OBSERVATIONS.md) O-30). Each cell has an ocean tile, a
50 m mixed layer over a 150 m deep layer, with heat moving by horizontal
diffusion and convective adjustment, Ekman and eddy transport, wind-driven
gyres, and sea ice, and in
proportion to its land fraction a land tile, so a skin over a
1 m soil heat store with a 150 mm bucket of soil water and a snow pack. A
world with no land is an aquaplanet (see also O-22, O-24, O-25). The run starts at rest from a single-column radiative–convective
equilibrium with its humidity, in hydrostatic balance with the terrain, and
averages the final year. The two-layer single column (its cold start, the `rcm` example)
keeps the constants it was calibrated with, not the new defaults (O-81). The ocean takes decades to settle, so by default the
run jumps the ocean ahead. With currents, the deep layer alone is moved: at the
ends of years 4 and 7 its change over that year is repeated for 20 more, moving
no temperature over 3 K, and two true-time years follow. On a tilted aquaplanet
at 642 cells year 9 is within 0.3 K of year 40 of true time in every 10° band
(O-44). Without currents both layers jump at the ends of years 2, 3 and 4, by
three years each. Use `--ocean-jumps 0 --years 40` as the true-time check. The
first line of `summary.txt` records the schedule.

| Option | Default | Meaning |
|---|---|---|
| `--years Y` | 9, or 6 without currents | Simulated years; statistics from the last one |
| `--ocean-jumps N` | 2, or 3 without currents | Years that end with an ocean jump; 0 for true time. At least two years must follow the last jump |
| `--jump-years Y` | 20, or 3 without currents | Years of the ocean's change added by each jump |
| `--jump-limit K` | 3 | Most any ocean temperature may change in one jump (K) |
| `--jump-layers both\|deep` | deep, or both without currents | Which ocean layers a jump moves |
| `--jump-first-year N` | 4, or 2 without currents | The first year that ends with a jump |
| `--jump-every N` | 3, or 1 without currents | Years from one jump to the next |
| `--ocean-diffusivity D` | 2000 | Horizontal heat diffusivity of the ocean at Earth's rotation, m²/s; 0 for none. The paper's code uses 6250 without eddy transport |
| `--no-ocean-convection` | off | Let a mixed layer colder than the deep layer stay on top |
| `--no-ocean-ekman` | off | Turn off Ekman transport: the wind-driven flow in the mixed layer, blending into Sverdrup transport near the equator, returned by the deep layer, with upwelling between |
| `--no-ocean-sverdrup` | off | No Sverdrup transport, so the flow near the equator is frictional only; ignored with `--no-ocean-ekman` |
| `--no-ocean-gyres` | off | Turn off the wind-driven gyres: the Stommel streamfunction round each basin, with the island rule, carried in both layers |
| `--ocean-gyre-depth H` | 700 | Depth the gyre flow is spread over, m; the mixed and deep layers carry their share of it |
| `--ocean-gyre-friction R` | 2e-6 | Friction of the gyre balance, s⁻¹; ignored with `--no-ocean-gyres` |
| `--ocean-gyre-interval DAYS` | 5 | Model days between two solves of the gyres; 1 solves them daily. Ignored with `--no-ocean-gyres` |
| `--ocean-interval H` | radiation's interval | Hours between the ocean's transports, rounded to whole steps; 0 for every step. The surface heat exchange and sea ice still run every step |
| `--physics-interval MINUTES` | 30 | Minutes between two evaluations of the column physics (convection, condensation, clouds and the surface fluxes), rounded to whole steps and held in between; 0 for every step. Every radiation step is one, and radiation's steps are rounded down to a multiple of it. Their tendencies, the drag on the winds, the surface's heat and the budgets still apply every step |
| `--boundary-top-excess X` | 0.04 | The potential temperature of air crossing the bottom layer's top is kept within this share of that of the layer it leaves (the dynamics carry the mean of the two layers'; 0 is upwind), and the difference comes back as heat between the two layers. `inf` for no bound (the model as it was, O-58). With `surface_layer.top_profile`, which is on by default, the shares across the layer's top come from the in-layer profiles instead and this value matters only as `inf` |
| `--no-ocean-eddies` | off | Turn off Gent–McWilliams eddy transport: the flow in the mixed layer down the slope of the isotherms, returned by the deep layer |
| `--ocean-deep-start-limit K` | 277.15 | Without currents, the deep layer starts no warmer than this; ignored with currents |
| `--no-ice-albedo` | off | Sea ice and its snow take open water's albedo: no ice-albedo feedback |
| `--no-ice-sheet` | off | Land that stays snow-covered keeps seasonal snow's albedo and roughness |
| `--ice-sheet-start-temperature K` | 267 | Land whose start temperature is below this begins as an ice sheet (O-39) |
| `--terrain-smoothing N` | 10 | Smoothing passes over the terrain the atmosphere sees; 0 for plain cell means (unstable on Earth, O-33) |
| `--freeze-dry-humidity Q` | 0.003 | Specific humidity (kg/kg) below which low cloud thins; 0 for none |
| `--bands N` | ~1 per grid spacing | Latitude bands for zonal means |
| `--movie-days D`, `--frames N`, `--fps N` | 30, 121, 12 | GIF of the last days |
| `--max-wind U` | 120 | Design maximum wind for the time step (m/s) |
| `--diffusion-order N`, `--e-folding H`, `--inviscid` | 4, auto, off | Hyperdiffusion |
| `--solver-tolerance T` | 1e-6 | Relative residual at which the Helmholtz solver stops |
| `--threads N` | by the grid | Threads. Default: every core from 8,192 cells; below, one for every 256 cells (10 at 2,562); `RAYON_NUM_THREADS` if set |
| `--idle spin\|sleep` | by the grid | What threads without work do between a step's parallel regions. `spin` keeps all but one looking for work, which is faster on large grids and holds every thread's core busy for the whole run. Default: `spin` from 8,192 cells with every core in use, otherwise `sleep` |
| `--bottom-budget LAT,LON,RADIUS` | none | Every step, for each cell within RADIUS degrees of the point, write the bottom layer's heat budget by term to `bottom_budget.csv`. Costs a hyperdiffusion evaluation and the physics' cell fields every step |
| `--stop-after N` | none | Stop after N steps and write only the timing report and the inversion watch: for timing a grid whose year is long |
| `--save-restart FILE` | none | Write the run's final state to FILE when it reaches its last step, before the maps and summary |
| `--restart FILE` | none | Start from a state saved by `--save-restart`. `--years` counts from the restart and may be 1 |
| `--fixed-sea-temperature` | off | Hold the sea temperatures at the Aqua-Planet Experiment's CONTROL profile (a function of latitude alone: 27 °C at the equator, 0 °C poleward of 60°) instead of running the ocean. See below |
| `--prescribed-sea FILE` | none | Hold the sea temperature and sea-ice cover at the values in FILE through the year instead of running the ocean (built by `scripts/build_prescribed_sea.py`). Conflicts with `--fixed-sea-temperature`. See below |
| `--prescribed-ice-thickness M` | 1.5 | Thickness of the ice wherever `--prescribed-sea` puts some, the same everywhere; within the sea ice's `min_thickness` to `max_thickness` |
| `--set NAME=VALUE` | none | Set a physics parameter by its dotted name (`radiation.co2_width`, `moisture.clouds.albedo`, `ocean.ice.freezing`, …); a number, `true`/`false` or `a,b` for a pair. Repeatable. See `fms-climate params` |
| `--params FILE` | none | Read physics parameters from FILE, one `name = value` per line (`#` comments and blank lines allowed). Applied before any `--set` |
| `--monthly-cells` | off | Also write `monthly_cells.csv` |
| `--imprint-block D` | off | Run the grid-imprint check of `fms-climate held-suarez` over this run, in blocks of `D` days |
| `--imprint-spinup D` | 200 | Days after the run's start left out of the imprint check; ignored without `--imprint-block` |

In the layered runs (`run`, `held-suarez`, `baroclinic`) a day is the planet's
solar day. The step divides it, with at least 24 steps a day, and radiation runs every
whole number of steps within 3 h and an eighth of the day. Rates in mm/day are per
86,400 s on every planet. The first line of the description printed at the start
(and kept in `summary.txt`) gives the steps per solar day, the radiation, physics and ocean transport intervals.

**Prescribed sea.** Two options hold the sea instead of running the ocean. Neither
has currents or ocean jumps (the jump options are ignored, and `--years` may be any
number above 1), and the orbit is unchanged. The planet is not in balance: the sea
takes up whatever arrives, so the summary's energy line names "the prescribed sea's
uptake" in place of "surface uptake". `ocean_heat_transport.csv` and `.png`, and the
maps `ocean.deep_temperature`, `ocean.gyre_streamfunction` and `ocean.gyre_heating`,
are not written.

- `--fixed-sea-temperature` holds the sea at the Aqua-Planet Experiment's CONTROL
  profile. It needs a world with no land (an error otherwise), has no sea ice and
  cannot be combined with `--restart` or `--save-restart`.
- `--prescribed-sea FILE` holds the sea temperature and the ice cover at the values
  in FILE, on any world. The file is `FMSSEA 1 <nlat> <nlon> <nslices>` on one line,
  then little-endian `f32`: the sea temperature (K), then the ice cover (0–1), each
  as slice × latitude × longitude on a regular grid, every value finite. Slice `s`
  is centred `(s + ½)/nslices` of the year after the northern vernal equinox; the
  model interpolates linearly in time between slice centres, and each cell takes the
  area-weighted mean of the file's points inside it. `scripts/build_prescribed_sea.py`
  builds the Earth's from ERA5 (1° grid, twelve slices): it writes the committed
  compact copy `reference/earth/prescribed_sea.npz` and, from that copy, the file the
  model reads (`--out FILE`, default `data/reference/prescribed_sea.bin`);
  `--from-reference` rebuilds the file from the committed copy alone, with no raw data. The ice is
  `--prescribed-ice-thickness` thick, and keeps the model's own surface temperature
  and snow. Land runs as in a coupled run. The energy budget's surface term is the
  land's uptake plus the prescribed sea's. Restarts work. `summary.txt` gains a line
  on how closely the held sea matches the file's values.

**Grid imprint.** `--imprint-block` runs the check described under
Held–Suarez benchmark, from `--imprint-spinup` days after the run's
start to its end, on the four dynamics fields and on `atm.precipitation` and
`atm.evaporation` (mm/day) and `rad.surface_temperature` (K). The check is not saved
in restart files, so after `--restart` it covers the new run only. With land the
residuals hold the land's pattern as well as any of the grid's (the summary says so).
With a prescribed sea, the surface temperature's `locked` value is only the zonal
fit's residual of the prescribed profile.

**Restarts.** `--save-restart` saves the state at the end of a run, so a spin-up
can be run in legs or a changed setting tried from a spun-up climate.
`--restart` starts from that state. Every setting comes from the command line,
never from the file: the run is built as a fresh one and the file is loaded
over it. `--years` counts from the restart, and the statistics come from its
last year. Steps, days, years and months go on from the file's. The run reports
on stderr and in `summary.txt` either "an exact continuation" or "a warm start
... not an exact continuation", with a line for each adaptation. A start is warm
when the state is adapted: for a changed time step, radiation or ocean-transport
interval, or ocean-jump schedule, or Ekman transport, eddy transport, gyres or
sea ice switched on or off (one switched on starts fresh, one switched off is
dropped). A file from another grid, other σ levels or a different land
fraction, a file with no physics state, and a file that is not a restart or is
damaged are refused. With `--save-restart` the check that two true-time years
follow the last ocean jump is a warning, not an error, so a spin-up can be run
in legs; it applies to the end year, the years already run plus `--years`.

- The outputs cover only the new run, and replace those of an earlier run
  written to the same `--out-dir`. `monthly_zonal.csv` and `rain_belt.csv` hold
  only the new months, with their absolute year and month numbers.
- A run that blows up saves nothing.
- A restart file holds one more array, the shortwave's split by sky; older files
  still load.
- An exact continuation (bit for bit, on any thread count) needs the same
  settings and the same build. The settings note says that something differs,
  not which setting.

Outputs in `output/climate/`:
- `summary.txt`: final-year global means (surface temperature, absorbed
  sunlight, outgoing longwave, planetary albedo; clouds and their radiative
  effects; water vapour, layer humidities, precipitation, evaporation; the
  surface's energy budget), the planet's energy budget (net input at the top
  of the atmosphere = atmosphere uptake, enthalpy and latent + slab uptake +
  kinetic energy removed by friction and diffusion + a time-stepping
  residual) and its water budget (change = evaporation − precipitation +
  the time filter's trace + a round-off residual), and the circulation (the
  overturning cells, Hadley-cell edge, trades' edge, jets, the lowest
  layer's equator-to-pole temperature contrast, and the rain belt's annual
  mean, furthest north and south with their months, and swing; and the largest
  seasonal range of surface temperature within 60° of the equator, with its
  latitude), an inversion block (the largest jump in potential temperature across the lowest
  interface, cell-steps and cells over 63 K, the bottom layer's sawtooth, the most top-heavy
  pair of layers aloft), a line "More global means: …" (clear-sky fluxes at the top,
  the surface's downward longwave and sunlight and net heat, large-scale, convective
  and orographic rain, the 10 m wind speed and sea-level pressure), and, with
  `--imprint-block`, a grid-imprint block;
- `inversions.csv`: the inversion watch as `measure,value` rows (also written by `--stop-after`
  and by the blow-up dump); covers the run's own steps, not saved in restart files;
- `bottom_budget.csv` (with `--bottom-budget`): one row per step and cell round the point, the
  bottom layer's heat budget in W/m²: centred tendency, horizontal advection, the vertical term
  (and the ascent, kg m⁻² s⁻¹), hyperdiffusion, radiation, sensible heat, entrainment, the
  bound's heat (`interface`), the emission lag, moist heating and the residual, with context
  columns;
- `zonal_mean.csv` and `zonal_mean.png`: winds, layer temperatures and
  every summarised physics field by latitude, with the new columns listed under
  `annual_cells.csv`; the chart shows surface
  temperature, winds, net radiation, precipitation, evaporation and cloud;
- `overturning.csv` and `overturning.png`: time-mean northward mass flux
  (kg/s, summed from the top down; positive is northward aloft) at each
  interior layer interface, one row per latitude-band boundary;
- `circulation.csv`: the summary's circulation measures as `measure,value` rows:
  `hadley_strength_kg_s`, `hadley_latitude_deg`, `hadley_edge_deg`, `cells`, `trades_edge_deg`, `jets`,
  `jet_speed_m_s`, `jet_latitude_deg`, `westerly_belts`, `westerlies_speed_m_s`,
  `westerlies_latitude_deg`, each with a
  `_south` and a `_north` row, then `equator_pole_contrast_k`, `rain_belt_mean_deg`,
  `rain_belt_north_deg`, `rain_belt_north_month`, `rain_belt_south_deg`,
  `rain_belt_south_month`, `rain_belt_swing_deg`, `tropical_rain_mm_day` and
  `subtropical_rain_mm_day`, `seasonal_temperature_range_k` and
  `seasonal_temperature_range_latitude_deg` (empty before 12 months have
  completed);
- `imprint.csv`, `imprint.<field>.png` and `imprint.<field>.locked.png` with
  `--imprint-block`, in the formats of `fms-climate held-suarez`, for the seven fields
  named under Grid imprint;
- `rain_belt.csv` and `rain_belt.png`: one row per month of the run, with
  `year,month,centroid_latitude_deg,tropical_rain_mm_day,subtropical_rain_mm_day`:
  the rain belt's latitude (the centroid of rain within 20° of the equator) and the
  mean rain within 10° of the equator and at 20°–30°; the chart shows the
  belt's latitude over the final 12 months (months count from the northern
  spring equinox);
- `ocean_heat_transport.csv` and `ocean_heat_transport.png`: northward ocean
  heat transport across each latitude by Ekman transport, eddies, gyres and diffusion,
  and their total (PW);
- `ocean.basin.png`: the ocean's basins, written at the start;
- `ocean.gyre_streamfunction.png` and `ocean.gyre_heating.png`: the gyre
  streamfunction and the mean heating the gyres give each cell (zero is white, cells
  under half ocean are grey, and the colour range is capped at the 90th percentile of
  magnitude; the legend gives the largest value);
- final-year mean maps: `rad.surface_temperature`, `rad.outgoing_longwave`,
  `rad.absorbed_shortwave`, `atm.water_vapour`, `atm.precipitation`,
  `atm.evaporation`, `atm.cloud_cover`, `atm.relative_humidity_lower`,
  `rad.shortwave_cloud_effect`, `rad.longwave_cloud_effect`, `land.ice_sheet`;
- `annual_cells.csv`: final-year means of the mapped fields for every cell, with
  its latitude, longitude, land fraction and the height the atmosphere sees, to
  compare runs over part of the map. After the earlier columns come these, which
  `zonal_mean.csv` also has: `atm.sea_level_pressure` (hPa), `atm.wind_10m_east`,
  `atm.wind_10m_north` and `atm.surface_wind` (the speed) (m/s),
  `atm.surface_stress_north` (N/m²), `rad.clear_outgoing_longwave` and
  `rad.clear_absorbed_shortwave` (W/m², at the top), `rad.surface_downward_longwave`,
  `rad.clear_surface_downward_longwave`, `rad.surface_downward_shortwave`,
  `rad.surface_upward_longwave` and `atm.surface_net_heat` (W/m²),
  `atm.large_scale_precipitation` (mm/day), `dyn.surface_pressure` (Pa), then for
  each layer `l1` (top) to `l4`: `dyn.temperature_lN` (K), `dyn.wind_east_lN` and
  `dyn.wind_north_lN` (m/s), `atm.specific_humidity_lN` (kg/kg) and
  `atm.relative_humidity_lN` (0–1);
- `monthly_zonal.csv`: monthly zonal means over the whole run, with each
  band's share of the planet; ice cover and volume are per unit of the band's
  whole area. It has the same new columns, and also `rad.shortwave_cloud_effect`
  and `rad.longwave_cloud_effect` (W/m²), `atm.latent_heat_flux` and
  `atm.sensible_heat_flux` (W/m²), `atm.water_vapour` (kg/m²), `atm.evaporation`
  and `atm.convective_precipitation` (mm/day);
- `global_means.csv`: `field,units,global,land,sea`, one row per `annual_cells.csv`
  field: its final-year mean over the planet, over the land and over the sea, by
  area (a cell counts towards land by its land fraction and towards sea by the rest;
  empty where there is none);
- `heating_zonal.csv`: `latitude_deg,layer,sigma_mid`, then each layer's
  final-year mean heating in K/day by band, split by process: `shortwave`,
  `longwave`, `clear_shortwave`, `clear_longwave`, `convection`, `condensation`,
  `boundary_layer`, `top_bound`, `dissipation` and `physics_total`. The clear-sky
  columns are not part of the total, which is the sum of the others. `top_bound` is
  the heat returned by the bound on the transport across the bottom layer's top
  (`--boundary-top-excess`); `sigma_mid` is the layer's mid-σ and layers count
  from 1 at the top;
- `eddy_fluxes.csv` (also written by `fms-climate held-suarez`): for each band
  and layer (`latitude_deg,layer,sigma_mid`), the time-mean zonal-mean wind
  `u_mean`, `v_mean` (m/s), temperature `t_mean` (K) and humidity `q_mean`
  (kg/kg; `run` only), then the northward fluxes of eastward momentum `uv_*`
  (m²/s²), heat `vt_*` (K m/s) and moisture `vq_*` (kg/kg m/s; `run` only), each as
  `_total` and its three parts `_mean_flow`, `_stationary` and `_transient`, and
  `eddy_kinetic_energy` (m²/s², the transient part). With `[·]` the zonal mean
  and an overbar the time mean, the total is `[mean(uv)]`, the mean flow
  `[ū][v̄]`, the stationary eddies `[ū v̄] − [ū][v̄]` and the transient eddies
  `[mean(uv) − ū v̄]`; the same for `vT` and `vq`; and the energy is
  `½[mean(u²) − ū² + mean(v²) − v̄²]`. The samples are the four a day of the final
  year (`held-suarez`: after the spin-up);
- `monthly_cells.csv` (with `--monthly-cells`): `month,cell`, then the month's
  means in each cell, for the final 12 months, of `rad.surface_temperature`,
  `atm.surface_air_temperature`, `atm.precipitation`,
  `atm.convective_precipitation`, `atm.evaporation`, `atm.sea_level_pressure`,
  `atm.wind_10m_east`, `atm.wind_10m_north`, `atm.surface_stress_east`,
  `atm.surface_stress_north`, `atm.cloud_cover`, `rad.outgoing_longwave`,
  `rad.absorbed_shortwave`, `rad.clear_outgoing_longwave`,
  `rad.clear_absorbed_shortwave`, `rad.shortwave_cloud_effect`,
  `rad.longwave_cloud_effect`, `atm.surface_net_heat`, `land.snow`,
  `land.soil_water` and `ocean.ice_fraction`; `cell` is the cell's index, in the
  order of `annual_cells.csv`;
- `atm.sea_level_pressure.png`: the final-year mean map of sea-level pressure;
- `diagnostics.csv`, the surface-pressure GIF, maps of the final state, and
  the blow-up dump, as for `fms-climate baroclinic`.

**Parameter overrides.** The defaults are the working set of M2.16.5 on six layers since
2026-11-24 (the user's decision; O-81). `--params` and `--set` are applied after the dedicated
options, the file first, then each `--set` in order; the later one wins. Every
physics constant has a dotted name, and `fms-climate params` lists them all. The
spin-up schedule and the three intervals are not settable by name: the error names
the option that sets each. Each override in force is a line
`parameter override: NAME = VALUE (default D)` in the description and at the top of
`summary.txt`. The parameter `radiation.water_spread` is the ratio between the water
bands' four successive absorption strengths (10, a decade apart, was the default until 2026-11-24; it is 9.34552 now).
The parameter `radiation.water_weights` is the shares of the water bands taken by those
four parts, four numbers, the strongest part first (a quarter each was the default until 2026-11-24; the default is now
0.0260684499, 0.0769300909, 0.2270268820, 0.6699745773). It
is refused unless each is finite and not negative and they sum to 1. For example,
`--set radiation.water_weights=0.1,0.2,0.3,0.4`.
The parameter `radiation.capped_top_profile` (true or false, true is the default since 2026-11-24; `false` gives the
profile of before) sets the
temperature profile the water sees inside the top layer. Inside each layer the water sees
a profile along the lapse rate through the layer's own temperature. With this on, the top
layer instead takes the profile of the layer below it continued upward, no colder than the
top layer's own temperature. With one layer it changes nothing.
The parameter `moisture.stratosphere_factor` (a number, 0.926 is the default since 2026-11-28, the top layer's temperature on its aim at 2,562 cells; it was 0.921 from 2026-11-24, fitted for a top layer above σ 0.125, and 1.0 before) scales the
stratosphere's temperature, the skin temperature of the column's outgoing longwave, where
that temperature bounds the top layer's convective reference from below. Nothing else uses
it. The parameter `moisture.convection_below_top_layer` (true or false, false is the
default) keeps convection out of the top layer when the model has three or more layers.
Large-scale condensation still acts on the top layer.
The parameter `surface_layer.air_lapse_rate` (K/m, 0.0065 is the default since 2026-11-24; 0 keeps the dry
adiabat exactly as before) takes the surface air as the bottom layer's mean temperature
brought down to the surface along that lapse rate. It is one definition, used by the
surface fluxes and their stability, the convective and cumulus parcels, rain or snow, and
the surface air diagnostics ([OBSERVATIONS.md](OBSERVATIONS.md) O-61).
The parameter `moisture.clouds.anvil_temperature` (K, 0 is the default, which is off)
places the high cloud sheet where the radiation's temperature profile reaches that
temperature. It was built and tested on 2026-11-23 and left off (O-25).
The parameter `radiation.sun_angle` (true or false, false is the default) makes the
shortwave know the sun's height: the cloud sheets, the clear air and open water reflect a
low sun more than a high one, and the beam's path through ozone and water vapour follows
the sun's angle (the insolation-weighted mean cosine over the radiation interval). Off,
the model is bit for bit as before. It was built and tested on 2026-11-24 and left off
(O-70).
The parameter `moisture.clouds.inversion_cover` (true or false, false is the default)
multiplies the low cloud sheet's cover by Wood and Bretherton's (2006) dependence of low
cloud on the strength of the inversion above the boundary layer. Off, the model is bit
for bit as before. It was built and tested on 2026-11-24 and left off (O-71).
The parameter `surface_layer.top_profile` (true or false, true is the default since 2026-11-24; `false` gives the model
without it) makes
what crosses the bottom layer's top carry the value at that interface of the layer it
leaves, from the in-layer temperature profile, instead of a layer's mean: the bound on
the resolved flow (`surface_layer.top_excess`, then unused unless infinite) takes shares
derived from the layers and the lapse rates, and the air entrained from the layer above
has that layer's temperature and humidity at the interface. Off, the model is bit for bit
as before. It was built on 2026-11-24 (O-72) and has been on by default since that day
(O-81).

The parameters `moisture.exact_condensation_level` and `surface_layer.wetness_in_buoyancy`
(true or false) are on by default since 2026-11-24 (O-81); `false` gives the model
without them. The other defaults that changed that day were `radiation.co2_width` 179.459,
`radiation.co2_wing` 16.2872, `radiation.water_opacity` 51.5335, `radiation.water_edge`
0.3, `radiation.continuum_opacity` 0.0118026, `radiation.ozone_absorption` 0.030,
`radiation.rayleigh` 0.08103, `moisture.condensation_humidity` 0.68, 0.77, 0.82,
`moisture.clouds.albedo` 0.5868, 0.314, `moisture.clouds.emissivity` 1, 1,
`moisture.clouds.critical_humidity` 0.312, 0.6064, `moisture.clouds.convective` 0.07751
and `land.albedo` 0.2395; `fms-climate params` prints them all.

Since 2026-11-28 the defaults are the working set of that day, `reference/earth/working.params`
(O-86, O-88). `surface_layer.air_humidity_profile` (true or false) is on: the surface exchange
takes the bottom layer's relative humidity at the surface air's temperature, not the layer's
mean specific humidity. `surface_layer.calm` (m/s, the unresolved wind) is 4.0 over open
water (it was 1.0) and `surface_layer.calm_over_land` 1.3 over land, ice sheets and sea ice
(it was -1, which takes `calm` everywhere). The fitted values changed too:
`moisture.condensation_humidity` 0.89, 0.73, 0.82, `moisture.clouds.albedo` 0.5369, 0.2783,
`moisture.clouds.critical_humidity` 0.6525, 0.3485, `moisture.clouds.convective` 0.04702,
`land.albedo` 0.2389, `radiation.rayleigh` 0.07726 and `radiation.water_absorption` 0.1383.
The defaults before are `reference/earth/anchored.params` at commit c276b7e.

The parameter `radiation.top_interface_profile` (true or false, false is the default)
does the same at the other end of the column: the air crossing the top layer's base
carries the temperature of the radiation's in-layer profile at that interface (it follows
`radiation.lapse_rate` and `radiation.capped_top_profile`), not the mean of the two layers
beside it, and the difference is moved as heat between those two layers. Off, the model
is bit for bit as before. It was built on 2026-11-24 as a test and is not in the working
set (O-73).

The parameter `radiation.shortwave_pressure_path` (true or false, true is the default since 2026-11-24; `false`
gives the plain water path) makes the near-infrared's water vapour absorb along the pressure-weighted water path, the
one the longwave uses, instead of the plain water path. Thin upper air then absorbs less
sunlight per kilogram of water, and `radiation.water_absorption` needs refitting. Off, the
shortwave is bit for bit as before. It was built on 2026-11-24 and has been in the working
set since that day (the user's decision; O-78, O-80); it is on by default since 2026-11-24
(O-81), with `radiation.water_absorption` refitted to 0.14 per √(kg/m²) of the
pressure-weighted path (it was 0.062 of the plain path).

The parameters `radiation.water_rotation` (1 is the default) and
`radiation.water_rotation_edge` (cm⁻¹, 350 is the default) give water's pure rotation band
its own strength in the longwave. Below the edge, water vapour's opacity is that of the
band cores times `radiation.water_rotation`, and the CO₂ band keeps whatever part of it it
covers. The edge must lie between 0 and 550 cm⁻¹. At `radiation.water_rotation = 1`, the
default, the spectrum is not cut there and the longwave is bit for bit as before.
`radiation-check` then gives two more rows, `clear_olr_water_rotation` and
`clear_surface_down_water_rotation`, which are 0 at the default. They were built on
2026-11-24 as a test and are not in the working set (O-79).

`reference/earth/anchored.params` holds the same values as the model's defaults since
2026-11-24 (O-81), on the thin-top six layers (`--levels 0.125,0.25,0.4,0.6,0.85`, also the
default now); it is the record of where each value comes from. Its header says which of its
constants are fixed outside runs and which are fitted in runs. The set without the
shortwave's switch is that file at commit 472c360, and the set for the old layers
(`--levels 0.25,0.4,0.55,0.7,0.85`) is that file at commit 76113a7.
`reference/earth/before-m2.16.params` holds the old defaults: with
`--levels 0.25,0.5,0.85` it is the old default model. `reference/earth/fit2.params` is an
older fitted set for four layers; it was completed with the old defaults of the eight keys
it did not set, so it means what it did.

The mechanisms built during M2.16 and not adopted stay off by default:
`radiation.water_rotation` (1), `radiation.sun_angle`, `radiation.top_interface_profile`
and `moisture.clouds.inversion_cover`.

To compare an Earth run with observations (temperature, rain, radiation, cloud, wind and sea
ice, globally, by latitude and over a few regions), run
`python3 scripts/compare_earth.py output/<run>`; see
[reference/earth/SOURCES.md](../../reference/earth/SOURCES.md). For one row per
measure (temperature, radiation, winds, water, sea ice and the run's health)
against the same references, run
`.venv/bin/python scripts/scorecard.py output/<run>`; each row gives the model's value,
the observed value and the difference. The scorecard reads the run's layers from
line 1 of its `climate/summary.txt`. The rows that depend on the layers (the layer
rows, the upper jet, the lowest-layer westerlies, the Hadley strength and edges) are
compared with observations only when the reference
(`reference/earth/circulation_ncep.csv`, rows `sigma_interface_k` and `hadley_sigma`)
is on the same layers; otherwise the observed value is "—" and a warning names both
layer sets. `--members output/<run2> …` adds the
standard deviation across the runs as the noise to read a difference against, and
`--csv FILE` writes the table.

To fit the model's constants against several targets at once, run
`.venv/bin/python -I scripts/tune_earth.py CONFIG.json [--max-evaluations N] [--resume]`.
It is a bounded least-squares (Levenberg-Marquardt) fit; each function evaluation is an
Earth run with the sea prescribed, scored by `scripts/scorecard.py`. The config holds the
free parameters (start, bounds), the targets (aim and tolerance) and the measures to
monitor without weight. It writes, in its `out_dir`, `evaluations.csv`, `best.params` (a
`--params` file), `report.txt`, `fit.log` and one `eval-NNN/` folder per evaluation.
`--resume` continues from `evaluations.csv`; `--check` resolves every name and runs
nothing; `--self-test` tests the fit alone.

After a change to the model that the fitted constants must follow, run
`.venv/bin/python -I scripts/earth_chain.py run --params FILE --out DIR` (numpy is the
only package it needs). It is the refit-and-check sequence as one command: settle the
climate, fit the condensation thresholds, fit the eight closure constants, run three
members a year apart with forcing and feedback, check at 10,242 cells, run the coupled
ocean at both grids, and write `DIR/report.txt`, which ends with what must be kept on
target. `--steps LIST` picks a subset of `thresholds,closures,members,fine,coupled` and
`--from STEP` resumes at one. `--restart FILE` starts from a settled restart (without it
settling starts cold), `--baseline DIR` (repeatable) shows finished runs beside the new
ones, `--threads N`, `--solo-threads N` and `--parallel N` set the cores, `--levels`,
`--climate-frequency` (16) and `--fine-frequency` (32) set the grids, and `--dry-run`
prints every command and runs nothing. The two fits use the templates
`reference/earth/tune/thresholds.json` and `reference/earth/tune/closures.json`; each
writes a params file (`after-thresholds.params`, `after-closures.params`) in `DIR`. When
a fit leaves a constant within 2% of one of its bounds the chain stops with status 3 for
a decision; a failed run stops it with status 1 and its folder is kept, and an `--out`
that already holds the results of a step it is asked to run is refused (status 2).
`earth_chain.py report --out FILE` writes the same report over finished run folders
(`--baseline DIR`, `--members DIR …`, `--fine DIR`, `--coupled DIR …` and `--params
FILE`), and `--self-test` tests the script alone.

A year takes about two minutes at 2.5k cells (`--climate-frequency 16`);
cost grows with cells times steps, so the default 10k cells is far slower
(use 2.5k for experiments).

### Radiation check

`fms-climate radiation-check --columns FILE` feeds the model's own clear-sky radiation
a file of atmospheric columns and compares what it gives with observations: the outgoing
longwave with CERES's, and the surface's downward longwave with NCEP's. It prints the
comparison globally, by 10° band, by spectral group and by the layer or surface the
radiation comes from. It also prints the changes for doubled CO₂ and for 1 K of warming
at unchanged relative humidity. It runs no model.

The columns come from one of two scripts, both run from the repository root:

- `.venv/bin/python -I scripts/build_columns.py [--sigma LIST] [--out FILE]` builds
  observed columns (NCEP layers, ERA5 skin temperature) and writes
  `data/reference/columns.csv` unless `--out` names another file. The layers are the
  thin-top ones (`SIGMA` in `scripts/build_reference.py`: interior interfaces 0.125, 0.25,
  0.4, 0.6, 0.85) unless `--sigma` gives other interior
  interfaces (σ, top down, comma-separated, as `run --levels`);
- `.venv/bin/python -I scripts/build_model_columns.py RUN OUT.csv` builds a model run's
  own annual-mean columns from its `climate/annual_cells.csv`, on the layers stated on
  line 1 of the run's `climate/summary.txt`. It also reads the gridded references in
  `reference/earth/grids`.

NCEP has no humidity above 300 hPa. In the columns file, the humidity of layers 2 and
below (`q_lk`) is extended above 300 hPa (the 300 hPa relative humidity carried up to
100 hPa; O-75). `q_l1` alone counts it as zero, and `q_l1_extended` is layer 1 on the
extended profile.

The first line of a columns file states its interior interfaces, for example
`# sigma_interfaces 0.25 0.4 0.55 0.7 0.85`. The tool refuses a file whose interfaces
are not those of `--levels`, and the message names both. The observed gridded
references (`reference/earth/grids/*.npz`, read through `scripts/reference_grids.py`)
are written by `scripts/build_reference.py` and read by it, by `scripts/scorecard.py`
and by `scripts/build_model_columns.py`; see
[reference/earth/SOURCES.md](../../reference/earth/SOURCES.md).

The output has one row per measure and band. The rows are the clear-sky outgoing
longwave and downward longwave at the surface (global and by 10° band, each with its
root-mean-square difference from the observed value over the bands and months, and over
the file's rows themselves); the spectral groups
(CO₂ band, window, water cores, water edges) of each; the outgoing longwave by source
(`clear_olr_from_layer1` … `clear_olr_from_layerN`, `clear_olr_from_surface`); the drop
in outgoing longwave for doubled CO₂ and its rise for 1 K of warming (whole, skin only,
air only); the temperature at each layer edge (`edge_temperature_*`); the observed 2 m
and skin temperature; and the clear-sky longwave heating of each layer and of the
surface (`clear_lw_heating_layer1` … `clear_lw_heating_layerN`,
`clear_lw_heating_surface`, W/m², negative for a loss).

| Option | Default | Meaning |
|---|---|---|
| `--columns FILE` | required | The columns file |
| `--levels σ,σ,…` | the climate's layers | Interior layer interfaces, as for `run`; the columns file must be built on the same layers |
| `--set NAME=VALUE`, `--params FILE` | none | Physics parameters, as for `run` (the file first) |
| `--co2 PPM` | 420 | CO₂ |
| `--top-temperature` | `mass` | Layer 1's temperature: `mass` (plain mass-weighted mean) or `theta` (mean potential temperature times mean Exner function; 21 K warmer) |
| `--top-humidity` | `extended` | Layer 1's humidity: `extended` (the 300 hPa relative humidity carried up to 100 hPa), `ncep` (layer 1 with zero above 300 hPa; the other layers stay extended) or a value in kg/kg |
| `--out FILE` | none | Also write the results as CSV |

#### Against line-by-line results

`.venv/bin/python -I scripts/line_by_line_check.py` feeds `radiation-check` the saturated
columns of the model output archive of Goldblatt et al. (2013; see
[REFERENCES.md](../../REFERENCES.md)) and compares the model with the archive's own
line-by-line fluxes on the same columns: the outgoing longwave, the downward longwave at
the surface, each layer's longwave cooling, and the fall in outgoing longwave per doubling
of CO₂ at large amounts. It runs no model. The archive is not in the repository (it is its
author's copyright): download it from the link in REFERENCES.md and unpack it.

The columns are a moist pseudo-adiabat from the surface to a tropopause at 215 K,
isothermal above, saturated throughout, with 1 bar of background gas. The gas sets are the
archive's: `B0` is water vapour alone (the model is given 0.001 ppm of CO₂), `preind` is
287 ppm, `rcp85-2100` 936 ppm, `E3` 3,000 ppm, `E2b` 5,000 ppm and `E4` 30,000 ppm. All
but `B0` also carry methane and nitrous oxide, which the model lacks, so only `B0` is like
for like in absolute terms; the steps from `E3` to `E2b` to `E4` are CO₂ alone.

| Option | Default | Meaning |
|---|---|---|
| `--archive DIR` | `docs/sources/goldblatt-model-archive` | The unpacked archive |
| `--levels σ,σ,…` | `0.125,0.25,0.4,0.6,0.85` | Interior layer interfaces, as for `run` |
| `--params FILE`, `--set NAME=VALUE` | none | Physics parameters, as for `run` |
| `--temperatures K,K,…` | `260,270,…,330` | Surface temperatures; the archive has 260 to 400 K in 10 K steps |
| `--gases NAME,NAME,…` | `B0,preind,E3,E2b,E4` | Gas sets |
| `--bin PATH` | `target/release/fms-climate` | The program |
| `--out DIR` | `output/line-by-line` | Where the column files and `report.txt` go |

#### The longwave anchor

`.venv/bin/python -I scripts/anchor_longwave.py --columns FILE --start FILE --out PREFIX`
fits the longwave's gas constants outside any run: every evaluation is a handful of
`radiation-check` calls. The layers are the columns file's. `--start` is a parameter file:
its `radiation.*` constants are the starting point, and the whole file is passed to every
evaluation. It writes `PREFIX.params` (the constants as overrides) and `PREFIX.txt` (the
measures), and keeps its working files in `PREFIX.work/`.

The cost is a sum of blocks, each worth one unit when its root-mean-square error equals its
tolerance:

| Block | Target | Tolerance |
|---|---|---|
| `olr` | CERES clear-sky outgoing longwave on the observed columns, in 10 K bins of 2 m temperature weighted by area, less 2.3 W/m² for its cloud-free sampling and `--averaging` | 1.5 W/m² |
| `dlr` | NCEP clear-sky downward longwave at the surface on the same bins, plus 3.0 | 4 W/m² |
| `share` | CO₂'s share of the clear-sky greenhouse effect, 30.5 W/m² (Kiehl & Trenberth 1997) | 2 W/m² |
| `drop` | The fall in outgoing longwave for doubled CO₂ on the observed columns, `--drop` | `--drop-tolerance` |
| `slopes` | The rise of outgoing longwave per kelvin on Koll & Cronin (2018)'s idealised column, 2.2 W/m² per K over four ranges from 230 to 300 K | 0.2 each |
| `lbl-olr` | Line by line (above): the outgoing longwave with water vapour alone | 2 W/m² |
| `lbl-cooling` | Line by line: each layer's cooling, with water vapour alone and with pre-industrial gases | 3 W/m² |

The report also prints, for the line-by-line columns, the model minus line by line for the
outgoing longwave, the downward longwave at the surface and each layer's cooling, whether
or not those blocks are in the cost. A constant that ends within 2% of a bound is marked:
such a fit is compensating.

| Option | Default | Meaning |
|---|---|---|
| `--columns FILE` | required | The observed columns (`scripts/build_columns.py`) |
| `--start FILE` | required | The starting constants, and everything held |
| `--out PREFIX` | required | Prefix of the files written |
| `--free A,B,…` | `water_opacity,continuum_opacity,co2_width,co2_wing` | What is fitted, from `water_opacity`, `water_spread`, `share_ratio` (one ratio between successive shares of the water bands) or `ratio_1`, `ratio_2`, `ratio_3` (each on its own), `water_edge`, `continuum_opacity`, `co2_width`, `co2_wing`; empty to only evaluate |
| `--weight BLOCK=W` | 1 for each | Scales a block's cost; 0 leaves it out (it is still reported) |
| `--bound NAME=LOW,HIGH` | built in | Replaces a constant's bounds |
| `--averaging` | 2.6 | What a run's clear-sky outgoing longwave exceeds its monthly-mean columns' by, W/m² (2.6 as measured on the layers 0.125, 0.25, 0.4, 0.6, 0.85; it was 2.1 on the old six) |
| `--drop`, `--drop-tolerance` | 3.805, 0.05 | The aim for the fall under doubled CO₂ and its tolerance, W/m² |
| `--lbl-temperatures K,K,…` | `260,270,280,290,300` | The line-by-line columns used |
| `--iterations N` | 12 | Most iterations of the damped least squares |
| `--archive DIR`, `--bin PATH`, `--threads N` | as above; 8 | The line-by-line archive, the program, calls at a time |

### Point probes

`fms-climate probe` reads each field at the cell nearest the requested point, on that
field's own grid. It reads the cell's value without interpolating, so you see
exactly what the model holds there. Non-cell fields are resampled to that cell
the same way maps are, so a probe and a map always agree. Vector fields give
two columns, `NAME.east` and `NAME.north`.

| Option | Default | Meaning |
|---|---|---|
| `--lat`, `--lon` | required | Location in degrees; south and west are negative |
| `--days D`, `--hours H` | 1 day | How long to record |
| `--every N` | 1 | Record every N base steps, starting with the first |
| `--width W` | 1024 | Chart width in pixels |
| `--out-dir DIR` | `output` | Where files go |

Files are named after the location, e.g. `probe_33.9S_18.4E.csv`. The CSV has
one row per sample: `step`, `time_s`, `day` (solar days since `t = 0`), `year`,
`day_of_year` (from 1), `hour`, then one column per field, headed
`NAME [units]`. Values are written in full precision (Rust's shortest
round-trip form). A sample taken after step `s` holds the fields computed for
time `s · dt`. The chart has one panel per column on a shared time axis
(hours for runs of up to 3 days, otherwise days). Each panel title gives the
grid cell that was read and where its centre is. `fms-climate probe` also prints each
column's min, max and mean.

Sampling every N steps always lands on the same time of day when N divides
the day (e.g. `--every 48` at 48 steps per day). That's useful for seasonal
curves, but a diurnal signal then shows up as a fixed offset. Use `--every 1`
or a daily-mean field to see the whole cycle.

## Examples

```sh
fms-climate dump --all --hours 12                                   # every field at noon on day 1
fms-climate dump -f planet.daily_insolation --days 92 --smooth      # June solstice
fms-climate animate                                                 # a year of daily-mean sunlight
fms-climate animate -f planet.toa_insolation --days 1 --frames 48   # one day of the terminator moving
fms-climate patterns --smooth                                       # rendering self-test
fms-climate dump -f terrain.elevation -f terrain.surface_height_stddev \
    --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif   # Earth's terrain on both grids
fms-climate probe --lat 0 --lon 0 -f planet.toa_insolation --days 2 # two diurnal cycles at the equator
fms-climate probe --lat 60 --lon -150 -f planet.daily_insolation --days 365.2422 --every 48  # a year, daily
fms-climate williamson --case 5 --terrain-frequency 90             # flow over a mountain, 15 days
fms-climate baroclinic --terrain-frequency 90                      # a storm life cycle on a jet, 30 days
fms-climate held-suarez --terrain-frequency 64 --climate-frequency 32  # the dynamical-core benchmark, 1200 days
fms-climate run --terrain-frequency 32 --climate-frequency 16 --co2 840  # a doubled-CO₂ climate, 4 years
fms-climate run --terrain-frequency 32 --climate-frequency 16 --save-restart output/spun.fmsrst  # a run that saves its state
fms-climate run --terrain-frequency 32 --climate-frequency 16 --restart output/spun.fmsrst --years 1  # one more year from it
```
