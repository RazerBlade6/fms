# Headless CLI (`fms-climate`)

`fms-climate` builds a world, runs it with no GUI, and renders fields as equirectangular
PNGs and GIFs. Output goes to `output/` by default (gitignored). Use a release build: grid
construction is ~10× slower in debug.

```sh
cargo build --release -p fms-climate
./target/release/fms-climate --help
./target/release/fms-climate <command> --help
```

How the model works is in [DESIGN.md](DESIGN.md); this file says how to run it.

## Commands

| Command | What it does |
|---|---|
| `fields` | List every field: grid, element, units, size, description |
| `dump -f NAME [-f NAME …]` / `dump --all` | Run, then write `NAME.png` for each field (or every field) |
| `animate [-f NAME]` | Run and write `NAME.gif`; by default a year of `planet.daily_insolation` |
| `patterns` | Write analytic edge, vertex and vector test fields to `output/patterns/`, to check rendering |
| `basins` | Write the sea mask, land fraction and ocean basins as maps and tables; runs nothing |
| `drainage` | Write a world's drainage network from its terrain alone, as tables and maps; runs nothing |
| `probe --lat LAT --lon LON -f NAME …` | Record fields at one point over time: a CSV and a line chart |
| `williamson --case N` | Run Williamson shallow-water test case 2, 5 or 6; write to `output/williamsonN/` |
| `baroclinic` | Run the two-layer dry core on a sheared jet seeded with waves; write to `output/baroclinic/` |
| `held-suarez` | Run the Held–Suarez dynamical-core benchmark; write to `output/held_suarez/` |
| `run` | Run the climate model on the world's planet; write to `output/climate/` |
| `world` | Print the world (terrain and planet, validated) as a world file; builds no grid |
| `params` | Print every physics parameter `run --set` and `--params` can change, with its value |
| `radiation-check --columns FILE` | Compare the clear-sky radiation on a file of columns with CERES and NCEP; runs no model |
| `observed` | Judge the downscaling operator on ERA5's climate on the terrain grid; runs no model |

`params` takes the same options as `run` and prints the values a run with those options
would use (the defaults without any), one `name = value` per line. Its output is a valid
`--params` file.

### Options for every world

Every command except `radiation-check` takes these; `world` takes all but the three grid
options.

| Option | Default | Meaning |
|---|---|---|
| `--terrain-frequency F` | 160 | Terrain grid frequency: 10·F² + 2 cells (160 ≈ 256k, 400 ≈ 1.6M) |
| `--climate-frequency F` | 32 | Climate grid frequency (32 ≈ 10k cells, the grid the defaults were tuned on; 16 ≈ 2.5k, 45 ≈ 20k) |
| `--steps-per-day N` | 48 | Base steps per solar day (a 30-minute step on Earth) |
| `--world FILE` | none | A [world file](#world-files): the terrain and the planet |
| `--heightmap FILE` | none | Global heightmap as the terrain; without one the world is a blank ocean |
| `--heightmap-range MIN,MAX` | none | PNG only: elevations (m) of black and white; applies to the bedrock too |
| `--bedrock FILE` | none | The relief under the land ice, a raster of the heightmap's kind; where the land ice starts (`run` only) |
| `--continent` | off | An idealized rectangular continent with a ridge near its west coast |
| `--north-pole LAT,LON` | 90,0 | The terrain's point, in its own latitude and longitude, put at the north pole |
| `--sea-level M` | 0 | Sea level in the terrain's heights (m, any finite number), subtracted from them |
| `--ocean-fraction F` | none | Place the sea level so the sea covers this share of the sphere, 0–1 |
| `--radius KM` | 6371 | Planet radius, 1,000–20,000 km |
| `--gravity G` | 9.81 | Surface gravity, 1–30 m/s² |
| `--solar-day H` | 24 | Solar day, noon to noon, 4–240 hours |
| `--year-days D` | 365.2422 | Year in solar days, 20–5,000 |
| `--obliquity DEG` | 23.44 | Axial tilt, 0–60° |
| `--eccentricity E` | 0.0167 | Orbital eccentricity, 0–0.3 |
| `--perihelion DEG` | 282.9 | Solar longitude of perihelion from the northern vernal equinox; wraps into 0–360 |
| `--luminosity L` | 1 | Stellar luminosity, 0.05–20 L☉ |
| `--semi-major-axis AU` | 1 | Orbital semi-major axis, 0.05–50 AU |
| `--surface-pressure BAR` | 1.01325 | Surface pressure, 0.1–10 bar |
| `--co2 PPM` | 420 | Atmospheric CO₂, 0–100,000 ppm |

Every option except the three grid options and `--world` is also a world-file key. Values
outside the ranges are clamped with a warning in the option's name and units (PLAN §4.1).
A planet inside the ranges is not sure to run: gravity far from Earth's and a star
brighter than the Sun at 1 AU stop with the blow-up check at the default step.
`--max-wind 240` halves the step, which lets most of them run (O-103 in
[OBSERVATIONS-2.md](OBSERVATIONS-2.md)).

### World files

`--world FILE` reads a world: its terrain and its planet.

- **Format:** one `name = value` per line. Blank lines are allowed. `#` starts a comment at
  the start of a line or after whitespace. A value is the rest of the line, trimmed, so a
  path may hold spaces.
- **Keys:** each is an option's name without `--`, in the option's units. A key left out
  keeps Earth's value; the terrain defaults to a blank ocean.
- **Not in a file:** the grid options. One world runs on any grid.

| Key | Value |
|---|---|
| `heightmap` | Path to a GeoTIFF or PNG |
| `heightmap-range` | `MIN,MAX` in m, PNG only |
| `bedrock` | Path to a GeoTIFF or PNG; needs a `heightmap` |
| `continent` | `true` or `false` |
| `north-pole` | `LAT,LON` in degrees; as the option |
| `sea-level` | Metres; as the option |
| `ocean-fraction` | 0–1; as the option |
| `radius`, `gravity`, `solar-day`, `year-days` | As the options |
| `obliquity`, `eccentricity`, `perihelion` | As the options |
| `luminosity`, `semi-major-axis` | As the options |
| `surface-pressure`, `co2` | As the options |

- **Precedence:** Earth's defaults, then the file, then each option given.
- **Terrain options:** `--heightmap` or `--continent` replaces the file's terrain whole.
  `--heightmap-range` alone applies to the file's heightmap and its bedrock.
- **Bedrock:** `bedrock = PATH` names the relief under the land ice. Without it land that
  starts below 267 K starts as an ice sheet.
  - It is a raster of the heightmap's kind, units and frame. A PNG is read with
    `--heightmap-range`. It may differ in size from the heightmap.
  - A terrain cell is ice where it is land and its surface stands more than 1 m above its
    bedrock. A climate cell starts as an ice sheet where it has land and at least half of
    its land's area is ice. No other cell is seeded and the start temperature is not
    consulted. The sheet may then melt or grow like any other.
  - The surface stays the heightmap's.
  - It needs a heightmap terrain. `--bedrock` replaces the file's key; `--heightmap` or
    `--continent` drops it, unless `--bedrock` is given too.
  - Every command takes it; only `run` reads it, and it acts on a cold start only. A run
    continued with `--restart` takes the file's snow and cover. It is not part of the
    restart fingerprint.
  - `run` prints a `bedrock:` line on stderr: the file, the size it was read at, the
    times, and the ice's climate cells of the land cells.
- **Turn:** `north-pole = LAT,LON` names the terrain's own point, in its own latitude and
  longitude, that becomes the world's north pole. The default `90,0` is no turn.
  - The latitude is within −90 to 90; the longitude is any finite number.
  - The turn is a rotation along that point's meridian. The terrain's own north pole lands
    at latitude LAT, longitude LON + 180°; the two points of its equator at LON ± 90° do
    not move. The map's longitudes follow from this: there is no spin about the new pole.
  - It applies to a heightmap and the continent; a blank ocean takes the key without
    effect. `--heightmap` or `--continent` replaces the file's terrain but keeps its
    `north-pole`; `--north-pole` replaces the key.
  - The sea level is applied after the turn.
- **Sea:** `sea-level` is given, `ocean-fraction` is placed. A file may hold one of them,
  not both. An option of either kind replaces the file's key of either kind. The two
  options conflict. A non-finite `sea-level` is an error; an `ocean-fraction` outside 0–1
  is clamped with a warning.
- **The `sea:` line:** every command that builds a world prints one line on stderr: the
  level, whether it was given or placed for which fraction, and the sea's share of the
  sphere. `run` also writes it as the second line of `summary.txt`. A turned world prints
  a `terrain: turned, its 0N 0E at the north pole and its north pole at 0N 180E` line
  before it.
- **Paths:** a relative `heightmap` or `bedrock` in a file is relative to the file's
  directory. `--heightmap` and `--bedrock` on the command line are relative to the working
  directory.
- **Errors** name `FILE:LINE`: an unknown key, a key given twice, a line without `=`, a
  value that does not parse, a `north-pole` that is not `LAT,LON` in range, `heightmap`
  with `continent = true`, `bedrock` without a `heightmap`, and `sea-level` with
  `ocean-fraction`. `--bedrock` without a heightmap terrain is an error that begins with
  its name. A bedrock that cannot be read stops `run` with a `bedrock:` error.
- **`fms-climate world`** takes the world options and prints the validated world as a world
  file, with units and ranges in comments and a heightmap's and a bedrock's paths made
  absolute. `bedrock` is printed only when set. It builds
  no grid. Its output is a valid `--world` file and reads back to the same planet exactly.
- **`run`** writes the same text as `world.txt` in its output folder.
- **`worlds/earth.world`** is Earth on ETOPO 2022 (fetch it with `scripts/fetch-etopo.sh`).
- **`worlds/turned-earth.world`** is Earth's planet on the same relief with
  `north-pole = 0,0`: the Gulf of Guinea at the north pole, Antarctica on the equator at
  0° E, the old Arctic on the equator at 180°.
- **`worlds/larger-planet.world`** is the turned Earth's relief on a larger planet of a
  dimmer star: 8,000 km, 14.5 m/s², a 0.4 L☉ star at 0.63 AU (Earth's sunlight), a 207-day
  year.

### Images

Every command that draws maps (`dump`, `animate`, `patterns`, `basins`, `drainage`, `williamson`,
`baroclinic`, `held-suarez`, `run`) takes these.

| Option | Default | Meaning |
|---|---|---|
| `--width W` | 1024 | Width in pixels; the map is `W × W/2`, plus a legend strip |
| `--range MIN,MAX` | data range | Fixed colour range (a GIF uses one range for all frames) |
| `--out-dir DIR` | `output` | Where files go |
| `--smooth` | off | Blend between cell centres instead of drawing each cell flat; ignored for categorical fields |
| `--vectors FIELD` | none | Overlay arrows from an edge normal-component field, e.g. wind over temperature |
| `--no-arrows` | off | Draw no arrows, even for vector fields |
| `--arrow-spacing PX` | 28 | Approximate distance between arrows |

Fields are drawn per cell, so other elements are resampled first; the legend title says
which:

- cell fields: as is;
- vertex fields: kite-area-weighted average onto cells (`… AT CELLS`);
- edge scalars: length-weighted average of each cell's edges (`… AT CELLS`);
- edge normal components (winds, currents): the vector rebuilt at cell centres (Perot's
  method); colour shows speed (`… SPEED`), arrows show direction.

Arrows thin out towards the poles to stay evenly spaced on the sphere; their length scales
with speed, and the legend gives the full-length speed. Colours come from each field's
colour-scale hint. Elevation uses separate ocean and land ramps, with sea level as a hard
boundary. Non-finite values are magenta.

### Dump and animate

| Option | Default | Meaning |
|---|---|---|
| `-f`, `--field NAME` | none (`dump`); `planet.daily_insolation` (`animate`) | Field to render; repeatable for `dump` |
| `--all` | off | `dump`: render every field |
| `--days D`, `--hours H` | 0, 0 | `dump`: days plus hours to run before rendering |
| `--days D` | one planet year | `animate`: days the animation spans |
| `--frames N` | 73 | `animate`: frames, spread evenly over the span |
| `--fps N` | 12 | `animate`: frames per second |

The world starts at the northern vernal equinox, at midnight at longitude 0. The legend's
date stamp is the time of the last completed step, and ends with the northern hemisphere's
astronomical season (`N SPRING` …).

After simulating, `dump` and `animate` print a timing report to stderr: throughput
(steps/s and simulated days/s), then each system's run count, total time, mean time per
run and share of all system time.

### Terrain

`--heightmap FILE` takes a GeoTIFF (`.tif`, `.tiff`) or a greyscale PNG (`.png`, 8- or
16-bit, with `--heightmap-range`) covering the whole globe, north up, in metres above sea
level (negative below). For Earth, `scripts/fetch-etopo.sh` downloads ETOPO 2022 (60
arc-second) to `data/`, which is gitignored: the ice-surface relief and the bedrock relief,
about 470 MB each:

```sh
./scripts/fetch-etopo.sh
fms-climate dump -f terrain.elevation \
    --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif
```

Earth's land ice starts from the bedrock relief with `--bedrock`, or `bedrock = PATH` in a
world file:

```sh
fms-climate run --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif \
    --bedrock data/ETOPO_2022_v1_60s_N90W180_bed.tif
```

- GeoTIFFs must be in latitude/longitude; pixel-is-area and pixel-is-point files both
  work, and a repeated column at +180° is dropped. A TIFF with no georeferencing is read
  like a PNG.
- Files much finer than the grid are box-averaged while reading, down to about 4 pixels
  per terrain-cell spacing. Each terrain cell then takes the area-weighted mean of the
  pixels inside it, or a bilinear sample at its centre if no pixel centre falls inside.
- With `--north-pole` the heightmap is not re-gridded: the terrain cells are taken into the
  terrain's frame and resampled there, and the continent is evaluated at the turned cell
  centres.

- The world's sea level (`--sea-level`, default 0) is subtracted from the heights, so
  `terrain.elevation` stays the height above sea level. It applies to a heightmap, the
  idealized continent and the blank ocean alike.
- `--ocean-fraction F` places the level so that the sea's share is as near `F` as the
  terrain grid allows. A flat terrain gives no sea or all sea.

`cargo run --release -p fms-worldgen --example quantise -- IN.tif OUT.png [--width 4096]`
writes an 8-bit greyscale PNG copy of a heightmap (`--range MIN,MAX` if `IN` is a PNG),
for making test worlds with terraces. It prints the elevations of black and white, for
`--heightmap-range`.

The importer sets `terrain.elevation`. Derived from it:

| Field | Grid | Meaning |
|---|---|---|
| `terrain.slope` | terrain | Surface slope (m per m; the sea surface is flat) |
| `terrain.sea` | terrain | 1 where the cell is sea: at or below zero, in the world ocean or a body of at least 0.005% of the sphere |
| `terrain.land_fraction` | climate | Fraction of the cell that is land |
| `terrain.surface_height` | climate | Mean surface height: land, or sea level over ocean |
| `terrain.surface_height_stddev` | climate | Spread of surface height inside the cell |
| `terrain.mean_slope` | climate | Mean slope of the terrain cells inside |

### Ocean basins

`fms-climate basins` prints the sea mask's bodies and the ocean's basins for the world's
terrain and writes `sea_bodies.csv`, `basins.csv`, `basin_cells.csv` and PNGs of
`terrain.sea`, `terrain.land_fraction` and `ocean.basin`.

| Option | Default | Meaning |
|---|---|---|
| `--bodies N` | 40 | Bodies below sea level to print besides the world ocean, largest first (all go to `sea_bodies.csv`) |
| `--gyres` | off | Also solve the gyres for an idealized Earth-like zonal wind stress |

With `--gyres` the stress has trades, westerlies and polar easterlies, symmetric about the
equator (the formula is in `--help`). It prints, per connected component, the basins,
landmass groups, unknowns, iterations, residual and min and max Ψ in Sv, the ten largest
landmasses' Ψ and the Drake Passage transport. It writes `ocean.gyre_streamfunction.png`
(zero is white, cells under half ocean are grey, the colour range capped at the 90th
percentile of magnitude with the legend giving the largest value), `gyre_vertices.csv` and
`gyre_groups.csv`.

### Drainage

`fms-climate drainage` routes the world's terrain cells to the sea, at each cell's lowest
point or its mean height, and writes the drainage network. Every hollow is taken as full and overflowing; it runs no
model and holds no water.

| Option | Default | Meaning |
|---|---|---|
| `--routing-height HEIGHT` | `low` | Each cell's routed height: `low` (its lowest heightmap pixel) or `mean` (its elevation) |
| `--river-area KM2` | 25000 | Land cells draining at least this area (km²) are drawn as rivers; for the map only |
| `--largest N` | 20 | Rows in the summary's lists of the largest basins and hollows (the tables hold all) |

It takes the [options for every world](#options-for-every-world) and the
[image options](#images) `--width`, `--out-dir`, and for the fill depth's map `--range`
and `--smooth`; the arrow options are not used. Outputs in `output/drainage/`:

- `summary.txt` (also printed): cells, land, the routing height, pits, the share of land below its filled
  level, basins, the largest basins and hollows, the build time;
- `drainage.csv`: one row per land cell, with its routing height, filled level, next cell, land
  area draining through it, basin mouth and whether it is a pit;
- `basins.csv`: every basin, largest first, at its mouth; `pits.csv`: every pit, with its
  sill, target and the lake it holds when full, on the routing height;
- `drainage.area.png`: the drainage area (logarithmic) with rivers, and in red the
  overflow of each pit; `hydro.fill_depth.png`: how far each land cell lies below its
  filled level (from the routing height).

Earth's largest rivers are compared with Dai and Trenberth's (2002) Table 2 by
`python3 -I scripts/river_basins.py output/drainage/drainage.csv [--radius KM]` (150 km by
default). It prints, per river, the model's drainage area at the station and at the
mouth against the paper's, counts the station and mouth ratios within 20% and 50%, and
asserts nothing; `--self-test` checks the script. A run's `output/climate/land_rivers.csv`
works too, and adds a table of flows: the model's flow at the station cell and at its
mouth beside the paper's, their ratios, the counts within 20% and 50%, and the summed
mouth flows.

### Shallow-water test cases

`fms-climate williamson` runs the single-layer shallow-water model on the climate grid
with the test cases of Williamson et al. (1992). It ignores the planet: the cases fix
Earth's radius, rotation and gravity.

| Case | Flow | Standard length | What to look for |
|---|---|---|---|
| 2 | Steady zonal flow in geostrophic balance | 5 days | Nothing should change; `sw.height_error` is the error against the exact solution |
| 5 | Zonal flow over a 2 km conical mountain | 15 days | A Rossby wave train downstream of the mountain (30° N, 90° W) |
| 6 | Rossby–Haurwitz wave, wavenumber 4 | 14 days | The pattern moves east at ~11.6°/day without changing shape |

| Option | Default | Meaning |
|---|---|---|
| `--case N` | required | 2, 5 or 6 |
| `--alpha DEG` | 0 | Case 2 only: angle between the flow and the rotation axis (45 sends it over the pentagons) |
| `--days D` | the case's standard length | Simulated days |
| `--frames N`, `--fps N` | 61, 12 | GIF frames (including the start) and speed |
| `--semi-implicit` | off | Step with semi-implicit leapfrog (implicit gravity waves) instead of RK4 |
| `--courant C` | 0.5 (RK4), 0.6 (semi-implicit) | Time step as a fraction of the stability limit |

For RK4 the stability limit is gravity waves plus wind; semi-implicit uses the case's peak
wind and the Coriolis term, so its step is 5–7× longer.

Outputs: `sw.surface_height.gif` (with wind arrows) and PNGs of the final
`sw.surface_height`, `sw.vorticity`, `sw.wind` and, for case 2, `sw.height_error`. The run
prints the time step, speed and the relative change in total mass and energy;
semi-implicit runs also print the mean conjugate-gradient iterations per step. Use
`--climate-frequency` for resolution and a small `--terrain-frequency` (e.g. 90) to skip
building the unused fine grid.

### Baroclinic storms

`fms-climate baroclinic` runs the two-layer dry dynamical core on the climate grid from a
zonal jet in gradient and thermal-wind balance, seeds zonal waves 4–8 at 45° N and S, and
lets baroclinic instability grow them into mid-latitude storms. It has no surface
friction.

| Option | Default | Meaning |
|---|---|---|
| `--shear U` | 30 | Upper minus lower layer wind at the equator (m/s); unstable above about 11 m/s |
| `--stability K` | 40 | Upper minus lower layer potential temperature (K) |
| `--seed K` | 0.5 | Amplitude of each seeded wave (K) |
| `--days D` | 30 | Simulated days |
| `--frames N`, `--fps N` | 121, 12 | GIF frames and speed |
| `--max-wind U` | 120 | Design maximum wind for the time step (m/s) |
| `--levels`, `--diffusion-order`, `--e-folding`, `--inviscid`, `--solver-tolerance` | | As in [Options of the layered runs](#options-of-the-layered-runs) (two layers only) |

Outputs in `output/baroclinic/`:

- `dyn.surface_pressure.gif`, with lower-layer wind arrows;
- PNGs of the final `dyn.surface_pressure`, `dyn.theta_lower`, `dyn.vorticity_lower`,
  `dyn.wind_upper` and `dyn.wind_lower`;
- `diagnostics.csv`, four samples a day: total mass, θ, kinetic and total energy, the
  energy removed by diffusion so far, the relative drifts, the energy-budget residual (the
  time-stepping error), max wind, and the surface-pressure and θ ranges;
- `timing.csv` and `solver.csv`, the timing report below.

### Options of the layered runs

`baroclinic`, `held-suarez` and `run` share these.

| Option | Default | Meaning |
|---|---|---|
| `--levels S,…` | `0.5`; `run`: `0.125,0.25,0.4,0.6,0.85` | Interior layer interfaces in σ = p/p_s, top down (at most 16 layers) |
| `--max-wind U` | 120; `held-suarez`: 80 | Design maximum wind for the time step (m/s) |
| `--diffusion-order N` | 4 | Hyperdiffusion order: 4 (∇⁴), 6 or 8 |
| `--e-folding H` | auto | Damping time of the shortest resolved wave (hours); auto is the strongest the step allows with a 2× margin (O-17) |
| `--inviscid` | off | No hyperdiffusion: fronts and vortices collapse to the grid scale |
| `--solver-tolerance T` | 1e-6 | Relative residual at which the Helmholtz solver stops (O-13) |

`run`'s six default layers are thin at the top and have a thin bottom one, the boundary
layer; `0.2,0.4,0.6,0.8` gives five equal layers. The model's defaults are fitted on the
six default layers, so a moist run on other layers is not the tuned model (O-81).

A day is the planet's solar day. The step divides it, with at least 24 steps a day, and
radiation runs every whole number of steps within 3 h and an eighth of the day. Rates in
mm/day are per 86,400 s on every planet.

**Timing report.** After the time loop each of these commands prints to stderr the steps,
the threads (and how many spin when idle) and the cells, the loop's wall time by phase (ms
a step, share, calls), then the Helmholtz solver's iterations by vertical mode. Phases
marked `∥` run side by side, so their times overlap. `timing.csv` has the phases as
`phase,level,side_by_side,seconds,calls`, the first row the whole loop with the steps as
its calls; `solver.csv` has a row per mode. `run` ends with a line splitting the run into
setup, time loop and output.

**Blow-up check.** The state is checked after every step. The run stops if a value is not
finite, a wind passes the step's Courant limit (`--max-wind` / 0.6), or surface pressure
or θ leaves generous physical bounds; the error says what failed, where and when. A dump
goes to `blowup/` in the command's folder: `report.txt` (the problem, its location, the
run settings, the last healthy state's extremes and the last 12 diagnostics samples),
`diagnostics.csv` and PNGs of the last healthy state. The GIF up to that point is written
as usual.

### Held–Suarez benchmark

`fms-climate held-suarez` runs the standard test of dry dynamical cores (Held & Suarez
1994) on the layered model, two layers by default: temperature relaxes toward a zonally
symmetric equilibrium and Rayleigh friction damps winds near the surface. Starting from
rest, jets and eddies develop; after a spin-up the run averages the zonal-mean climate.
The benchmark run is
`fms-climate held-suarez --terrain-frequency 64 --climate-frequency 32`.

| Option | Default | Meaning |
|---|---|---|
| `--days D` | 1200 | Simulated days, including spin-up |
| `--spinup D` | 200 | Days left out of the statistics |
| `--bands N` | ~1 per grid spacing | Latitude bands for zonal means |
| `--imprint-block D` | 50 | Days per block for the grid-imprint check |
| `--movie-days D` | 30 | The GIF covers the last `D` days |
| `--frames N`, `--fps N` | 121, 12 | GIF frames and speed |

Plus the [options of the layered runs](#options-of-the-layered-runs). With more than two
layers, "upper" in the maps, tables and charts means the layer holding 250 hPa and "lower"
the lowest layer.

The grid-imprint check puts the samples after spin-up into two halves in alternating
blocks and splits each field's time mean into what the halves share and what they do not.

Outputs in `output/held_suarez/`:

- `zonal_mean.csv` and `zonal_mean.png`: time-mean zonal-mean eastward wind and
  temperature in each layer, and surface pressure, by latitude, then each layer's
  `dyn.wind_east_lN`, `dyn.wind_north_lN` (m/s) and `dyn.temperature_lN` (K), `l1` the top
  layer;
- `eddy_fluxes.csv`: as for `run` (below), without the humidity columns;
- `overturning.csv` and `overturning.png`: time-mean northward mass flux (kg/s, summed
  from the top down; positive is northward aloft) at each interior interface, one row per
  latitude-band boundary;
- `circulation.csv`: `measure,value` rows `hadley_strength_kg_s`, `hadley_latitude_deg`,
  `hadley_edge_deg`, `cells`, `trades_edge_deg`, `jets`, `jet_speed_m_s`,
  `jet_latitude_deg`, `westerly_belts`, `westerlies_speed_m_s`, `westerlies_latitude_deg`,
  each with a `_south` and a `_north` row;
- `imprint.csv`: one row per field (`surface_pressure`, `temperature_lower`,
  `east_wind_upper`, `north_wind_lower`), in its units; columns `field`, `units`,
  `samples_a`, `samples_b`, `rms`, `zonal`, `noise`, `covariance`, `persistent`,
  `correlation`, `locked`, `covariance_even_even`, `covariance_even_odd`,
  `covariance_odd_even`, `covariance_odd_odd`, `transient`, `pentagon`, `ring`, then
  `wave_1` to `wave_12`;
- `imprint.<field>.png` (the time mean minus its local zonal mean) and
  `imprint.<field>.locked.png` (the part with the grid's symmetry, same colour range);
- `summary.txt`: the jets in each hemisphere and their north–south difference, the
  overturning cells, Hadley-cell edge, trades' edge, the energy budget after spin-up in
  W/m² (Newtonian heating, friction, diffusion, time-stepping residual) and a grid-imprint
  block;
- `diagnostics.csv`, the GIF of surface pressure, maps of the final state, `timing.csv`,
  `solver.csv` and the blow-up dump, as for `baroclinic`.

### Climate

`fms-climate run` runs the layered atmosphere driven by sunlight, radiation and moisture
over an ocean tile and a land tile in each cell, on the world's planet (its orbit, day,
gravity, CO₂ and surface pressure) and terrain. The model is described in
[DESIGN.md](DESIGN.md). A world with no land is an aquaplanet. The run starts at rest from
a single-column radiative–convective equilibrium and averages the final year. The default
grid of 10k cells is far slower than 2.5k (`--climate-frequency 16`), which suits
experiments.

**Ocean jumps.** The ocean takes decades to settle, so by default the run jumps it ahead.
With currents, the deep layer alone jumps: at the ends of years 4 and 7 its change over
that year is repeated for 20 more years, moving no temperature over 3 K. Without currents
both layers jump at the ends of years 2, 3 and 4, by three years each. Five true-time
years follow the last jump. `--ocean-jumps 0 --years 40` is the true-time check (O-44).
The first line of `summary.txt` records the schedule.

| Option | Default | Meaning |
|---|---|---|
| `--years Y` | 12; 9 without currents | Simulated years; statistics from the last one, monthly normals from the last `--normal-years` |
| `--ocean-jumps N` | 2; 3 without currents | Years that end with an ocean jump; 0 for true time |
| `--jump-years Y` | 20; 3 without currents | Years of the ocean's change added by each jump |
| `--jump-limit K` | 3 | Most any ocean temperature may change in one jump (K) |
| `--jump-layers both\|deep` | `deep`; `both` without currents | Which ocean layers a jump moves |
| `--jump-first-year N` | 4; 2 without currents | The first year that ends with a jump (the first year is 1) |
| `--jump-every N` | 3; 1 without currents | Years from one jump to the next |

At least two true-time years must follow the last jump (a warning, not an error, with
`--save-restart`). A run whose monthly normals reach back before the last jump
(`--normal-years` more than the true-time years that follow it) warns. "Without currents"
means `--no-ocean-ekman`, `--no-ocean-eddies` and
`--no-ocean-gyres` together.

**Ocean.**

| Option | Default | Meaning |
|---|---|---|
| `--ocean-diffusivity D` | 2000 | Horizontal heat diffusivity of the ocean (m²/s); 0 for none |
| `--no-ocean-convection` | off | Let a mixed layer colder than the deep layer stay on top |
| `--no-ocean-ekman` | off | Turn off Ekman transport |
| `--no-ocean-sverdrup` | off | No Sverdrup transport near the equator; ignored with `--no-ocean-ekman` |
| `--no-ocean-eddies` | off | Turn off Gent–McWilliams eddy transport |
| `--no-ocean-gyres` | off | Turn off the wind-driven gyres |
| `--ocean-gyre-depth H` | 700 | Depth the gyres' flow is spread over (m) |
| `--ocean-gyre-friction R` | 2e-6 | The gyres' linear bottom friction (s⁻¹) |
| `--ocean-gyre-interval DAYS` | 5 | Model days between two solves of the gyres |
| `--ocean-deep-start-limit K` | 277.15 | Without currents, the deep layer starts no warmer than this; `inf` for no limit |
| `--no-ice-albedo` | off | Sea ice and its snow take open water's albedo |

**Land, terrain and clouds.**

| Option | Default | Meaning |
|---|---|---|
| `--no-ice-sheet` | off | Land that stays snow-covered keeps seasonal snow's surface |
| `--ice-sheet-start-temperature K` | 267 | Land starting colder than this begins as an ice sheet (O-39) |
| `--terrain-smoothing N` | 10 | Smoothing passes over the terrain the atmosphere sees; 0 for plain cell means (O-30, O-33) |
| `--freeze-dry-humidity Q` | 0.003 | Specific humidity (kg/kg) below which low cloud thins; 0 for none |

**Steps and threads.**

| Option | Default | Meaning |
|---|---|---|
| `--ocean-interval H` | radiation's interval | Hours between the ocean's transports; 0 for every step |
| `--physics-interval MINUTES` | 30 | Minutes between evaluations of the column physics; 0 for every step |
| `--boundary-top-excess X` | 0.04 | Bound on the potential temperature carried across the bottom layer's top; `inf` for none |
| `--threads N` | by the grid | Threads |
| `--idle spin\|sleep` | by the grid | What threads without work do between a step's parallel regions |
| `--stop-after N` | none | Stop after N steps; write only the timing report and `inversions.csv` |

- Intervals are rounded to whole steps. The sea's surface heat and ice still step every
  step. Every radiation step is a physics step, and radiation's steps are rounded down to
  a multiple of the physics interval; between evaluations the physics' tendencies are
  held.
- With `surface_layer.top_profile` (on by default) `--boundary-top-excess` is not used,
  except that `inf` still turns the bound off (O-58).
- `--threads` defaults to every core from 8,192 cells and below that one thread for every
  256 cells (10 at 2,562); `RAYON_NUM_THREADS` overrides it. `--idle` defaults to `spin`
  from 8,192 cells with every core in use, otherwise `sleep`; `spin` holds every thread's
  core busy for the whole run.
- The description printed at the start (and kept in `summary.txt`) gives on its first line
  the steps per solar day and the radiation, physics and ocean intervals.

**Restarts, prescribed sea, parameters and diagnostics.**

| Option | Default | Meaning |
|---|---|---|
| `--save-restart FILE` | none | Write the final state to FILE at the last step, before the maps and summary |
| `--restart FILE` | none | Start from a state saved by `--save-restart`; `--years` counts from it and may be 1 |
| `--fixed-sea-temperature` | off | Hold the sea at the Aqua-Planet Experiment's CONTROL profile; all-ocean worlds only |
| `--prescribed-sea FILE` | none | Hold the sea temperature and ice cover at FILE's values through the year |
| `--prescribed-ice-thickness M` | 1.5 | Thickness of the ice wherever `--prescribed-sea` puts some (m) |
| `--set NAME=VALUE` | none | Set a physics parameter by its dotted name; repeatable |
| `--params FILE` | none | Read physics parameters from FILE, one `name = value` per line |
| `--imprint-block D` | off | Run the grid-imprint check over this run, in blocks of `D` days |
| `--imprint-spinup D` | 200 | Days from the start left out of the imprint check |
| `--bottom-budget LAT,LON,RADIUS` | none | Write the bottom layer's heat budget every step for cells within RADIUS degrees |
| `--monthly-cells` | off | Also write `monthly_cells.csv` |
| `--climate-temperature T` | `2m` | The temperature the climate on the terrain grid reads: `2m`, the air 2 m above the land (`land.temperature_2m`), diagnosed from each tile's skin and the surface air, or `surface-air` (`atm.surface_air_temperature`); it changes nothing in the run (see Outputs) |
| `--normal-years N` | 5 | The monthly normals average each month over the run's last N years of it (at least 1); restart files carry them. A run of the default length has five true-time years after its last jump |
| `--bands N` | ~1 per grid spacing | Latitude bands for zonal means |
| `--routing-height HEIGHT` | `low` | The height each terrain cell is routed at for the rivers made from the normals' runoff, as [`drainage`](#drainage) takes it: `low` or `mean` |
| `--river-flow M3S` | 100 | A land cell is river where its yearly mean flow is at least this (m³/s); the same on every world; positive and finite, or refused |
| `--no-lakes` | off | Work out no lakes: every hollow is full and overflowing, the rivers carry all the runoff to the sea and the basins are the terrain's; otherwise the lakes hold back what they lose, the rivers follow the flow below them and the lakes are drawn and listed |
| `--all-images` | off | Also write the charts, the other maps and the GIF (see Outputs) |
| `--movie-days D`, `--frames N`, `--fps N` | 30, 121, 12 | GIF of the last days, with `--all-images` |

Plus the [options of the layered runs](#options-of-the-layered-runs) and the [image
options](#images).

**Prescribed sea.** Both options hold the sea instead of running the ocean: no currents
and no ocean jumps (the jump options are ignored); the orbit is unchanged. The sea takes
up whatever arrives, so the summary's energy line names "the prescribed sea's uptake" in
place of "surface uptake". `ocean_heat_transport.csv` and `.png` and the maps
`ocean.deep_temperature`, `ocean.gyre_streamfunction` and `ocean.gyre_heating` are not
written. The two options conflict.

- On a turned world `run` warns that `--prescribed-sea` is read in the turned world's
  latitudes and longitudes, and carries on.

- `--fixed-sea-temperature`: CONTROL is a function of latitude alone (27 °C at the
  equator, 0 °C poleward of 60°). It needs a world with no land, has no sea ice, cannot be
  combined with `--restart` or `--save-restart`, and `--years` may be any number above 1.
- `--prescribed-sea FILE`: on any world; land runs as in a coupled run, and `--years` may
  be any number from 1. The ice is `--prescribed-ice-thickness` thick and keeps the
  model's own surface temperature and snow. Restarts work. `summary.txt` gains a line on
  how closely the held sea matches the file.
- The file is `FMSSEA 1 <nlat> <nlon> <nslices>` on one line, then little-endian `f32`:
  the sea temperature (K), then the ice cover (0–1), each as slice × latitude × longitude
  on a regular grid, every value finite. Slice `s` is centred `(s + ½)/nslices` of the
  year after the northern vernal equinox; the model interpolates linearly in time between
  slice centres, and each cell takes the area-weighted mean of the file's points inside
  it.
- `scripts/build_prescribed_sea.py` builds Earth's from ERA5 (1° grid, twelve slices): it
  writes the committed compact copy `reference/earth/prescribed_sea.npz` and from it the
  model's file (`--out FILE`, default `data/reference/prescribed_sea.bin`);
  `--from-reference` rebuilds the file from the committed copy alone.

**Restarts.** `--save-restart` saves the state at the end of a run, so a spin-up can run
in legs or a changed setting can start from a spun-up climate.

- Every setting comes from the command line, never from the file: the run is built fresh
  and the file loaded over it. Steps, days, years and months go on from the file's; the
  statistics come from the new run's last year.
- The run reports on stderr and in `summary.txt` either "an exact continuation" or "a warm
  start ... not an exact continuation", with a line per adaptation. A start is warm after
  a changed time step, radiation or ocean-transport interval, or ocean-jump schedule, or
  with Ekman transport, eddy transport, gyres or sea ice switched (one switched on starts
  fresh, one switched off is dropped).
- The monthly normals (`--normal-years`) cross only an exact continuation; a warm start
  begins an empty window. `--normal-years` is not one of the run's settings: a restart
  with another window is still exact, and keeps the newest years that fit. The report adds one line, `monthly normals: …`, which is one of:
  - `restored exactly, A to B years held per month (window W years)`
  - `none in the file, the window starts empty` (a file from before the normals)
  - `adapted: TEXT` (another window keeps the newest years that fit; a file for another
    number of steps in the year or lacking a field starts empty; so does a file with every
    field and the `climatology.runoff_before` and `climatology.open_water_before` arrays
    but none of `climatology.precipitation_before`, `climatology.snowfall_before` and
    `climatology.evaporation_before`, whose rain, snowfall and evaporation normals were
    sampled, with a message that says so; a file with every field and any other part of
    the five `before` arrays is refused and starts empty)
  - `not restored (REASON), the window starts empty`
  - `not carried over a warm start, the window starts empty`

  `; the month in progress is left out` follows when the window starts in the middle of a
  month: a partial month is not a year.
- Refused: a file from another grid, other σ levels or another land fraction, a file with
  no physics state, and a file that is not a restart or is damaged. Older files without
  the shortwave's split by sky or without normals still load.
- An exact continuation (bit for bit, on any thread count) needs the same settings and the
  same build; the settings note says that something differs, not which setting.
- The outputs cover only the new run and replace those in the same `--out-dir`.
  `monthly_zonal.csv` and `rain_belt.csv` hold the new months with their absolute year and
  month numbers. A run that blows up saves nothing.

**Grid imprint.** `--imprint-block` runs the check of `held-suarez` from
`--imprint-spinup` days after the start to the end, on the four dynamics fields and on
`atm.precipitation`, `atm.evaporation` (mm/day) and `rad.surface_temperature` (K). It is
not saved in restart files. With land the residuals hold the land's pattern as well as the
grid's (the summary says so); with a prescribed sea the surface temperature's `locked`
value is only the zonal fit's residual of the prescribed profile.

**Parameter overrides.** Every physics constant has a dotted name, and
`fms-climate params` lists them all with their defaults.

- The values are numbers, `true`/`false`, or comma-separated lists (`a,b` for a pair). The
  dedicated options apply first, then `--params`, then each `--set` in order; the later
  wins. `--params` allows `#` comments and blank lines.
- The spin-up schedule and the three intervals are not settable by name: the error names
  the option that sets each.
- Each override in force is a line `parameter override: NAME = VALUE (default D)` in the
  description and at the top of `summary.txt`.
- `radiation.water_weights` takes four shares, the strongest part first, refused unless
  each is finite and not negative and they sum to 1, e.g.
  `--set radiation.water_weights=0.1,0.2,0.3,0.4`. `radiation.water_rotation_edge` must
  lie between 0 and 550 cm⁻¹.

The defaults are the working set of 2026-11-28, also held in
`reference/earth/working.params` and `reference/earth/anchored.params` (whose header
records where each constant comes from and which are fitted in runs).
`reference/earth/before-m2.16.params` with `--levels 0.25,0.5,0.85` is the old default
model; `reference/earth/fit2.params` is an older fitted set for four layers. Switches
built and off by default: `radiation.sun_angle`, `radiation.top_interface_profile`,
`radiation.water_rotation` (1 is off), `moisture.clouds.inversion_cover`,
`moisture.clouds.anvil_temperature` (0 is off) and `moisture.convection_below_top_layer`.
`lapse_rate_with_gravity` is on by default (the single-column start's lapse rate scales
with gravity; `false` is the rate per metre at every gravity).
What each parameter does is in [DESIGN.md](DESIGN.md).

**Outputs** in `output/climate/`. By default `run` writes the text files below, four
final-year mean maps (`rad.surface_temperature`, `atm.precipitation`, `atm.evaporation` and
`land.ice_sheet`) and, once the monthly normals hold every month, the four maps of the
climate on the terrain grid (`climate.temperature.png`, `climate.precipitation.png`,
`climate.koppen.png` and `climate.biome.png`), `hydro.rivers.png` and `hydro.basins.png`.
`--all-images` adds every other image named below: the charts
(`zonal_mean.png`, `overturning.png`, `rain_belt.png`, `ocean_heat_transport.png`), the
ocean's maps, the other final-year mean maps, the grid-imprint maps, the surface-pressure
GIF, the maps of the final state and the maps of `hydro.drainage_area`, `hydro.fill_depth`,
`hydro.runoff` and `hydro.discharge`, and the map of `land.open_water_evaporation`. The
blow-up dump is written either way.

- `world.txt`: the world as a world file, as `fms-climate world` prints it.
- `summary.txt`: its second line is the world's `sea:` line;
  then final-year global means (surface temperature, absorbed sunlight, outgoing
  longwave, planetary albedo; clouds and their radiative effects; water vapour, layer
  humidities, precipitation, evaporation; the surface's energy budget); the energy budget
  (net input at the top = atmosphere uptake, enthalpy and latent + slab uptake + kinetic
  energy removed by friction and diffusion + a time-stepping residual); the water budget
  (change = evaporation − precipitation + the time filter's trace + a round-off residual);
  the circulation (overturning cells, Hadley-cell edge, trades' edge, jets, the lowest
  layer's equator-to-pole contrast, the rain belt's mean, furthest north and south with
  their months, and swing, and the largest seasonal range of surface temperature within
  60° of the equator); an inversion block; a line "More global means: …"; a line
  "Monthly normals: …" (the window, the years held per month and their annual means beside
  the final year's, or why `monthly_normals.csv` is not written); the terrain grid's lines
  (below); and, with `--imprint-block`, a grid-imprint block;
- `inversions.csv`: the inversion watch as `measure,value` rows (the largest jump in
  potential temperature across the lowest interface, cell-steps and cells over 63 K, the
  bottom layer's sawtooth, the most top-heavy pair of layers aloft); covers this run's own
  steps; also written by `--stop-after` and the blow-up dump;
- `zonal_mean.csv` and `zonal_mean.png`: winds, layer temperatures and every summarised
  field by latitude, with the extra columns of `annual_cells.csv`; the chart shows surface
  temperature, winds, net radiation, precipitation, evaporation and cloud;
- `overturning.csv`, `overturning.png` and `circulation.csv`: as for `held-suarez`;
  `circulation.csv` adds `equator_pole_contrast_k`, `rain_belt_mean_deg`,
  `rain_belt_north_deg`, `rain_belt_north_month`, `rain_belt_south_deg`,
  `rain_belt_south_month`, `rain_belt_swing_deg`, `tropical_rain_mm_day`,
  `subtropical_rain_mm_day`, `seasonal_temperature_range_k` and
  `seasonal_temperature_range_latitude_deg` (empty before 12 months have completed);
- `rain_belt.csv` and `rain_belt.png`: one row per month,
  `year,month,centroid_latitude_deg,tropical_rain_mm_day,subtropical_rain_mm_day` (the
  centroid of rain within 20° of the equator, the mean rain within 10° and at 20°–30°);
  the chart shows the final 12 months, counted from the northern spring equinox;
- `ocean_heat_transport.csv` and `.png`: northward ocean heat transport by Ekman
  transport, eddies, gyres and diffusion, and their total (PW);
- `ocean.basin.png` (written at the start), `ocean.gyre_streamfunction.png` and
  `ocean.gyre_heating.png` (drawn as by `basins --gyres`);
- final-year mean maps: `rad.surface_temperature`, `rad.outgoing_longwave`,
  `rad.absorbed_shortwave`, `atm.water_vapour`, `atm.precipitation`, `atm.evaporation`,
  `atm.cloud_cover`, `atm.relative_humidity_lower`, `rad.shortwave_cloud_effect`,
  `rad.longwave_cloud_effect`, `land.ice_sheet`, `atm.sea_level_pressure`;
- `annual_cells.csv`: final-year means for every cell, with its latitude, longitude, land
  fraction and the height the atmosphere sees; after the mapped fields come
  `atm.sea_level_pressure` (hPa), `atm.wind_10m_east`, `atm.wind_10m_north`,
  `atm.surface_wind` (m/s), `atm.surface_stress_north` (N/m²),
  `rad.clear_outgoing_longwave`, `rad.clear_absorbed_shortwave`,
  `rad.surface_downward_longwave`, `rad.clear_surface_downward_longwave`,
  `rad.surface_downward_shortwave`, `rad.surface_upward_longwave`, `atm.surface_net_heat`
  (W/m²), `atm.large_scale_precipitation` (mm/day), `dyn.surface_pressure` (Pa), then for
  each layer `l1` (top) to `lN`: `dyn.temperature_lN` (K), `dyn.wind_east_lN`,
  `dyn.wind_north_lN` (m/s), `atm.specific_humidity_lN` (kg/kg) and
  `atm.relative_humidity_lN` (0–1);
- `global_means.csv`: `field,units,global,land,sea`, one row per `annual_cells.csv` field,
  by area (a cell counts towards land by its land fraction, towards sea by the rest; empty
  where there is none);
- `monthly_zonal.csv`: monthly zonal means over the whole run with each band's share of
  the planet (ice cover and volume per unit of the band's whole area); the columns of
  `annual_cells.csv` plus `rad.shortwave_cloud_effect`, `rad.longwave_cloud_effect`,
  `atm.latent_heat_flux`, `atm.sensible_heat_flux` (W/m²), `atm.water_vapour` (kg/m²),
  `atm.evaporation` and `atm.convective_precipitation` (mm/day);
- `heating_zonal.csv`: `latitude_deg,layer,sigma_mid`, then each layer's final-year
  heating in K/day by band and process: `shortwave`, `longwave`, `clear_shortwave`,
  `clear_longwave`, `convection`, `condensation`, `boundary_layer`, `top_bound` (the heat
  of the `--boundary-top-excess` bound), `dissipation` and `physics_total` (the sum of all
  but the clear-sky columns); layers count from 1 at the top;
- `eddy_fluxes.csv`: per band and layer (`latitude_deg,layer,sigma_mid`), the time-mean
  zonal-mean `u_mean`, `v_mean` (m/s), `t_mean` (K) and `q_mean` (kg/kg), then the
  northward fluxes of eastward momentum `uv_*` (m²/s²), heat `vt_*` (K m/s) and moisture
  `vq_*` (kg/kg m/s), each as `_total`, `_mean_flow`, `_stationary` and `_transient`, and
  `eddy_kinetic_energy` (m²/s², transient). With `[·]` the zonal mean and an overbar the
  time mean: total `[mean(uv)]`, mean flow `[ū][v̄]`, stationary `[ū v̄] − [ū][v̄]`,
  transient `[mean(uv) − ū v̄]`, the same for `vT` and `vq`, and energy
  `½[mean(u²) − ū² + mean(v²) − v̄²]`. Samples are four a day of the final year
  (`held-suarez`: after the spin-up);
- `monthly_cells.csv` (with `--monthly-cells`): `month,cell`, then each cell's means over
  each of the final 12 months of `rad.surface_temperature`, `atm.surface_air_temperature`,
  `atm.precipitation`, `atm.convective_precipitation`, `atm.evaporation`,
  `atm.sea_level_pressure`, `atm.wind_10m_east`, `atm.wind_10m_north`,
  `atm.surface_stress_east`, `atm.surface_stress_north`, `atm.cloud_cover`,
  `rad.outgoing_longwave`, `rad.absorbed_shortwave`, `rad.clear_outgoing_longwave`,
  `rad.clear_absorbed_shortwave`, `rad.shortwave_cloud_effect`,
  `rad.longwave_cloud_effect`, `atm.surface_net_heat`, `land.snow`, `land.soil_water` and
  `ocean.ice_fraction`; `cell` is the index in the order of `annual_cells.csv`;
- `monthly_normals.csv`: `month,cell,years`, then each normal's field
  (`atm.surface_air_temperature` in K, `atm.precipitation` and `atm.evaporation` in
  mm/day, `atm.snowfall`, `land.soil_water`, `land.snow` and `land.runoff` in mm/day per
  unit area of the whole cell, `land.open_water_evaporation` in mm/day per unit area
  of open water and, by default, `land.temperature_2m` in K); `month` is 1 to 12 from the
  March equinox, `cell` a climate cell and `years` the years held of that month; rows by
  month, then cell; written only when every month holds a year;
- by default (`--climate-temperature 2m`), which changes nothing in the run but what
  it adds:
  - `monthly_normals.csv` has `land.temperature_2m` (K) as its last column, the ninth
    normal;
  - the terrain grid's climate reads that temperature in place of
    `atm.surface_air_temperature`: `climate.temperature.png`, the Köppen classes
    (`koppen.csv`, `climate.koppen.png`), the biomes (`biomes.csv`, `climate.biome.png`),
    `land_climate.csv` and the land temperature lines of `summary.txt` (the "Land 2 m air
    temperature" lines, and the "Monthly normals" line naming `land.temperature_2m`);
    the headers do not change;
  - `summary.txt` says that the terrain-grid climate reads `land.temperature_2m`, and
    gives the final year's area-weighted 2 m air temperature less the skin temperature
    over the land, the sea and the ice sheets (K), on one line;
  - `annual_cells.csv` and `global_means.csv` gain the columns `atm.temperature_2m` (the
    cell's, the tiles' mean) and `land.temperature_2m` (the land tile's), final-year means
    in K, after the mapped fields' columns that precede the extra ones, as the other
    extra fields; `--all-images` also draws `atm.temperature_2m.png`;
  - a restart file saved with it carries `physics.temperature_2m`, `physics.land_temperature_2m`
    and the ninth normal;
- with `--climate-temperature surface-air` none of that is added: eight normals, the
  climate reads `atm.surface_air_temperature`, and a restart file carries neither 2 m
  array. Resuming a file across a change of the option is adapted with its warning;
- with `land.dry_brightening` above 0, the land's year's mean wetness
  (`land.wetness_year`, 0 to 1, the start where a cell has no land) is published:
  - `annual_cells.csv` and `global_means.csv` gain it as a column and a row,
    `monthly_cells.csv` as a column, and `--all-images` also draws
    `land.wetness_year.png`;
  - a restart file saved with it carries `physics.wetness_year`;
- `koppen.csv`: `class,code,name,group,land_share,area_km2`, the thirty Köppen–Geiger
  classes of the terrain grid's land by the normals; `biomes.csv`:
  `biome,key,name,land_share,area_km2`, the twelve biomes;
- `land_climate.csv`: one row per land terrain cell,
  `cell,latitude_deg,longitude_deg,area_km2,height_m,temperature_k,precipitation_mm_day,warmest_month_k,coldest_month_k,koppen,moisture,biome`:
  annual means of the terrain-grid climate, the warmest and coldest month, the class's
  code, the moisture index (empty with no growing month) and the biome's key; areas use
  the planet's radius; `cell` is the terrain cell's index;
- the terrain grid's four maps (`climate.temperature.png`, `climate.precipitation.png`,
  `climate.koppen.png`, `climate.biome.png`): annual means of the monthly normals at the
  terrain's height, and the classes in colour with a legend; the terrain grid's lines in
  `summary.txt` give the grid and its land share, the land's annual mean temperature on
  each grid and their difference, the global mean rain on each grid and their ratio, the
  Köppen groups' and largest classes' land shares, the biomes' land shares and the
  moisture index. Where there is no land, or the normals lack a month, one line says so;
- the rivers' lines in `summary.txt`, when the normals hold every month: the land's annual
  mean runoff on the climate grid (m³/s, and mm/day over the model's land) and on the
  terrain grid, their ratio, the stranded runoff and what reaches the sea; the five
  largest river mouths by annual discharge (latitude, longitude, m³/s, basin km²); the
  routing height; a rivers line precedes the mouths: the threshold, the river cells and
  their share of the land's area, the river mouths. The run publishes
  `hydro.drainage_area`, `hydro.fill_depth`, `hydro.runoff` and `hydro.discharge` as fields;
- the lakes' flow, unless `--no-lakes`: what reaches the sea, the river cells, the river
  mouths, `rivers.csv` (its `basin_area_km2` is the basin by where the climate's water
  ends), `land_rivers.csv`'s `discharge_m3s` and `river`, `hydro.rivers.png` and
  `hydro.discharge` all follow it. `land_rivers.csv`'s `mouth` and `drainage_area_km2`
  stay the terrain's. Headers do not change;
- the open water's line in `summary.txt`, after the rivers' first line (the land's runoff),
  when the normals hold every month: `Open-water evaporation at land cells, annual mean of
  the monthly normals: X mm/day (land-area mean); least Y, most Z mm/day` on one line (the
  land-area mean weighs each cell by its area times its land fraction; least and most are
  over the cells with land, in mm/day, three decimals), or `Open-water evaporation at land
  cells: no land` where no cell has land;
- the lakes' lines in `summary.txt`, after the open water's line, before the rivers
  line:
  `Lakes, from the year's balance of the monthly normals: N open, A km² losing Q m³/s; N
  closed, A km² losing Q m³/s; N dry pans; closed basins A km², P% of the land's area`
  on one line (areas in km², losses in m³/s, P to two decimals). With lakes, it is followed
  by `Largest lakes by area (latitude, longitude: km², open or closed, inflow m³/s, outflow
  m³/s):` and the five largest, one per line, at each lake's lowest cell:
  `  LAT, LON: A km², open, Q m³/s, Q m³/s` (`closed` for a closed lake). With
  `--no-lakes`, one line: `Lakes: not worked out (--no-lakes); every hollow is full and
  overflowing`;
- `land.open_water_evaporation.png` (`--all-images`): the map of what open water with no
  heat store would evaporate at each cell with land, the annual mean of the monthly
  normals, on the climate grid; cells with no land in the class maps' sea colour,
  outside the colour range;
- `hydro.rivers.png`: the land, ice, sea and the rivers from `--river-flow` in four
  classes of yearly flow (1, 10, 100 and 1,000 times it, 1 to 4 pixels):
  - with lakes, every lake, open and closed in two colours, over every line: a cell is
    drawn as lake when at least half wet or its lake's only wet cell; a river for every
    river cell that is no drawn lake cell and no pit; an open lake's outflow, when it
    reaches the threshold, from its exit cell to the cell it enters; no red;
  - with `--no-lakes`, each pit's overflow in red instead, and no lake;
  - the legend names the red only when the map draws an overflow and keys an open and a
    closed lake only when the map holds one;
- `hydro.basins.png`: every land cell in the colour of its basin, the basins by where
  their water ends; with `--no-lakes`, by the terrain's mouths:
  - basins that reach the sea in eight cool or neutral colours, closed basins (ending in
    a lake or a dry pan) in four warm ones;
  - colours are chosen from the largest basin down, so that neighbouring basins of a
    family differ (if every colour of a family is held by neighbours, the one held by the
    fewest);
  - the drawn lakes lie on top, with no rivers and no pans; none with `--no-lakes`;
  - the legend: what the colours mean; the number of basins, how many are closed and
    their share of the land; a key to the lakes the map holds;
- `lakes.csv` (not with `--no-lakes`): one row per lake, the largest by area first, then
  one row per dry pan, by its basin's area; areas in km², flows in m³/s, seven
  significant digits:
  - header: `lake,kind,cell,latitude_deg,longitude_deg,cells,area_km2,level_m,depth_m,volume_km3,inflow_m3s,loss_m3s,outflow_m3s,months_spilling,exit,into,end,end_cell,basin_area_km2,in01,…,in12,out01,…,out12`;
  - `lake`: the row's number from 1; `kind`: `open`, `closed` or `pan`;
  - `cell`, `latitude_deg`, `longitude_deg`: a lake's lowest terrain cell, a pan's pit;
  - `cells`, `area_km2`, `volume_km3`: the wet cells, their area and the water held;
  - `level_m`: the lake's level (a pan's pit height); `depth_m`: the level less the
    lowest cell's height;
  - `inflow_m3s`, `loss_m3s`, `outflow_m3s`: the year's; `months_spilling`: the months
    with an outflow above 0;
  - `exit`, `into`: an open lake's exit cell and the cell its outflow enters; empty for
    the others;
  - `end`, `end_cell`: where the lake's water ends: `sea` and the mouth, `lake` and that
    closed lake's lowest cell, or `pan` and its pit; a closed lake's is itself, a pan's
    its own pit;
  - `basin_area_km2`: the area of the basin ending in a closed lake or a pan; empty for
    an open lake;
  - `in01` to `in12`, `out01` to `out12`: each month's inflow and outflow, `01` the month
    that begins at the March equinox; a pan's are 0, as are its other numbers but
    `level_m`;
- `rivers.csv`: one row per river mouth, largest first: its basin, yearly flow, months
  flowing and each month's flow (`m01` begins at the March equinox); `land_rivers.csv`:
  one row per land cell: its next cell, mouth, drainage area, runoff, yearly flow and
  whether it is a river;
- `imprint.csv` and its maps (with `--imprint-block`), as for `held-suarez`, for the seven
  fields of the check;
- `bottom_budget.csv` (with `--bottom-budget`): one row per step and cell, the bottom
  layer's heat budget in W/m²: centred tendency, horizontal advection, the vertical term
  (and the ascent, kg m⁻² s⁻¹), hyperdiffusion, radiation, sensible heat, entrainment, the
  bound's heat (`interface`), the emission lag, moist heating and the residual, with
  context columns;
- `diagnostics.csv`, the surface-pressure GIF, maps of the final state, `timing.csv`,
  `solver.csv` and the blow-up dump, as for `baroclinic`.

**Scripts that read a run.** Each takes `--help`.

- `python3 scripts/compare_earth.py output/<run>`: an Earth run against observations
  (temperature, rain, radiation, cloud, wind, sea ice), globally, by latitude and over a
  few regions; see [reference/earth/SOURCES.md](../../reference/earth/SOURCES.md).
- `.venv/bin/python scripts/scorecard.py output/<run>`: one row per measure with the
  model's value, the observed value and the difference. Rows that depend on the layers are
  compared only when `reference/earth/circulation_ncep.csv` is on the run's layers
  (otherwise "—" and a warning). `--members output/<run2> …` adds the spread across runs;
  `--csv FILE` writes the table.
- `.venv/bin/python -I scripts/tune_earth.py CONFIG.json`: a bounded least-squares fit of
  constants, each evaluation an Earth run with the sea prescribed, scored by the
  scorecard; it writes `evaluations.csv`, `best.params`, `report.txt` and `fit.log` in its
  `out_dir`.
- `python3 -I scripts/koppen_agreement.py A/land_climate.csv B/land_climate.csv`: how far
  two climates on one terrain grid agree, cell by cell and by area (the files must have
  the same `--terrain-frequency`): the share of area with the same class, for Köppen the
  same first letter and the first letters' confusion table, the largest disagreements and
  each class's share in A and in B. `--column biome` compares the biomes of two runs;
  `--pairs N` (12) sets the pairs listed. Two runs of one model give the noise floor; a
  run against the file of `observed` gives its score.
- `.venv/bin/python -I scripts/build_peel_koppen.py --cells A.csv --out FILE`: Peel et
  al.'s (2007) own Köppen map on the terrain cells that the `land_climate.csv` files given
  by `--cells` name (the option may be repeated), as a table `koppen_agreement.py` reads.
  `--raster DIR` names the supplement's grid (default under `docs/sources/M3/`). It prints
  the check of its reader, the map's land shares beside the paper's, and how much of the
  cells' area their classes hold.
- `.venv/bin/python -I scripts/earth_chain.py run --params FILE --out DIR`: the
  refit-and-check sequence as one command, ending in `DIR/report.txt`. Exit status 3 means
  a fit ended within 2% of a bound, 1 a failed run, 2 an `--out` that already holds a
  step's results.

### Radiation check

`fms-climate radiation-check --columns FILE` feeds the model's clear-sky radiation a file
of atmospheric columns and compares the outgoing longwave with CERES's and the surface's
downward longwave with NCEP's. It runs no model.

| Option | Default | Meaning |
|---|---|---|
| `--columns FILE` | required | The columns file, built on the layers of `--levels` |
| `--levels σ,σ,…` | `0.125,0.25,0.4,0.6,0.85` | Interior layer interfaces, as for `run` |
| `--set NAME=VALUE`, `--params FILE` | none | Physics parameters, as for `run` (the file first) |
| `--co2 PPM` | 420 | CO₂ |
| `--top-temperature mass\|theta` | `mass` | Layer 1's temperature: plain mass-weighted mean, or mean potential temperature times mean Exner function |
| `--top-humidity` | `extended` | Layer 1's humidity: `extended`, `ncep` (zero above 300 hPa) or a value in kg/kg |
| `--out FILE` | none | Also write the results as CSV |

The other layers always take the potential-temperature definition, the model's. The
columns come from two scripts, run from the repository root:

- `.venv/bin/python -I scripts/build_columns.py [--sigma LIST] [--out FILE]`: observed
  columns (NCEP layers, ERA5 skin temperature), written to `data/reference/columns.csv`
  unless `--out` names another file; on the six default layers unless `--sigma` gives
  other interior interfaces (as `run --levels`);
- `.venv/bin/python -I scripts/build_model_columns.py RUN OUT.csv`: a run's own
  annual-mean columns from its `climate/annual_cells.csv`, on the layers on line 1 of its
  `climate/summary.txt`; it also reads `reference/earth/grids`.

NCEP has no humidity above 300 hPa. In the columns file the humidity of layers 2 and below
(`q_lk`) is extended above 300 hPa (the 300 hPa relative humidity carried up to 100 hPa;
O-75); `q_l1` counts it as zero and `q_l1_extended` is layer 1 on the extended profile.
The first line states the interior interfaces, e.g.
`# sigma_interfaces 0.25 0.4 0.55 0.7 0.85`; a file on other interfaces than `--levels`
is refused, and the message names both. The gridded references
(`reference/earth/grids/*.npz`, read through `scripts/reference_grids.py`) are written by
`scripts/build_reference.py`; see
[reference/earth/SOURCES.md](../../reference/earth/SOURCES.md).

The output has one row per measure and band: the clear-sky outgoing longwave and downward
longwave at the surface, global and by 10° band, each with its root-mean-square difference
from the observed value over the bands and months and over the file's rows; the spectral
groups of each (CO₂ band, window, water cores, water edges); the outgoing longwave by
source (`clear_olr_from_layer1` … `clear_olr_from_layerN`, `clear_olr_from_surface`); the
drop for doubled CO₂ and the rise for 1 K of warming at unchanged relative humidity
(whole, skin only, air only); the temperature at each layer edge (`edge_temperature_*`)
and the observed 2 m and skin temperature; the clear-sky longwave heating of each layer
and the surface (`clear_lw_heating_layer1` … `clear_lw_heating_layerN`,
`clear_lw_heating_surface`, W/m², negative for a loss); and `clear_olr_water_rotation` and
`clear_surface_down_water_rotation`, 0 at `radiation.water_rotation = 1`.

#### Against line-by-line results

`.venv/bin/python -I scripts/line_by_line_check.py` feeds `radiation-check` the saturated
columns of the model output archive of Goldblatt et al. (2013; see
[REFERENCES.md](../../REFERENCES.md)) and compares the model with the archive's
line-by-line fluxes: outgoing longwave, downward longwave at the surface, each layer's
cooling, and the fall in outgoing longwave per doubling of CO₂. The archive is not in the
repository: download it from the link in REFERENCES.md and unpack it.

The columns are a moist pseudo-adiabat to a tropopause at 215 K, isothermal above,
saturated, with 1 bar of background gas. Gas sets: `B0` water vapour alone (the model gets
0.001 ppm of CO₂), `preind` 287 ppm, `rcp85-2100` 936 ppm, `E3` 3,000 ppm, `E2b` 5,000
ppm, `E4` 30,000 ppm. All but `B0` carry methane and nitrous oxide, which the model lacks,
so only `B0` compares like for like in absolute terms; `E3` to `E2b` to `E4` step CO₂
alone.

| Option | Default | Meaning |
|---|---|---|
| `--archive DIR` | `docs/sources/M2/goldblatt-model-archive` | The unpacked archive |
| `--levels σ,σ,…` | `0.125,0.25,0.4,0.6,0.85` | Interior layer interfaces, as for `run` |
| `--params FILE`, `--set NAME=VALUE` | none | Physics parameters, as for `run` |
| `--temperatures K,K,…` | `260,270,…,330` | Surface temperatures; the archive has 260 to 400 K in 10 K steps |
| `--gases NAME,NAME,…` | `B0,preind,E3,E2b,E4` | Gas sets |
| `--bin PATH` | `target/release/fms-climate` | The program |
| `--out DIR` | `output/line-by-line` | Where the column files and `report.txt` go |

#### The longwave anchor

`.venv/bin/python -I scripts/anchor_longwave.py --columns FILE --start FILE --out PREFIX`
fits the longwave's gas constants outside any run, each evaluation a handful of
`radiation-check` calls on the columns file's layers. `--start` is a parameter file: its
`radiation.*` constants are the starting point, and the whole file goes to every
evaluation. It writes `PREFIX.params` (the constants as overrides) and `PREFIX.txt` (the
measures), with working files in `PREFIX.work/`.

The cost is a sum of blocks, each worth one unit when its root-mean-square error equals
its tolerance:

| Block | Target | Tolerance |
|---|---|---|
| `olr` | CERES clear-sky outgoing longwave on the observed columns, in 10 K bins of 2 m temperature weighted by area, less 2.3 W/m² for its cloud-free sampling and `--averaging` | 1.5 W/m² |
| `dlr` | NCEP clear-sky downward longwave at the surface on the same bins, plus 3.0 | 4 W/m² |
| `share` | CO₂'s share of the clear-sky greenhouse effect, 30.5 W/m² (Kiehl & Trenberth 1997) | 2 W/m² |
| `drop` | The fall in outgoing longwave for doubled CO₂ on the observed columns, `--drop` | `--drop-tolerance` |
| `slopes` | The rise of outgoing longwave per kelvin on Koll & Cronin (2018)'s idealised column, 2.2 W/m² per K over four ranges from 230 to 300 K | 0.2 each |
| `lbl-olr` | Line by line: the outgoing longwave with water vapour alone | 2 W/m² |
| `lbl-cooling` | Line by line: each layer's cooling, with water vapour alone and with pre-industrial gases | 3 W/m² |

The report also prints the model minus line by line on the line-by-line columns, whether
or not those blocks are in the cost, and marks a constant that ends within 2% of a bound.

Other options (see `--help`):

- `--free A,B,…` (default `water_opacity,continuum_opacity,co2_width,co2_wing`; empty to
  only evaluate) picks from `water_opacity`, `water_spread`, `share_ratio` (one ratio
  between successive shares of the water bands) or `ratio_1`, `ratio_2`, `ratio_3`,
  `water_edge`, `continuum_opacity`, `co2_width` and `co2_wing`;
- `--weight BLOCK=W` scales a block's cost (1 each; 0 leaves it out, still reported);
  `--bound NAME=LOW,HIGH` replaces a constant's bounds;
- `--averaging` (2.6 W/m², on the six default layers) is what a run's clear-sky outgoing
  longwave exceeds its monthly-mean columns' by; `--drop` and `--drop-tolerance` (3.805,
  0.05 W/m²); `--rotation-edge` (`radiation.water_rotation_edge`, default `--start`'s or
  350 cm⁻¹);
- `--lbl-temperatures` (`260,270,280,290,300`), `--iterations` (12), `--archive` and
  `--bin` (as above), `--threads` (calls at a time, 8).

### Observed climate

`fms-climate observed` judges the downscaling operator on observed Earth. ERA5's climate
on the terrain grid is the truth; its area mean on the climate grid is brought back to
the terrain grid, temperature with a lapse-rate correction and precipitation by each
spread, so the errors are the operator's alone. It also classifies the truth and the
returned climate by Köppen–Geiger. It runs no model.

| Option | Default | Meaning |
|---|---|---|
| `--observed FILE` | `data/reference/observed_climate.bin` | The observed climate, from `scripts/build_observed_climate.py` |
| `--terrain-frequency F` | 160 | Terrain grid frequency (10·F² + 2 cells; 160 ≈ 256k cells, about 48 km) |
| `--climate-frequency F` | 32 | Climate grid frequency (32 ≈ 10k cells, about 240 km; 16 ≈ 2.5k); at most half the terrain grid's |
| `--lapse-rate K` | 6.5 | The fixed lapse rate of the temperature correction (K/km, positive = colder higher) |
| `--threads N` | every core | Threads; `RAYON_NUM_THREADS` also sets it |
| `--width W` | 1024 | Image width in pixels (height is half) |
| `--out-dir DIR` | `output` | Files go to `DIR/observed/` |
| `--smooth` | off | Blend between cell centres instead of drawing each cell flat |

The other [image options](#images) are accepted and not used.

The file is built from ERA5 by
`.venv/bin/python -I scripts/build_observed_climate.py [--out FILE]` (default
`data/reference/observed_climate.bin`, gitignored), from the cache that
`scripts/build_prescribed_sea.py` makes of ERA5's 1991–2020 monthly climatology: 2 m
temperature, precipitation, surface height and the land–sea mask on a 0.25° grid. It is
`FMSOBS 1 <nlat> <nlon>` on one line, then little-endian `f32` arrays of `nlat × nlon`:
height (m), land share (0–1), then 12 × temperature (K) and 12 × precipitation (mm/day)
for the calendar months, then the same for the model's months (twelfths of the year from
the March equinox).

Outputs in `output/observed/`:

- `summary.txt`: the errors at no lapse rate, at `--lapse-rate` and at the best-fit rate,
  by group and by month; the best-fit rate over all land, by month and by latitude band;
  the precipitation's errors by spread; the Köppen–Geiger classes and their agreements;
  the printed summary is the same;
- `temperature.csv`: `rate,rate_k_per_km,group_kind,group,land_area_share,period,rms_k,
  bias_k`, for each rate, group (all land, latitude bands, height-difference classes,
  coast and interior) and period (annual, each month `M0`…`M11`, and the monthly RMS);
- `lapse_rate_fit.csv`: `scope,name,rate_k_per_km` (all land, by month, by band);
- `precipitation.csv`: `spread,annual_rms_mm_day,annual_mae_mm_day,annual_bias_mm_day,
  monthly_rms_mm_day,global_total_relative_error,land_total_relative_error`, for the
  `parent`, `interpolated` and `conserving` spreads;
- `koppen_shares.csv`: `class,code,name,group,model_months,calendar_months,returned`, each
  class's land share in the truth by the model's months, by the calendar months, and in the
  returned climate; `koppen_agreement.csv`: `comparison,reference,same_class,same_group`;
  `koppen_disagreements.csv`: `model_months,calendar_months,land_area_share`;
- the maps `observed_temperature.png`, `observed_precipitation.png`,
  `temperature_error.png` (at `--lapse-rate`) and `precipitation_error.png` (conserving),
  and the class maps `koppen_observed.png` (the truth by the model's months) and
  `koppen_returned.png` (the climate returned from the climate grid);
- `land_climate.csv` (the truth's classes by the model's months), `land_climate_calendar.csv`
  (by the calendar months, with the model months' annual values) and
  `land_climate_returned.csv` (the returned climate's classes and own annual values), in
  the format of `run`'s `land_climate.csv` without its `moisture` and `biome` columns, with
  areas in km² for Earth's radius of 6,371 km. `land_climate.csv` is the reference that
  `scripts/koppen_agreement.py` scores a run's against.

### Point probes

`fms-climate probe` reads each field at the cell nearest the point, on that field's own
grid, without interpolating. Non-cell fields are resampled to that cell as maps are, so a
probe and a map agree. Vector fields give two columns, `NAME.east` and `NAME.north`.

| Option | Default | Meaning |
|---|---|---|
| `--lat`, `--lon` | required | Location in degrees; south and west are negative |
| `-f`, `--field NAME` | required | Field to record; repeatable |
| `--days D`, `--hours H` | 1, 0 | How long to record |
| `--every N` | 1 | Record every N base steps, starting with the first |
| `--width W` | 1024 | Chart width in pixels |
| `--out-dir DIR` | `output` | Where files go |

Files are named after the location, e.g. `probe_33.9S_18.4E.csv` and `.png`.

- The CSV has one row per sample: `step`, `time_s`, `day` (solar days since `t = 0`),
  `year`, `day_of_year` (from 1), `hour`, then one column per field headed `NAME [units]`,
  in full precision (Rust's shortest round-trip form). A sample after step `s` holds the
  fields for time `s · dt`.
- The chart has one panel per column on a shared time axis (hours for runs of up to 3
  days, otherwise days); each panel title gives the cell read and its centre.
- The probe also prints each column's min, max and mean.

When N divides the day (e.g. `--every 48` at 48 steps per day) every sample lands at the
same time of day: good for seasonal curves, but a diurnal signal shows as a fixed offset.
Use `--every 1` or a daily-mean field to see the whole cycle.

## Examples

```sh
# Every field at noon on day 1; the June solstice's daily sunlight
fms-climate dump --all --hours 12
fms-climate dump -f planet.daily_insolation --days 92 --smooth

# A year of daily-mean sunlight; one day of the terminator moving
fms-climate animate
fms-climate animate -f planet.toa_insolation --days 1 --frames 48

# Rendering self-test
fms-climate patterns --smooth

# Earth's terrain on both grids; Earth's basins and gyres
fms-climate dump -f terrain.elevation -f terrain.surface_height_stddev \
    --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif
fms-climate basins --gyres --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif

# Earth's drainage network and its largest rivers against the paper's; the continent's
fms-climate drainage --world worlds/earth.world
python3 -I scripts/river_basins.py output/drainage/drainage.csv
fms-climate drainage --continent --ocean-fraction 0.5 --river-area 5000

# Two diurnal cycles at the equator; a year sampled once a day
fms-climate probe --lat 0 --lon 0 -f planet.toa_insolation --days 2
fms-climate probe --lat 60 --lon -150 -f planet.daily_insolation \
    --days 365.2422 --every 48

# Flow over a mountain (15 days); a storm life cycle on a jet (30 days)
fms-climate williamson --case 5 --terrain-frequency 90
fms-climate baroclinic --terrain-frequency 90

# The dynamical-core benchmark, 1200 days
fms-climate held-suarez --terrain-frequency 64 --climate-frequency 32

# Print a world as a world file; a run on Earth's terrain from the shipped one
fms-climate world --solar-day 30 --radius 3390 > small.world
fms-climate run --world worlds/earth.world
python3 -I scripts/river_basins.py output/climate/land_rivers.csv

# Earth's basins with the sea 120 m lower; a continent world with half ocean
fms-climate basins --world worlds/earth.world --sea-level -120
fms-climate world --continent --ocean-fraction 0.5

# The turned Earth's terrain; a run of it at 2.5k cells
fms-climate dump -f terrain.elevation --world worlds/turned-earth.world
fms-climate run --world worlds/turned-earth.world --climate-frequency 16

# A larger planet of a dimmer star, at 2.5k cells
fms-climate run --world worlds/larger-planet.world --climate-frequency 16

# Every physics parameter and its default, as a --params file
fms-climate params > my.params

# A doubled-CO₂ aquaplanet at 2.5k cells (12 years)
fms-climate run --terrain-frequency 32 --climate-frequency 16 --co2 840

# A run that saves its state, then one more year from it
fms-climate run --terrain-frequency 32 --climate-frequency 16 \
    --save-restart output/spun.fmsrst
fms-climate run --terrain-frequency 32 --climate-frequency 16 \
    --restart output/spun.fmsrst --years 1

# Three more years from it, the monthly normals averaged over three years of each month
fms-climate run --terrain-frequency 32 --climate-frequency 16 \
    --restart output/spun.fmsrst --years 3 --normal-years 3

# The downscaling operator on ERA5 (build the file first), then a run's Köppen classes
# against the observed ones, both on the default terrain grid
.venv/bin/python -I scripts/build_observed_climate.py
fms-climate observed
python3 -I scripts/koppen_agreement.py output/climate/land_climate.csv \
    output/observed/land_climate.csv

# The same run against Peel et al.'s own map (the paper's supplement, unpacked under
# docs/sources/M3/)
.venv/bin/python -I scripts/build_peel_koppen.py --cells output/climate/land_climate.csv \
    --out output/peel/land_climate.csv
python3 -I scripts/koppen_agreement.py output/climate/land_climate.csv \
    output/peel/land_climate.csv
```
