# Introductory brief: `fms-climate`

For a developer new to this codebase.

- **Covers:** what each crate does, how a run flows through them, what each crate exposes,
  and where to read next.
- **Leaves out:** the physics' detail ([DESIGN.md](docs/climate/DESIGN.md)), the command
  line's options ([CLI.md](docs/climate/CLI.md)) and how the project is worked on
  ([CLAUDE.md](CLAUDE.md)).
- **Written** 2026-12-11 against `dev` at `6e3c717`. The code is the authority.

## 1. The project

- `fms-climate` is a near-physical climate model of imagined, roughly Earth-like planets,
  in Rust.
- **Input:** a planet (radius, gravity, day, year, tilt, orbit, star, pressure, CO₂) and
  its terrain (a heightmap, an idealized continent or a blank ocean).
- **Simulated:** the atmosphere, the ocean with its sea ice, and the land surface.
- **Derived from the result:** monthly normals, Köppen–Geiger classes, biomes, rivers,
  lakes and basins.
- **Output:** maps (PNG, GIF), CSV tables and a text summary, from a headless command-line
  runner. The viewer is a placeholder.
- It is one module of the `fms` family ([docs/PLAN.md](docs/PLAN.md)): editor, climate,
  geo and civ. Only climate is built.

Three properties shape most of the code:

- **Determinism.** The same build and inputs give bit-identical results on any thread
  count, and on macOS, Windows and Linux.
- **Conservation.** Energy and water budgets close by construction, and tests hold them.
- **Anchored physics.** Constants are fixed against observations outside any run. A frozen
  or uninhabitable world is a valid result.

### Status

| Milestone | What                                           | State       |
| --------- | ---------------------------------------------- | ----------- |
| M1, M1.5  | Grids, fields, scheduler, planet, CLI, tooling | Done        |
| M2        | The headless GCM, tuned against Earth          | Done        |
| M3        | Hydrology, climate classes and vegetation      | In progress |
| M4        | Determinism audit, resume saves, long runs     | Planned     |
| M5        | The viewer                                     | Planned     |

The current step is the "Next" line of [ROADMAP.md](docs/climate/ROADMAP.md).

## 2. Architecture

Fifteen crates in one Cargo workspace (`crates/*`), about 100,000 lines of Rust with their
tests. A package is named `fms-<folder>`, except `crates/cli`, whose package and binary
are `fms-climate`.

```mermaid
flowchart TB
  subgraph bin["Binaries"]
    cli["fms-climate (crates/cli)<br/>commands, the run loop, all output"]
    viewer["fms-viewer<br/>placeholder"]
  end

  subgraph orch["Orchestration"]
    sim["fms-sim<br/>World, world files, a run's normals,<br/>terrain-grid climate, rivers, lakes"]
  end

  subgraph model["The model, on the climate grid"]
    atmos["fms-atmos<br/>dynamical core, column physics"]
    ocean["fms-ocean<br/>slab ocean, currents, sea ice"]
  end

  subgraph products["Products: read from a run, never fed back"]
    climatology["fms-climatology<br/>normals, downscaling, Köppen, biomes"]
    hydro["fms-hydro<br/>drainage, discharge, lakes"]
    routing["fms-routing<br/>flow routing, hollows"]
  end

  subgraph world["The world"]
    worldgen["fms-worldgen<br/>heightmaps, sea mask, terrain statistics"]
    planet["fms-planet<br/>orbit, insolation"]
  end

  subgraph found["Foundations"]
    sched["fms-sched<br/>systems, scheduler, calendar"]
    fields["fms-fields<br/>field registry"]
    grid["fms-grid<br/>meshes, operators, two-level map"]
    restart["fms-restart<br/>restart files"]
    math["fms-math<br/>portable libm"]
  end

  cli --> sim
  cli ==> atmos
  viewer --> sim
  sim --> worldgen
  sim --> planet
  sim --> climatology
  sim --> hydro
  sim --> sched
  sim -.->|CellField only| atmos
  atmos --> ocean
  atmos --> planet
  ocean --> grid
  ocean --> restart
  hydro --> routing
  routing --> grid
  climatology --> grid
  worldgen --> grid
  planet --> grid
  sched --> fields
  fields --> grid
  grid --> math
```

How to read it:

- An arrow means "uses". Arrows that another path implies are left out: every crate
  reaches `fms-grid` and `fms-math`, and the CLI uses most crates directly.
- **The thick arrow is the one to remember.** `fms-climate run` builds and steps the GCM
  itself. `fms-sim` does not own the climate run yet; roadmap M3 step 8 moves it there.
- **The dotted arrow:** `fms-sim` takes one type from `fms-atmos`, `CellField`, to sample
  the physics' fields into monthly normals.
- **Isolation that is deliberate:**
  - `fms-ocean` knows nothing of the atmosphere. Fluxes and stresses come in as numbers,
    temperatures go out.
  - `fms-routing` knows a mesh, heights and an outlet mask, and nothing of climate. It is
    shared with the future `fms-geo`.
  - `fms-climatology` and `fms-hydro` take plain slices. They do not know `World`.
- **Declared but not used today** (in the manifests, not in the code):
  - `fms-atmos`: `fms-fields`, `fms-sched`;
  - `fms-climatology`: `fms-fields`, `fms-sched`, `fms-planet`;
  - `fms-worldgen`: `fms-fields`, `fms-planet`;
  - `fms-sim`: `fms-ocean`.

### The crates at a glance

| Package           | Lines | Role                                                 |
| ----------------- | ----- | ---------------------------------------------------- |
| `fms-math`        | 0.2k  | Portable transcendental functions                    |
| `fms-grid`        | 4.3k  | Icosahedral meshes, TRiSK operators, two-level map   |
| `fms-fields`      | 1.1k  | Registry of named, typed per-element arrays          |
| `fms-sched`       | 1.3k  | Systems, the scheduler, the calendar                 |
| `fms-restart`     | 0.7k  | Restart files: named `f64` arrays, bit for bit       |
| `fms-planet`      | 1.0k  | Planet parameters, orbit, insolation                 |
| `fms-worldgen`    | 3.4k  | Heightmap import, resampling, sea mask, terrain      |
| `fms-ocean`       | 8.3k  | Two-layer slab ocean, currents, gyres, sea ice       |
| `fms-atmos`       | 37k   | Dynamical core, column physics, diagnostics          |
| `fms-routing`     | 4.4k  | Flow routing and hollows on a mesh                   |
| `fms-hydro`       | 3.1k  | Drainage, discharge, lakes                           |
| `fms-climatology` | 3.8k  | Monthly normals, downscaling, Köppen, biomes         |
| `fms-sim`         | 8.8k  | The `World`, world files, a run's products           |
| `fms-climate`     | 24k   | The command-line runner and everything it writes     |
| `fms-viewer`      | 13    | Placeholder that links `fms-sim`                     |

Lines are Rust lines under the crate, with its tests, examples and benches.

## 3. Concepts to hold first

**Two grids.** Both are icosahedral Voronoi meshes (hexagons and 12 pentagons) with
`10·f² + 2` cells at frequency `f`.

- **Climate grid** (coarse): the GCM runs here. 10,242 cells at the default `f = 32`;
  experiments use 2,562 (`f = 16`).
- **Terrain grid** (fine): elevation, the sea mask and everything derived after a run
  (classes, biomes, rivers, lakes). 256,002 cells at the CLI's default `f = 160`.
- **`TwoLevelMap`** links them. Each terrain cell has one parent climate cell, and three
  climate cells with barycentric weights for interpolation.
- **Staggering** is a C-grid: scalars at cells, the wind's normal component at edges,
  vorticity at vertices.

**Where state lives.** There are two homes, and the GCM uses the second.

- **The field registry** (`fms-fields`): named arrays such as `terrain.elevation`.
  - It holds the world's geometry and terrain.
  - It is the surface the maps are drawn from.
  - The scheduler (`fms-sched`) runs `System`s over it. Today those are the two
    insolation systems only.
- **The model's own structs**, stepped directly, outside the scheduler:
  - `LayeredState`: the atmosphere's prognostics (`ps`, `u`, `theta_ps`, `q_ps`);
  - `ColumnPhysics`: land, the last radiation call, held fluxes, budgets;
  - `Ocean`: both layers, the ice, the gyres.
- **The bridge** is `Forcing::cell_fields()`: a list of named `CellField`s the physics
  reports on request. The CLI samples it, averages it and copies results into registry
  fields to draw them.

**Time.**

- `t = 0` is the northern vernal equinox, at midnight at longitude 0.
- A "day" is the planet's solar day. The step `dt` divides it into a whole number of
  steps.
- A run's year is 12 equal months counted from the March equinox: the model's months, not
  the calendar's.

**Space and units.**

- +z is the north pole and +x is (0°, 0°).
- SI throughout. Mesh geometry is on the unit sphere; `Operators` carries the radius, and
  areas are multiplied by `radius²` where square metres are needed.

## 4. How a run flows

### 4.1 Commands and the path each takes

| Command                       | What runs                     | Through                    |
| ----------------------------- | ----------------------------- | -------------------------- |
| `fields`, `world`, `params`   | Nothing: they list and print  | `fms-sim`, `settable`      |
| `dump`, `animate`, `probe`    | The world's scheduler         | `World::step`, `run_steps` |
| `patterns`                    | A rendering self-test         | The CLI's renderer         |
| `basins`, `drainage`          | No model: terrain only        | `fms-ocean`, `fms-hydro`   |
| `williamson`                  | Shallow-water test cases      | `ShallowWater`             |
| `baroclinic`, `held-suarez`   | The dry core                  | `LayeredSemiImplicit`      |
| `run`                         | The climate model             | The same, with physics     |
| `radiation-check`, `observed` | No model: checks against data | `radiation`, `downscale`   |

Everything below is `fms-climate run`, in
[crates/cli/src/climate.rs](crates/cli/src/climate.rs) (`run`).

### 4.2 `run`, start to finish

```text
 world file + options                      defaults + options + --params/--set
         │                                                 │
         ▼                                                 ▼
   WorldSettings                                     PhysicsParams
         │ build                                           │
         ▼                                                 ▼
       World ─────────────▶ LayeredModel ◀─with_forcing─ ColumnPhysics
 (grids, map, fields,       (the dry core)               (radiation, moisture,
  terrain, sea)                   │                       surface tiles)
         │                        │                            │ owns
         │                        ▼                            ▼
         │               LayeredSemiImplicit                 Ocean
         │               (a restart file loads       (slab, currents, sea ice)
         │                over it, if given)
         │                        │
         │                        ▼
         │            integrate: step → check → sample
         │                   │                  │
         │                   ▼                  ▼
         │           final-year means       RunNormals
         │           zonal means, budgets   (monthly normals)
         │                   │                  │ once every month holds a year
         │                   │                  ▼
         └───────────────────┼─▶ TerrainClimate → Drainage → Discharge → Lakes
                             │                  │
                             ▼                  ▼
                 maps, CSV tables and summary.txt in output/climate/
```

1. **Options become settings.** Earth's defaults, then the world file, then each option
   given, merge into a `WorldSettings` (`fms_sim::world_file`).
2. **Thread pool.** `pool::configure` sizes rayon's pool before anything uses it.
3. **World.**
   - `WorldSettings::new_world` builds both meshes, the `TwoLevelMap`, the registry and
     the scheduler.
   - `apply_terrain` reads the heightmap (`fms-worldgen`), turns it, places the sea, and
     derives each climate cell's land fraction, mean height, height spread and slope.
4. **Parameters.** `PhysicsParams::default()`, then the dedicated options, then `--params`
   and `--set` through `fms_atmos::settable`.
5. **Model.** `layered_run::build_model` makes a `LayeredModel` from `Operators` (the
   climate mesh and the radius), gravity, the gas, `Levels` and the smoothed surface
   geopotential, and picks `dt`. `PhysicsParams::with_step` then derives the intervals.
6. **Start state.** `initial_state`: a single column's radiative–convective equilibrium,
   at rest, in hydrostatic balance with the terrain.
7. **Physics.**
   - `ColumnPhysics::with_land` takes the land fraction (`with_land_and_ice` with a
     bedrock), and `with_relief` the sub-grid terrain.
   - It builds and owns the `Ocean`.
   - `model.with_forcing(Box::new(physics))` attaches it to the dynamics.
8. **Stepper.** `LayeredSemiImplicit::new` takes the model and the state, and takes the
   first step at once. With `--restart`, the saved arrays are loaded over this fresh
   state.
9. **Loop.** `layered_run::integrate` ([4.3](#43-one-time-step)).
10. **Products.** Final-year means and budgets; then, from the normals, the terrain-grid
    climate and the hydrology ([4.4](#44-after-the-loop)).

### 4.3 One time step

Inside `LayeredSemiImplicit::step`
([crates/atmos/src/layered_si.rs](crates/atmos/src/layered_si.rs)):

1. **Tendencies**, computed side by side:
   - physics: `Forcing::add_tendency`. On a physics step it runs the moist physics
     (convection, condensation, clouds). On every step it turns the held radiation,
     surface fluxes and moist rates into heating, moistening and drag;
   - dynamics: `LayeredModel`'s adiabatic tendency (advection, potential-vorticity flux,
     pressure gradient);
   - hyperdiffusion.
   - Physics and diffusion are lagged a time level.
2. **Budgets**: the energy and water each tendency adds.
3. **The implicit solve**: one Helmholtz problem per vertical mode, by conjugate gradient;
   back-substitution gives the new winds, surface pressure and Θ.
4. **Humidity**: flux-corrected transport with the step's own mass fluxes.
5. **Filter**: the RAW time filter; negative humidity is refilled from the column.
6. **`Forcing::advance`**, in this order:
   - the ocean's surface heat, sea ice and wind stress, and `Ocean::transport` when due;
   - land: snow, soil heat and water, runoff; the planet's budgets and per-cell totals;
   - the end of a spin-up year (an ocean jump), if due;
   - on a radiation step, the sea ice rearranged;
   - on a physics step, the surface fluxes for the coming interval (skins solved);
   - on a radiation step, radiation.

Around each step, `integrate`
([crates/cli/src/layered_run.rs](crates/cli/src/layered_run.rs)):

- keeps a copy of the last good state;
- calls `si.check()` (`fms_atmos::safety`). A non-finite value, a Courant violation or an
  out-of-bounds pressure or θ stops the run and writes a dump under `blowup/`;
- calls `on_step`: the inversion watch and the optional bottom-layer budget;
- four times a solar day calls `on_sample`: one sample into the monthly normals, the
  monthly zonal sums, and in the final year the annual sums, eddy statistics and heating
  by process;
- captures GIF frames when due.

What runs how often:

- **Every step:** dynamics, humidity transport, drag, the ocean's surface heat, sea ice,
  land, budgets.
- **Every `m` steps** (1800 s by default): moist physics and surface fluxes, held in
  between.
- **Radiation:** every whole number of steps, the most within 3 h and an eighth of the
  solar day.
- **Ocean transport:** with radiation. **Gyres:** re-solved every 5 days in `run`.
- **`dt`:** from a design maximum wind (120 m/s) at Courant 0.6, rounded to divide the
  solar day, with at least 24 steps a day.

### 4.4 After the loop

Always: the final year's zonal means, circulation measures, global means, the energy and
water budgets, and the annual-mean maps.

Once the normals hold every month (`MonthlyNormals::is_complete`):

1. **`TerrainClimate::new(world, normals, height, settings)`** puts each month on the
   terrain grid with `fms_climatology::downscale`: temperature with a lapse-rate
   correction, precipitation by a conserving spread, soil wetness and snow per unit of
   land. Then `koppen::classify` and `biome::classify` per land cell.
2. **`fms_sim::drainage::build_on`** routes the terrain: `fms_hydro::Drainage` over
   `fms_routing::Routing`, the sea as the outlets.
3. **`fms_sim::discharge::build`** spreads the normals' runoff over the land terrain cells
   and accumulates it down the network, month by month.
4. **`fms_sim::lakes::build`** (unless `--no-lakes`) fills the hollows:
   `fms_hydro::Lakes` balances runoff against open water's evaporation less
   precipitation.
5. **The CLI writes** the maps and tables (`climate_products`, `rivers`, `lakes`).

None of this feeds back on the run.

### 4.5 Spin-up and run length

- A default run is 12 years with ocean currents and 9 without.
- The ocean is **jumped** ahead at the ends of set years (`OceanSpinUp`): a jump repeats
  that year's change for more years. Five true-time years follow the last jump.
- The last year is averaged. The normals keep each month's last `--normal-years` years
  (5).

### 4.6 Restart files

- **State only, never settings.** A restarted run builds the world, model, physics and
  ocean from its own command line, then loads arrays over the fresh state.
- **One call saves everything.** `LayeredSemiImplicit::save_restart` writes `dynamics.*`,
  then calls `Forcing::save_restart`: `physics.*`, and the ocean's `ocean.*` and `ice.*`.
  The CLI adds `run.settings` (a fingerprint) and the normals under `climatology.*`.
- **Exact or warm.** Each loader returns the adaptations it made. An empty list is an
  exact continuation, bit for bit. Anything else is a warm start, and reported.
- **Refused:** a file from another grid, other σ levels, a moist/dry mismatch, a
  different land fraction.

## 5. Crate by crate

Each entry gives the role, the API a new developer meets first, and what to know before
changing it.

### `fms-math` (`crates/math`)

- **Role:** transcendental functions from the pure-Rust `libm`, identical on every
  platform.
- **API:** `sin`, `cos`, `sin_cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `exp`,
  `exp_m1`, `ln`, `ln_1p`, `log10`, `pow`, `hypot`, `cbrt`, `tanh`.
- **Rule:** simulation code never calls `f64::sin` and its kin; `clippy.toml` forbids
  them. `sqrt`, `abs`, `powi`, `floor`, `min` and `max` stay std, being exactly
  specified.

### `fms-grid` (`crates/grid`)

- **Role:** geometry and discrete operators. No physics.
- **`SphereMesh`**
  - `centroidal(frequency, LloydOptions)` builds an optimized mesh.
  - Connectivity: `cell_neighbors`, `cell_edges`, `cell_vertices`, `edges`,
    `vertex_edges`.
  - `fingerprint()` identifies a grid; restart files check it.
- **`MeshGeometry::new(&mesh)`**: areas, edge lengths, normals, tangents and the TRiSK
  weights. `reconstruct_vectors` (Perot) turns edge normal components into cell-centre
  vectors.
- **`Operators::new(&mesh, &geometry, radius)`**: `gradient`, `divergence`, `curl`,
  `tangential`, `pv_flux`, `kinetic_energy` and the averaging operators, each with an
  `_at` form for one element.
- **`TwoLevelMap::new(coarse, fine, fine_areas)`**
  - `parents`, `children`, `interpolation` (three cells and their weights).
  - Fine to coarse: `restrict_mean`, `restrict_sum`, `restrict_variance`.
  - Coarse to fine: `prolong`.
- **`CellLocator`**: a point's cell (`locate`), or its triangle with weights
  (`locate_triangle`).
- **`LatitudeBands`**: zonal means. **`coords`**: `from_lat_lon`, `to_lat_lon`.
- **`operators::{for_each_mut, splits}`** decide whether a loop goes to the thread pool.
  Step code uses them, not a bare `par_iter`.
- **To know:** ids are `u32` (`CellId`, `EdgeId`, `VertexId`), and cells are in
  Hilbert-curve order.

### `fms-fields` (`crates/fields`)

- **Role:** the registry of named, typed arrays, one value per cell, edge or vertex of one
  grid.
- **`FieldRegistry`**
  - `new(GridSizes)`.
  - `register(spec, fill)` and `register_with(spec, values)` return a typed `FieldId<T>`.
  - `id::<T>(name)` and `key(name)` find a field by name.
  - `read(id)` and `write(id)` return guards that deref to slices.
  - `read_column(key)` reads a field of any type, for maps and listings.
- **`FieldSpec::new(name, units, Location)`**, then struct-update syntax for
  `description`, `valid_range`, `color_scale`, `buffering`, `persistent`, `quantity`.
- **`Location`**: `TERRAIN_CELLS`, `CLIMATE_CELLS`, `CLIMATE_EDGES`, `CLIMATE_VERTICES`.
- **`FieldId<T>`** is the typed handle; **`FieldKey`** the untyped one.
- **To know:**
  - Names are `namespace.field` in snake_case; anything else is rejected.
  - A conflicting access panics. It means a caller under-declared what it touches.
  - A double-buffered field has `read_back`, `write_back` and `swap`.

### `fms-sched` (`crates/sched`)

- **Role:** runs systems at their rates, in parallel where they do not conflict, and
  keeps the calendar.
- **`System`** (trait): `describe() -> SystemDesc` and `run(&mut self, &StepContext)`.
- **`SystemDesc`**: a name, an `Access`, a `Rate` and `Tiers`.
  - `Access::new().read(id).write(id)`.
  - `Rate::{Every(n), Daily, Monthly, Yearly, OnDemand}`.
- **`Scheduler`**: `new(calendar)`, `add(system)`, `step(&fields) -> StepReport`,
  `run_steps`, `plan()` (the stages), `profile()` (time per system).
- **`StepContext`**: checked `read` and `write`, `date()`, `dt()`, `interval_seconds()`.
- **`Calendar::new(day_seconds, steps_per_day, days_per_year)`**, and `Date`.
- **Guarantee:** the result equals running the systems one after another in the order
  they were added, on any thread count.

### `fms-restart` (`crates/restart`)

- **Role:** a run's state as uniquely named `f64` arrays, saved and loaded bit for bit.
- **`Restart`**: `new(grid_fingerprint, step)`, `put(name, values)`, `get(name, len)`,
  `get_array::<N>(name)`, `contains(name)`, `save(path)`, `load(path)`.
- **`count`** and **`flag`** read an integer or a boolean stored as `f64`.
- **To know:** no dependencies; a hand-written little-endian format with the magic
  `FMSRSTRT`; a save writes a temporary file and renames it.

### `fms-planet` (`crates/planet`)

- **Role:** what the user sets about a planet, and what follows from it.
- **`PlanetParams`**: plain data, with `earth()`.
- **`Planet::new(params) -> (Planet, Vec<Adjustment>)`** validates and clamps; the
  adjustments say what it changed.
- **`Planet`** (it is `Copy`): `rotation_rate`, `coriolis`, `solar_day`, `year_seconds`,
  `mean_flux`, `sun_direction(t)`, `sunlight(t)`, `insolation(p, t)`,
  `daily_mean_insolation(lat, t)`, `season(t, hemisphere)`.
- **`Orbit`** (Kepler's equation), `Season`, `Hemisphere`.

### `fms-worldgen` (`crates/worldgen`)

- **Role:** terrain onto the terrain grid, and what the climate grid needs of it.
- **`heightmap::load(path, &LoadOptions)`**: a GeoTIFF or a greyscale PNG into a `Raster`.
  Blocks of pixels are reduced on the way by `Reduce::{Mean, Min}`.
- **Resampling**
  - `resample(&raster, &mesh)`: each cell's area-weighted mean.
  - `resample_low`: each cell's lowest pixel, for the rivers' routing height.
  - `resample_turned`, `resample_low_turned`: the same on a turned terrain.
- **`SeaMask::new(elevation, mesh, cell_areas)`**: which cells are sea.
  `place_sea_level` finds the level for an ocean fraction.
- **`TerrainStats::compute(elevation, sea, slope, map)`**: per climate cell, the land
  fraction, the mean and spread of height, and the mean slope.
- **`Continent`**: the idealized terrain. **`Turn::new(lat, lon)`**: the rigid rotation
  that puts a point at the north pole.

### `fms-ocean` (`crates/ocean`)

- **Role:** a mixed layer over a deep layer in every cell with ocean; heat moved by Ekman
  transport, eddies, gyres, diffusion and convective adjustment; thermodynamic sea ice.
- **`Ocean::new(params, &ops, land_fraction, surface, rotation)`**.
- **`OceanParams`**
  - Optional parts: `ekman`, `eddies`, `gyres`, `ice` (each an `Option`).
  - Presets: `default()`, `still()` (no currents), `slab(depth)` (the old motionless
    slab, kept for pinned tests).
- **Driving it** (the caller is `ColumnPhysics`): `add_surface_heat(dt, flux)`,
  `set_wind_stress(stress)`, `step_ice(dt, forcing)`, `rearrange_ice()`, `transport(dt)`.
- **Reading it:** `mixed_temperature()`, `deep_temperature()`, `ice_fraction(i)`,
  `ice_thickness(i)`, `ice_albedo(i, ..)`, and the heat each transport has moved.
- **Spin-up:** `snapshot()` and `jump(from, periods, limit, layers)`.
- **Prescribed sea:** `set_mixed_temperature`, `prescribe_ice`.
- **`Basins`** (the gyres' domains and the landmasses) and **`Gyres`** (the Stommel
  solve).
- **`save_restart`**, **`load_restart`**.

### `fms-atmos` (`crates/atmos`)

The largest crate. Its modules fall into four groups.

**The dynamical core**

| Module                           | Holds                                             |
| -------------------------------- | ------------------------------------------------- |
| `layered`                        | `LayeredModel`, `LayeredState`, `Gas`             |
| `layered_si`                     | `LayeredSemiImplicit`, the stepper every run uses |
| `levels`                         | `Levels`: the σ layers and their vertical modes   |
| `helmholtz`                      | The conjugate-gradient solver                     |
| `transport`                      | Flux-corrected transport of humidity              |
| `diffusion`, `dissipation`       | Hyperdiffusion; lost kinetic energy back as heat  |
| `safety`                         | Blow-up detection                                 |
| `shallow_water`, `semi_implicit` | The one-layer model the core was built from       |
| `williamson`, `baroclinic`       | Test cases                                        |

**The forcing**

| Module                                   | Holds                                         |
| ---------------------------------------- | --------------------------------------------- |
| `forcing`                                | The `Forcing` trait                           |
| `column_physics`                         | `ColumnPhysics`, `PhysicsParams`, the surface |
| `radiation`, `moisture`, `surface_layer` | Column functions the physics calls            |
| `prescribed_sea`                         | A sea held at a file's values                 |
| `held_suarez`                            | The benchmark's idealized forcing             |
| `column_cases`                           | BOMEX and DYCOMS in a single column           |

**Diagnostics:** `climatology` (`ZonalClimatology`), `circulation` (cells, jets, the rain
belt), `eddies`, `imprint` (patterns locked to the grid), `timing`.

**Parameters by name:** `settable`.

The API to know:

- **`LayeredModel::new(ops, gravity, gas, levels, coriolis, surface_geopotential)`**, then
  the builders `with_hyperdiffusion`, `with_dissipative_heating`,
  `with_humidity_profile`, `with_forcing`.
- **`LayeredSemiImplicit`**
  - `stable_dt(model, max_wind, courant)`, `new(model, state, dt, options, ..)`.
  - `step()`, `check()`, `state()`, `model()`, `steps()`.
  - `energy_budget()`, `water_budget()`.
  - `save_restart()`, `load_restart()`.
- **`Forcing`** (trait): the seam between dynamics and physics.
  - `add_tendency(state, out)`: once a step.
  - `advance(state, dt)`: after every step.
  - `budget()`, `cell_fields()`, `layer_heating()`: what the outputs read.
  - `save_restart()`, `load_restart()`.
  - Two implementations: `ColumnPhysics` and `HeldSuarez`.
- **`ColumnPhysics`**: `new`, `with_land`, `with_land_and_ice`; then `with_relief`,
  `with_temperature_2m`, `with_prescribed_surface`, `with_prescribed_sea`.
- **`PhysicsParams`**: `default()` is Earth-like. It nests `radiation`, `moisture`,
  `land`, `ocean`, `orography`, `surface_layer` and `spin_up`. `with_step(dt, solar_day)`
  sets the intervals.
- **`settable`**: `apply`, `set`, `get`, `list_text`. Every constant has a dotted name
  such as `moisture.clouds.albedo`.
- **Re-exports:** `fms-ocean`'s parameter types, and `Restart` and `RestartError`.

To know before changing it:

- A physical process belongs in `ColumnPhysics` or a column function it calls, never in
  the dynamics.
- A new field of a parameter struct must be listed in the `settable!` macro, and a new
  field of a stateful struct classed in its `save_restart`. Both destructure with no
  `..`, so the build fails until it is done.
- A new mechanism sits behind a parameter that defaults to the old behaviour, bit for bit
  ([CLAUDE.md](CLAUDE.md), "Changing the model's physics").
- `radiation`, `moisture` and `surface_layer` are pure functions of one column. They are
  the easiest place to test physics alone.

### `fms-routing` (`crates/routing`)

- **Role:** where each land cell's water goes, the depressions it meets, and what flows
  through every cell. Serial and deterministic.
- **`Routing::new(mesh, heights, outlet)`**
  - Public fields: `receiver`, `level` (the filled surface), `pits`, `order`, `rank`,
    `parent`.
  - `downstream(cell)`, `accumulate(source)`, `mouths()`, `roots()`, `flooded(pit, ..)`.
- **`Hollows::new(mesh, routing, heights)`**: the pits' hollows as a forest.
- **`Hollows::fill(routing, heights, areas, supply, loss) -> Fill`**: the standing water
  for a steady supply and loss, as `Pool`s.
- **`NONE`** (`CellId::MAX`) marks "no cell".

### `fms-hydro` (`crates/hydro`)

- **Role:** a world's drainage network, the discharge a climate's runoff makes down it,
  and the lakes it keeps.
- **`Drainage::new(mesh, elevation, sea, cell_areas)`**: `routing`, `area`, `mouth`,
  `basins`; `accumulate(source)`.
- **`Discharge::new(drainage, map, land, fine_areas, coarse_runoff)`**: `runoff` and
  `flow` as `[month][cell]`, `annual_runoff`, `annual_flow`, `stranded`.
- **`Lakes::new(mesh, drainage, heights, areas, discharge, open)`**: `kind`, `drawn`,
  `exit`, `lake_end`; with `LakeKind`, `End`, `ClimateBasin`, `LakeMonths`.
- **Functions:** `spread_over_land`, `river_mouths`, `lake_river_mouths`.
- **Re-exports:** `Routing`, `Pit`, `Lake`, `NONE`.

### `fms-climatology` (`crates/climatology`)

- **Role:** climate statistics and what is read off them. Pure functions over slices and
  twelve-month arrays.
- **`monthly::MonthlyNormals`**: `new(fields, cells, window_years)`, `add(sample)`,
  `close_month(m)`, `is_complete()`, `normal(field, month)`, `normals(field)`, `save()`,
  `load(..)`.
- **`downscale`**: `temperature(..)`, `spread(map, Spread, coarse, fine)` with
  `Spread::{Conserving, Interpolated, Parent}`, `land_tile(..)`.
- **`koppen`**: `classify(&temperature, &precipitation, half_start) -> Koppen`; the 30
  classes and their five `Group`s.
- **`biome`**: `classify(&Climate, &BiomeParams) -> Biome`; `moisture`,
  `growing_months`; the 12 biomes.

### `fms-sim` (`crates/sim`)

- **Role:** the `World`, the text file that describes one, and the adapters that turn a
  run's normals into products on the terrain grid.
- **`World::new(WorldConfig)`**, with public fields:
  - `planet`;
  - `terrain` and `climate`, each a `Grid { mesh, geometry, locator }`;
  - `two_level`, `fields`, `scheduler`;
  - `core`: handles to the built-in fields (`core.terrain.land_fraction` and so on).
- **Terrain on a world:** `set_heights`, `load_heightmap_turned`,
  `set_idealized_continent_turned`, `terrain_lows`, `land_ice`, `surface_geopotential`,
  `sea()`.
- **`world_file`**
  - `WorldSettings`: `terrain`, `north_pole`, `sea_level`, `planet`, `bedrock`.
  - `read`, `parse`, `to_text`, `build(GridOptions)`.
  - `PLANET_KEYS`: one table drives the parser, the printer and the CLI's options.
- **`normals::RunNormals`**: `new`, `with_extra`, `resolve(fields)`,
  `sample(step, fields)`, `normals()`, `save`, `load`; with `NORMAL_FIELDS` and `TOTALS`.
- **`terrain_climate::TerrainClimate::new(world, normals, height, settings)`**.
- **`drainage`** and **`discharge`**: each has `build`, and `register` and `publish` for
  its fields.
- **`lakes`**: `build`, and a `publish` that writes the lakes' flow into
  `hydro.discharge`.
- **`Probe`**: fields at one point over time.
- **`Insolation`**, **`DailyInsolation`**: the only `System`s so far.
- **The pattern here:** `build` computes from a `World` and normals, `register` adds
  registry fields, `publish` writes them.

### `fms-climate` (`crates/cli`)

A binary with no library API. Its interface is the command line
([CLI.md](docs/climate/CLI.md)) and the files it writes.

| Group          | Modules                                                            |
| -------------- | ------------------------------------------------------------------ |
| Entry          | `main` (commands, world options, `dump`, `animate`, `probe`)       |
| The run        | `climate`, `layered_run`, `restart`, `overrides`, `prescribed_sea` |
| Run support    | `pool`, `timing`, `run_log`, `inversions`, `bottom_budget`         |
| Run outputs    | `climate_outputs`, `climate_products`, `circulation`, `imprint`    |
| Water outputs  | `drainage`, `rivers`, `lakes`, `ocean_transport`                   |
| Other commands | `williamson`, `baroclinic`, `held_suarez`, `basins`, `observed`    |
| Checks         | `radiation_check`, `patterns`                                      |
| Rendering      | `render`, `view`, `colormap`, `arrows`, `chart`, `font`            |

- `climate::run` is one long function. Read it top to bottom once; section
  [4.2](#42-run-start-to-finish) is its outline.
- `layered_run` is shared by `run`, `held-suarez` and `baroclinic`: `build_model`,
  `stepper`, `integrate` and the blow-up dump.
- Its integration tests (`crates/cli/tests`) run the built binary.

### `fms-viewer` (`crates/viewer`)

- Prints one line. It links `fms-sim` so that the dependency's direction is enforced from
  the start: the simulation crates never depend on the viewer.

## 6. Rules that cut across crates

- **Determinism**
  - Transcendentals come from `fms-math` only.
  - A sum adds in a fixed order, whatever computed its terms (`helmholtz::dot`,
    `sum_of`).
  - A step allocates nothing.
  - CI runs two golden tests on three platforms.
- **State against settings.** A restart file holds what changes as the model runs, never
  what it is built from.
- **Diagnostics never feed back.** The normals, the 2 m air temperature and open water's
  evaporation are read from a run and cannot change it. The 2 m temperature's switch is
  tested to leave a run the same, bit for bit.
- **Field names** are `namespace.field`. The namespaces in use: `geo`, `planet`,
  `terrain`, `dyn`, `atm`, `rad`, `land`, `ocean`, `climate`, `hydro`.
- **Lints:** `unsafe_code` is denied, `missing_docs` warns, clippy's `all` is on, and CI
  builds with `-D warnings`. So a library crate's public items carry doc comments.
- **Build profile:** dev builds at `opt-level = 1`, with `fms-grid`, `fms-atmos` and all
  dependencies at 3, because tests run simulations of many days.
- **Toolchain:** Rust 1.99.1 (`rust-toolchain.toml`), edition 2024.

## 7. Tests and tooling

| Alias        | Runs                                         |
| ------------ | -------------------------------------------- |
| `cargo t1`   | Unit tests (`--lib --bins`)                  |
| `cargo m3`   | Every test but `fms-atmos`'s own             |
| `cargo t2`   | The whole suite                              |
| `cargo t3`   | The slow tier: `#[ignore]`d tests, release   |
| `cargo gaps` | Tests of known gaps, expected to fail        |

- **Which tier a commit needs**, and the rules for long runs on the machine:
  [CLAUDE.md](CLAUDE.md).
- **Kinds of test:**
  - known answers (Williamson's cases, Held–Suarez, BOMEX, DYCOMS, built bowls for
    lakes);
  - invariants (conservation, swapped hemispheres, any thread count);
  - pinned results on small synthetic worlds;
  - restarts that continue bit for bit.
- **Earth comparisons** are reported by the scripts, never asserted.
- **CI**, on pushes to `dev`: fmt, clippy, docs, and the two determinism tests on three
  platforms. The suite itself runs locally.

Outside `crates/`:

| Path               | Holds                                                        |
| ------------------ | ------------------------------------------------------------ |
| `docs/climate/`    | Plan, roadmap, design, observations, faults, CLI reference   |
| `worlds/`          | World files: Earth, the turned Earth, a larger planet        |
| `reference/earth/` | Committed tables made from observations; parameter sets      |
| `scripts/`         | Python and shell: fetch data, build references, score runs   |
| `data/`            | Raw data, fetched by script (not in git)                     |
| `output/`          | Everything a run writes (not in git)                         |

## 8. Where to go next

**Where a change goes**

| To change                         | Look in                                          |
| --------------------------------- | ------------------------------------------------ |
| A process in the column           | `fms-atmos`: `column_physics` and its helpers    |
| The dynamics or the time stepping | `fms-atmos`: `layered`, `layered_si`             |
| Ocean heat transport, sea ice     | `fms-ocean`                                      |
| Terrain import, the sea mask      | `fms-worldgen`, `fms-sim` (`terrain`)            |
| Classes, biomes, downscaling      | `fms-climatology`, `fms-sim` (`terrain_climate`) |
| Rivers, lakes, basins             | `fms-routing`, `fms-hydro`, `fms-sim`            |
| A world-file key                  | `fms-sim` (`world_file`, `PLANET_KEYS`)          |
| A map, a table or an option       | `fms-climate` (`crates/cli`)                     |

**A reading order**

1. [docs/climate/PLAN.md](docs/climate/PLAN.md): what is being built, and why.
2. Section 4 of this brief, with `climate::run` open beside it.
3. `layered_run::integrate`: the loop.
4. [crates/atmos/src/forcing.rs](crates/atmos/src/forcing.rs): the `Forcing` trait, 170
   lines.
5. The module docs of `layered_si` (the scheme) and of `column_physics` (the physics and
   its time stepping).
6. `fms-grid`'s `operators`: the discrete operators everything stands on.
7. [DESIGN.md](docs/climate/DESIGN.md)'s section for the subsystem you will touch, then
   [OBSERVATIONS-2.md](docs/climate/OBSERVATIONS-2.md) and
   [FAULTS.md](docs/climate/FAULTS.md) for its known limits.
8. [CLAUDE.md](CLAUDE.md), before the first commit.
