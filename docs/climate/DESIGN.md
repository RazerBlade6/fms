# Design

How each built subsystem works today. Unbuilt subsystems are in
[PLAN.md](PLAN.md), and known limits (O-n) are in
[OBSERVATIONS.md](OBSERVATIONS.md) (M3's, from O-90, in
[OBSERVATIONS-2.md](OBSERVATIONS-2.md)). Numbers are defaults; the code is the
authority.

## Fields and scheduler (`fms-fields`, `fms-sched`)

- A **field** is a typed array with one value per cell, edge or vertex of one
  grid level. Names are `namespace.field` in snake_case, and the registry rejects
  anything else. Metadata: units, valid range, colour hint, buffering, whether
  it's saved, and the quantity (`Scalar`, or `NormalComponent` for an edge field
  holding a vector's component along each edge normal).
- Fields are registered up front. Each has a lock, but a conflicting access
  **panics**: it means a system under-declared its read/write set. Systems reach
  fields only through a context that checks every access.
- A **system** declares its reads, writes and a rate (a multiple of `dt`, or an
  event). The **scheduler** places each due system in the earliest stage after
  every earlier-added system it conflicts with, and runs each stage in parallel.
  The plan doesn't depend on thread count.
- Time is an integer step count. Day, month and year derive from it; fractional
  years alternate like leap years. Each system gets `interval_seconds`, the
  simulated time since it last ran.

Only insolation runs through the scheduler so far. The climate run steps
`LayeredSemiImplicit` directly.

## Grids (`fms-grid`)

- Both levels are subdivided icosahedra optimized into an SCVT by **multilevel
  Lloyd**: a coarse mesh (frequency ≤ 32) is fully optimized, then refined by
  small prime factors and re-optimized. Cells = 10·f² + 2.
- Cells are struct-of-arrays, with CSR neighbours, ordered along a Hilbert curve.
- **Operators** are TRiSK on a C-grid: normal velocities at edges, scalars at
  cells, vorticity at vertices. Vector fields are displayed through Perot's
  cell-centre reconstruction.
- **Fine → coarse**: each fine cell belongs wholly to the coarse cell containing
  its centre, found by a greedy Delaunay walk and precomputed. Intensive fields
  take area-weighted means; extensive ones sum.
  - **Ties.** Both grids are subdivided icosahedra, so some fine centres lie exactly
    between coarse centres. Coarse centres within 1e-9 rad of the nearest are tied, and
    the tie goes by their positions: the smaller |z|, then the larger x·y, the larger |x|
    and the larger (p × c)·ẑ, each to 1e-9.
  - These keys are unchanged under the mirror through the equator and the half turn about
    the axis, so a mirrored or turned world gets mirrored or turned parents.
  - One case has no such answer: a fine centre on the equator tied between a coarse cell
    and that cell's own mirror image. It goes to the lower index (O-109).
- **Coarse → fine**: barycentric interpolation on the coarse Delaunay triangle. Climate on
  the terrain grid reads each terrain cell's parent and these three cells (see
  [Climate on the terrain grid](#climate-on-the-terrain-grid-fms-climatology-fms-sim)).

## Planet (`fms-planet`)

- Orbit from Kepler's equation; insolation from latitude, declination and hour
  angle, instantaneous and daily mean. Stellar flux is `1361 W/m² · L / a²`.
- `t = 0` is the northern vernal equinox, at midnight at longitude 0. +z is the
  north pole, +x is (0°, 0°). Rotation is prograde:
  `1/T_sid = 1/T_sol + 1/T_orbit`.
- Seasons change at the true equinoxes and solstices, so they differ in length
  on an eccentric orbit.

## Terrain (`fms-worldgen`, `fms-sim`)

- Heightmaps resample onto the fine grid as area-weighted means. Each climate cell gets
  the mean and spread of surface height, the mean slope and the land fraction.
- The drainage's lows read the file again with blocks reduced by their minimum
  (`Reduce::Min`) and take each cell's lowest pixel (`resample_low`, turned as the
  terrain is); see Drainage.
- The world's sea level `L` is subtracted from the terrain's heights, so
  `terrain.elevation` is the height above sea level. It applies to a heightmap, the
  idealized continent and the blank ocean alike. The default 0 subtracts nothing.
- `L` is given, or placed for an ocean fraction: the sea's share of the sphere is the
  area of the terrain cells the sea mask calls sea over the sphere's.
- Placing is a bisection over the gaps between the cells' distinct heights, `L` midway in
  a gap so that no cell is exactly at sea level. Each candidate is judged by the sea mask
  itself; the nearer of the two candidates around the target is taken. A flat terrain
  gives no sea or all sea.
- A terrain cell is sea if it is at or below zero and its connected body of such cells is
  the world ocean (the largest) or covers at least 0.005% of the sphere (about 25,500 km²
  on Earth); smaller bodies below sea level are land. The Caspian and Black Sea stay
  water; the Qattara Depression and the Dead Sea are land (O-11).
- The terrain turns by a rigid rotation along the meridian of the `north-pole` point
  (`worldgen/turn.rs`). A latitude of 90 builds no rotation, so an unturned world is
  unchanged bit for bit.
- A heightmap is not re-gridded: the terrain cells' centres and corners are taken into the
  terrain's frame and the same area-weighted resampling runs there, so it stays an exact
  mean with every pixel in one cell. The continent is evaluated at the turned centres.
- The sea level is applied after the turn; the two are independent.
- Surface height is `max(elevation, 0)`. The atmosphere sees it after ten conservative
  diffusion passes (O-30).
- A heightmap world may have a **bedrock**, a second raster of the relief under its land
  ice (`World::land_ice`, `LandIce`). It says where the land ice starts; the surface stays
  the heightmap's.
  - It is read with the heightmap's reader, options and mean reduction, and resampled onto
    the terrain grid with the terrain's turn. The two rasters may differ in size.
  - The world's sea level is subtracted from it as from the heights.
  - A terrain cell is ice where it is land and its surface stands more than 1 m
    (`ICE_MIN_THICKNESS`) above its bedrock.
  - A climate cell starts as an ice sheet where it has land and at least half
    (`ICE_MIN_SHARE`) of its land's area is ice, by the mapping the land fraction uses.
  - The result is a mask over the terrain cells and one over the climate cells.

## World files (`fms-sim`)

- A world is its terrain (a blank ocean, the idealized continent or a heightmap with
  its PNG range) and its planet settings. `world_file.rs` holds the description.
- The grid (frequencies, steps per day) is not part of a world: one world runs on any
  grid.
- One key table drives the parser, the printer and the option check. Each planet key
  names its option without `--`, its field of the planet, its unit scale and its range.
- The command-line options set their values through the same table, so a file and an
  option mean the same.
- Values are validated by `Planet::new`, which clamps them. Messages name the key and its
  unit.
- A value prints as the shortest decimal that reads back to the same bits. A printed
  world reads back to the same planet exactly.
- The sea's two keys, `sea-level` and `ocean-fraction`, are not planet keys: a file holds
  one of them. A placed level keeps its target in the planet's ocean fraction; a given
  level leaves it at Earth's.
- `north-pole` is a `LAT,LON` pair, not a planet key; the option replaces the file's key,
  and a replaced terrain keeps it.
- `bedrock` is a path, a heightmap terrain's only. `--bedrock` replaces the file's key;
  `--heightmap` or `--continent` drops it. It is an error with the continent or a blank
  ocean.
- A relative heightmap or bedrock path is relative to the file; the printer writes both
  absolute, and the bedrock only when set.
- Parse errors carry `FILE:LINE`.

## Dynamical core (`fms-atmos`)

**Vertical.** σ layers (`σ = p/p_s`, top at p = 0) at any interfaces, up to 16.
The climate uses σ 0.125/0.25/0.4/0.6/0.85: six layers, thin at the top (O-62), the
bottom still ~1.4 km thick.
Differencing follows Arakawa & Suarez (1983), which conserves total energy
exactly in space and keeps an isentropic atmosphere at rest over mountains.

**Prognostics.** Surface pressure and mass-weighted θ and specific humidity at
cells; normal wind at edges, per layer.

**Time stepping.** Semi-implicit leapfrog with the RAW filter (ν 0.05, α 0.53).
Gravity-wave terms, linearized about an isothermal 300 K reference (or warmer if the start
is), are treated implicitly. They split by vertical mode into one Helmholtz problem per
layer, solved by Jacobi-preconditioned conjugate gradient to a relative residual of 1e-6
in the CLI's runs (`--solver-tolerance`; the library's default is 1e-8), the operator
applied from a per-cell stencil (a diagonal and one coupling per edge, shared by its two
cells, so the matrix is exactly symmetric). The step comes from a design maximum wind (120
m/s in the climate run) at Courant 0.6, rounded to divide the planet's solar day, with at
least 24 steps a day. Forcing and diffusion are lagged a step.

**Dissipation.** ∇⁴ hyperdiffusion on winds and θ at the strongest strength the
step allows with a 2× margin (`τ` about 5 h at 20k cells). Kinetic energy that
diffusion, drag or mixing removes returns as heat.

**Humidity transport.** Flux-corrected transport (Zalesak 1979) per layer, using
the step's own mass fluxes. Water is conserved to round-off; the filter's trace
of negative humidity is refilled from the column.

**Safety.** `safety::check` stops a run at the first non-finite value, Courant
violation or out-of-bounds pressure or θ, and writes a diagnostic dump.

**Threads.** Each phase of a step is one parallel region whose tasks are the layers
(or the vertical modes), each running its whole chain of operators; the column
physics is one region per call over small groups of columns. A loop over one layer
goes to the pool only from 8,192 elements (in pieces of 1,024), and below that runs
where it is. Sums add in a fixed order, whatever computed their terms, so results
are identical to the last bit on any number of threads. A step allocates nothing.

## Column physics (`column_physics`)

The physics runs on its own step: every m dynamics steps, m = round(`physics_interval` /
dt) (1800 s by default; `--physics-interval`), at least 1 and at most the radiation's
number of steps. Radiation runs every whole number of steps, the most within 3 h and an
eighth of the solar day, rounded down to a multiple of m so that it always falls on a
physics step; it uses sunlight averaged over the coming interval and the latest moist
physics' clouds. On a physics step the moist physics (convection, condensation, clouds)
and the surface fluxes run, the land and ice skin temperatures being solved over
m steps. In between, their rates are held: the moist rates are stored per unit area
(the surface pressure of the physics step times the rate), so energy and water budgets
close whatever the surface pressure does meanwhile. The dynamics, the humidity transport,
the drag on the winds, the ocean and the budgets run every step. With m = 1 (2,562
cells, where dt is 2057 s) nothing is held; m is 2 at 10,242 cells and 3 at 20,252.
The atmosphere and tiles share the same stored fluxes and precipitation, so
energy and water budgets close by construction, up to the time-stepping residual.

**Exner functions** are Π(σ p_s) = σ^κ Π(p_s): one `pow` a column, with σ^κ memoized
per κ in `Levels`. The surface layer's mean height and the boundary layer top's profile
factor use the layers' fixed mean levels, with no `pow` or `ln` a column. On held steps
the Exner functions are those of the physics step scaled by (p_s / p_s at the physics
step)^κ. **Saturation vapour pressure** in the physics comes from a Hermite table
(`SaturationTable`, in `radiation`), within 3e-9 of the formula; diagnostics and set-up
use the formula.

`SingleColumn` is a fixed-humidity radiative–convective column for checking the
radiation against Earth's global mean. `column_cases` runs BOMEX and DYCOMS in
milliseconds.

## Radiation (`radiation`)

**Longwave.** Two-stream through the layers over a black surface, in grey
intervals (each band's Planck fraction from a Hermite table in x = c₂ν/T, 0 to 32 in
steps of 1/16 and the formula beyond, within 2e-9 of it; x rather than T because the
CO₂ band's edges move with each column's band width):
- CO₂: an opaque band at 667 cm⁻¹ whose width grows with the log of the
  pressure-broadened amount (band-wing model, `l` = 16.2872 cm⁻¹; width 179.459).
- Window, 800–1200 cm⁻¹: self-broadened water continuum.
- Water band cores and edges: a four-term k-distribution each, on the
  pressure-weighted water column.

Each layer's emission is linear in optical depth between its edges. An interface
takes the temperature of the layer below along the lapse rate. The top layer sees the
profile of the layer below it continued upward, no colder than its own temperature
(`radiation.capped_top_profile`).

**Shortwave.** Two bands through the adding method, at `μ` = 0.5: the visible (ozone at
the top) and the near-infrared (35% of sunlight; water, with transmissivity `exp(−a√u)` on
the cumulative slant path, taken as the pressure-weighted water path the longwave uses,
`radiation.shortwave_pressure_path`, with a = 0.1383). Rayleigh scattering is one
non-absorbing sheet of 7.726% at σ = ½. Clouds and the surface reflect band by band.

**The single column's constants.** The model's defaults are fitted on the six default
layers, and on other layer counts the longwave gives a different answer (O-81). So the
two-layer single column (`SingleColumn::earth`: the `rcm` example, the single-column tests
and every run's cold start, which begins from that column's equilibrium) keeps the values
the model had before M2.16 for every parameter the tuning changed
(`keep_single_column_constants`), beside its own cloud albedo of 0.27.

**Tiles.** Radiation sees one surface per cell (mean albedo per band, mean σT⁴)
and splits absorbed sunlight by `1 − α` per band and emission by `T⁴`.

## Moisture and clouds (`moisture`)

Within a layer, relative humidity has the Manabe–Wetherald shape scaled to hold
the layer's mean humidity.

- **Convection** (Betts–Miller, 2 h): a surface-air parcel is lifted along the
  pseudo-adiabat (finding its condensation level inside the step that crosses it,
  `moisture.exact_condensation_level`) to give a reference
  profile. If a layer above the lowest is
  colder than its reference, every layer from the highest such one down relaxes
  towards it. Deep convection rains and heats by exactly the latent heat. Shallow
  convection redistributes heat among the cloud layers and moves water only from
  layers above their reference humidity to those below.
- **Large-scale condensation** (4 h) above layer humidity thresholds of 0.89,
  0.73 and 0.82 at σ-centres ¼, ¾ and 0.925, interpolated between (on the six layers 0.89,
  0.89, 0.866, 0.81, 0.738 and 0.82). Falling rain
  re-evaporates in proportion to each layer's dryness.
- **Rain or snow** by surface air temperature, a ramp over 271.15–275.15 K.
- **Clouds**: two sheets at σ 0.3 and 0.9, each from the relative humidity of the
  layer it lies in (on six layers the high sheet is in the third layer, σ 0.25 to 0.4,
  and the low sheet in the bottom one). Cover ramps linearly (0.6525–0.85 high,
  0.3485–1.0 low); deep convection adds anvils to the high sheet,
  `0.04702 √(mm/day)` up to 0.6. Low
  cloud thins in air below 3 g/kg, in proportion down to 0.15 of its cover
  ("freeze-dry", Vavrus & Waliser 2008). Albedo 0.5369 and 0.2783; longwave
  emissivity 1 and 1.
- **Stratosphere.** The skin temperature of the column's outgoing longwave, which bounds
  the top layer's convective reference from below, is scaled by 0.926
  (`moisture.stratosphere_factor`; fitted for a top layer above σ 0.125).

## Boundary layer (`surface_layer`)

The bottom layer is well mixed. The 10 m wind follows a log profile below it.
Stress, sensible heat and evaporation use bulk formulas at 10 m with neutral
coefficients from the roughness lengths, Charnock roughness over open water, Louis
stability in unstable air and `1/(1 + 10 Ri)` in stable air. The speed in the exchange
adds, in quadrature, the resolved wind, a gust `β w*` and a calm-air wind for the
variability the model does not resolve (`surface_layer.calm`, 4.0 m/s over open water;
`surface_layer.calm_over_land`, 1.3 m/s over land, ice sheets and sea ice, the surfaces
of a fixed roughness). The surface's virtual temperature in the Richardson number takes
the humidity the surface can supply (`surface_layer.wetness_in_buoyancy`), and the surface
air is the bottom layer's mean temperature brought down to the surface along a lapse
rate of 0.0065 K/m (`surface_layer.air_lapse_rate`). The surface air's humidity in the
exchange is the bottom layer's relative humidity taken at the surface air's temperature
and pressure, not the layer's mean humidity, because a layer 150 hPa thick is drier in the
mean than the air at its bottom (`surface_layer.air_humidity_profile`). The land's vapour
can take a further resistance in series with the exchange's (`vapour_conductance`; see
surface tiles and land).

The layer above is entrained at `w_e = A w*³/(h Δb)` (A = 0.2), exchanging dry
static energy, water and momentum. Where surface air saturates below the top and
stays buoyant, shallow cumulus carry water and momentum up with a mass flux of
`0.03 ρ w*`.

**Bound on the layer's top.** The dynamics carry potential temperature across an
interface at the mean of the two layers' values. Across the bottom layer's top the
value is kept within 4% of the potential temperature of the layer the air leaves (the
bottom layer when it rises, the layer above when it sinks):
`θ_face = θ_U + (θ̂ − θ_U)` limited to `±top_excess θ_U`
(`SurfaceLayerParams::top_excess`; `--boundary-top-excess`, `inf` for no bound). With
`surface_layer.top_profile` (the default) what crosses the top carries the value at that
interface of the layer it leaves, from its in-layer profile, the shares of the bound come
from those profiles, and `top_excess` matters only as `inf`. The
dynamical core is unchanged. The column physics returns the difference every step, from
the lagged state, as heat `c_p P_L W (θ_face − θ̂) / g` into the bottom layer and out of
the layer above (`W` the dynamics' mass flux across the interface, `P_L` the bottom
layer's Exner function), so energy is conserved. Where the bound does not bind (a jump
under about 20 to 24 K, all of the tropics) the heat is zero. See O-58.

**The 2 m air temperature** (`screen_temperature`, `screen_share`). A diagnostic for the
maps: nothing in the physics reads it. A tile's is

`T_2m = T_skin + G (T_air − T_skin) − (g/c_p) 2 m`

- **`T_air`** is the surface air the bulk formulas see, already at the surface's height.
  The last term brings it from the surface to 2 m along the dry adiabat.
- **`G`** is the share of the difference between the surface and the 10 m air that lies
  below 2 m, from Geleyn (1988), eq. 14 in stable air (`b_H ≥ b_NH`) and eq. 20 in
  unstable air, with `r = 2/10`.
- **`b_NH = κ √C_DN / C_HN`**, from the neutral coefficients, is `ln(10/z₀ₕ)`: the heat's
  own roughness length (a tenth of the momentum's over a fixed roughness, following the
  wind over open water) in place of Geleyn's single one and his `b_N`.
- **`b_H = κ √C_D / C_H`** is taken from the coefficients with stability, the ones the
  tile's fluxes used (`Exchange::heat_profile`).
- **Limits.** In neutral air `G` is the log profile over `z₀ₕ`. It is 1 at 10 m, falls to
  0 at the surface and tends to `r = 2/10` in the most stable air, and with no heat
  exchange (`b_H` infinite) it is `r`.
- **Tests.**
  - `G` has Geleyn's values and limits, to 1e-12 at three exchanges and 1e-6 against
    their numbers.
  - In neutral air, over open water and each fixed roughness, at winds of 1 to 15 m/s,
    the temperature is the log profile's, to 1e-9 K.
  - Stable air keeps the 2 m air nearer the skin than the neutral profile does and
    unstable air nearer the air.

## Surface tiles and land (`column_physics`)

Each cell has ocean, sea-ice and land tiles, weighted by land fraction and ice
cover, each with its own temperature, albedo, roughness and fluxes.

- **Land energy.** A skin with no heat capacity over a 1 m soil store, conductance
  7 W/m²/K, albedo 0.24, roughness 0.1 m. Each step a bracketed secant solve
  balances the skin implicitly with the soil. The soil takes exactly the net flux
  the atmosphere was given.
- **Longwave lag.** Land emits at its current skin temperature; the difference
  from the last radiation call heats the bottom layer. On a radiation step the
  skin is solved just before the new sunlight arrives.
- **Soil water.** A 150 mm Manabe bucket, evaporating freely above 75% full.
  Overflow runs off and leaves the planet's water until rivers (M3).
- **Surface resistance.** `land.surface_resistance` (s/m, 0 or more, default 0 for none)
  is a resistance `r` in series with the air's conductance `g` for the vapour leaving
  the land: `g / (1 + r g)` while the surface evaporates, the air's alone under dew.
  - It acts on the snow-free share of the land, `r × (1 − snow cover)`, so land under
    full snow and ice sheets take none.
  - It acts on the land tile's evaporation and on the latent loss in the skin's solve.
    The ocean tile, the sea-ice tile, open water at land and the 2 m air temperature
    take none.
  - At 0 every result is bit for bit what it is without the mechanism.
- **Dry brightening.** `land.dry_brightening` (0 or more, default 0 for none) and
  `land.dry_wetness` (above 0, default 0.4) set the albedo of snow-free land to
  `land.albedo + land.dry_brightening × max(0, 1 − w̄ / land.dry_wetness)`, with `w̄` the
  land's year's mean wetness. `land.albedo` is the albedo of land at or above
  `land.dry_wetness`.
  - `w̄` is kept per cell with land: an exponential running mean, with an e-folding time of
    one year of the planet, of the wetness the land's evaporation uses (soil water with any
    snow, over the critical water, at most 1). A step of `Δt` closes `−expm1(−Δt / year)`
    of the gap. It follows the land's water on every step once that is final, and starts as
    the wetness of the starting soil and snow.
  - Snow cover blends from this albedo to the snow's as before. An ice sheet's surface is
    unchanged.
  - At 0 every result is bit for bit what it is without the mechanism: no mean is kept,
    saved or published, and the restart's settings fingerprint is unchanged.
  - With it on, the restart carries `physics.wetness_year`; a file without it starts the
    mean from the loaded soil's wetness and says so.
  - The field `land.wetness_year` is published (a cell without land shows its start).
  - The anchored values are 0.207 and 0.40 (`scripts/anchor_land_albedo.py`,
    `reference/earth/land_albedo_wetness.csv`): a ramp fitted to CERES's clear-sky surface
    albedo of the snow-free months against the year's mean wetness of this bucket, run
    outside the model on ERA5's rain and temperature with Priestley and Taylor's potential
    evaporation.
- **Snow.** A pack per land tile, brightening land to 0.65 at 10 kg/m². A skin
  reaching freezing stays there and its surplus melts the pack into the bucket.
  Evaporation takes snow first. The pack counts as a heat deficit, `−L_f × snow`.
- **Ice sheets.** Land fully snow-covered for a whole year becomes a sheet (albedo
  0.82, roughness 1 mm), and reverts when cover is lost. A sheet starts under
  1000 kg/m² of snow (O-39).
  - Without a bedrock, land starting below 267 K starts as a sheet.
  - With one, exactly the land cells of the world's ice mask start as sheets
    (`ColumnPhysics::with_land_and_ice`), before the first radiation, moisture and
    surface-flux calls. The start temperature is not consulted. With infinite
    `ice_sheet_years` there are no sheets.
  - A run continued from a restart takes the file's snow and cover, so the mask has no
    effect there.
- **Sub-grid hills.** Upslope wind rains out a share of its moisture (Smith 1979,
  `P = ε ρ q w`), with `ε` reaching 0.5 at 500 m of height spread and only above
  50% bottom-layer humidity. The spread also adds a drag (a simplified Lott &
  Miller) whose energy heats the boundary layer.

**Open water at land** (`open_water`). What open water would evaporate at each cell with
land. A diagnostic, for lakes: nothing in the model reads it.

- **Balance.** Open water with no heat store and no conduction. Its absorbed power is
  the sunlight the ocean tile's albedo lets in plus the downward longwave. That equals
  black-body emission plus the turbulent loss: sensible heat with the ocean tile's
  exchange, and latent heat at wetness 1 with the latent heat of vaporisation. It takes no
  surface resistance.
- **Solve.** The skin's secant iteration (`solve_skin_within`) from the surface air's
  temperature, to the skin's tolerance (1 mK), in at most 50 passes. It has no state, so
  it is solved on every surface-flux pass, with or without a step length for the skins.
- **Rate.** The evaporation at the solved temperature (kg m⁻² s⁻¹), per unit area of open
  water and not scaled by the land fraction; 0 where a cell has no land. It is held with
  the surface fluxes, and each step adds the held rate times the step to a total since
  the run's start.
- **No freezing.** Water's albedo and one saturation curve hold at every temperature.
  The rate is negative where dew forms.
- **State.** `physics.open_water_rate` (the held rate) and `physics.open_water_cells` (the
  total), `n` each; a file without them loads with zeros. The total is the cell field
  `land.open_water_evaporation_total` (kg m⁻²), which feeds the monthly normal
  `land.open_water_evaporation`.
- **Tests.**
  - The balance closes to under 0.5 W/m² over a grid of air temperatures, humidities,
    winds and absorbed powers, and water in balance with saturated air stays at the air's
    temperature.
  - It agrees with Penman's (1948) combination to the linearisations when Penman's
    exchange is the one at the water's temperature. The gap is bounded by
    `k s α ΔT² + 0.1 W/m²` (`k = ρ L C_E U`, `s = dq*/dT` and `α = L/(R_v T²)` at the
    air's temperature, `ΔT` the water's excess over the air), the linearisations' leading
    term with a factor of two or more to spare plus the skin tolerance's flux.
  - With Penman's exchange at the air's temperature the two differ by the stability of
    the air; the test prints that gap and does not assert it.

**2 m air temperature** (`with_temperature_2m`). A diagnostic for the maps, off by
default in `ColumnPhysics`, which `run` turns on unless
`--climate-temperature surface-air`: the run, its fields and its restart files are as
without it, bit for bit.

- **Tiles.** On every surface-flux step each present tile (open water, sea ice, land)
  takes `screen_temperature` from its skin, the surface air and the exchange its fluxes
  used.
- **Two values a cell.** The tiles' mean, blended as the fluxes are (the sea's open water
  and ice by the ice cover, then the sea and the land by the land fraction), and the land
  tile's, which is the cell's mean where the cell has no land. They are held between
  surface-flux steps and published as `atm.temperature_2m` and `land.temperature_2m`
  (K), only with the switch.
- **State.** `physics.temperature_2m` and `physics.land_temperature_2m` (`n` each), only
  with the switch. A file without them loads with the surface air's temperature until the
  next surface-flux step; so does a run before its first one.
- **Tests.**
  - The cell's mean and the land's follow the blend: land only, sea only, ice, mixed
    cells, and a tile without area is not read.
  - Both values lie between the skin and the air, and swap with the hemispheres.
  - With and without the switch, the run's fields and model arrays are bit for bit the
    same, and the fields gain only those two.
  - A run resumes bit for bit from a held step through a restart file; a file without
    the arrays loads with the surface air's temperature; one thread and four agree.

## Ocean (`fms-ocean`)

`fms-climate run --fixed-sea-temperature` does without it on an all-ocean world:
`ColumnPhysics::with_prescribed_surface()` holds the sea temperatures at the
Aqua-Planet Experiment's CONTROL profile (27 °C at the equator, 0 °C poleward of
60°, a function of latitude alone), with no currents, sea ice or jumps. The sea is
an infinite reservoir whose uptake the budget counts as stored heat.

`--prescribed-sea FILE` holds the sea temperature and ice cover of any world at a
file's values (`PrescribedSea`, `ColumnPhysics::with_prescribed_sea`). The file is
a regular grid in equal slices of the year, slice `s` centred at
`(s + ½)/N` of it from the vernal equinox; each climate cell takes the area mean
of the points inside it, and values are interpolated linearly in time, cyclically,
between slice centres. The ocean tile's temperature and the ice cover
are set to them and the ice is a fixed thickness (`--prescribed-ice-thickness`).
The ice keeps the model's own surface temperature and snow, and land runs as in a
coupled run. There are no currents, transport or jumps, and the sea is a reservoir:
the budget's surface term is the land's uptake plus the prescribed sea's, which is
the heat the held values absorb.

A 50 m mixed layer over a 150 m deep layer in each cell with ocean; it knows
nothing about the atmosphere. Heat moves by:
- Ekman transport: the wind stress on open
  water drives a mass flux in the mixed layer across each edge between ocean
  cells. With `w = exp(−f²/ε²)` and `ε` = 10⁻⁵ s⁻¹ it is the Ekman transport
  `(1 − w)/f · (−k×τ)`, a frictional flow `(w/ε) τ`, and near the equator a
  northward Sverdrup transport `w B (k·∇×τ)`, where `B = β/(β² + (ε/R)²)` is
  `1/β` on Earth and vanishes on a planet that doesn't rotate. The curl is
  taken at vertices whose three cells all have ocean. The deep layer carries
  the same mass back, and each cell's divergence wells up from below or sinks.
  Temperatures are carried upstream, in sub-steps that keep them within their
  range, and heat is conserved to round-off. `--no-ocean-sverdrup` gives
  `M = (ετ − f k×τ)/(ε² + f²)` instead;
- eddy transport, after Gent & McWilliams:
  a second mass flux in the mixed layer, `−ρ κ s` with `κ` = 2000 m²/s, where
  `s` is the slope of the isotherms: the gradient of the two layers' mean
  temperature over their difference across 500 m, floored at 0.25 K. The slope
  is limited to 0.002. It is returned and advected together with the Ekman
  flux, upstream of their sum;
- horizontal diffusion in both layers at 2000 m²/s, as fluxes across edges, each
  opened by the smaller of its cells' ocean fractions;
- gyres, below: the wind-driven flow round each basin, in both layers;
- convective adjustment when the mixed layer is colder than the deep layer.

The diffusivity and `κ` are Earth's. On another planet both are multiplied by
Earth's rotation rate over the planet's, at most 4.

The deep layer starts at the mixed layer's temperature.
`OceanParams::still()` is the ocean without currents (`--no-ocean-ekman
--no-ocean-eddies --no-ocean-gyres`), whose deep layer starts no warmer than 4 °C.
`OceanParams::slab(10.0)` is the old motionless 10 m slab, kept for pinned
tests.

The ocean's transport (currents, horizontal diffusion, convective adjustment) runs every
whole number of steps, not every step, under the mean of the wind stress since the last
transport. By default the interval is the radiation's (on Earth at 2,562 cells, every 5
steps, 2.86 h). The sea's surface heat exchange and the sea ice are still stepped every
step.

The climate run writes the northward heat transport of each of these (Ekman,
eddies, gyres, diffusion) across each latitude, in PW, from every step of the final
year. It also maps the gyre streamfunction and the heating each gyre gives
(`ocean.gyre_streamfunction`, `ocean.gyre_heating`, `ocean.gyre_mixed_heating`,
`ocean.gyre_heat_gained`).

**Basins**, for the gyres: a cell is wet if at least half ocean, a vertex
is coast if any of its three cells isn't wet, and a basin is a connected set of
the other vertices, kept if it has at least 12. An aquaplanet is one basin with
no coast.

**Gyres** (`fms-ocean/gyres`). A steady Stommel balance for the mass-transport
streamfunction Ψ (kg/s) on the vertices, `r∇²Ψ + β ∂Ψ/∂x = curl τ`. Island rule: each
landmass's Ψ is one unknown constant, and its equation is the sum of its vertices'
equations (friction and β fluxes round it balance the wind's circulation round it). The
largest landmass is the reference, Ψ = 0; basins too small to keep join the landmass they
border; everything connected is one linear system, so the Southern Ocean has a circumpolar
current. An ocean with no land (aquaplanet) has no gyre. The β term is in flux form (the
flux across a dual edge is the difference of f between its two cells) and taken upwind,
which keeps the western boundary current about one vertex spacing wide and adds a
numerical friction of about βΔx/2. Friction r = 2e-6 s⁻¹. β follows the signed rotation,
so a retrograde planet's boundary currents are on eastern coasts. The flow across an edge
is the difference of Ψ between its two vertices, so it is exactly non-divergent and zero
at coasts. The matrix and its ILU(0) factors are built once; each solve is BiCGSTAB,
warm-started. In the climate run the solver sees a 30-day running mean of the wind stress
and re-solves every five days (`--ocean-gyre-interval`; the library's default is one day).
The flow is spread at one velocity over 700 m, so the mixed and deep layers carry 50/700
and 150/700 of it in the same direction. It is advected upstream together with Ekman and
eddies, each layer upstream of its own net flux. The gyre adds no vertical exchange:
Ekman's flux returns in the deep layer and sums to zero over depth, so the two don't count
the same water twice.

## Sea ice (`fms-ocean/ice`)

Thermodynamic, after Codron (2012) and the authors' code. Each cell has one
fraction, mean thickness and surface temperature, with a linear profile down to
the freezing point (271.35 K) at the base.

- **Heat** changes every step; **area and thickness** change only at radiation
  calls, so stored sunlight stays balanced.
- **Ocean to ice**: `0.0057 ρ c u* (T − T_f)`, with `u*` from the wind stress
  over open water.
- **Basal growth** thickens ice to 1.5 m, then spreads it, more as it nears the
  10 m limit. **Melting** thins it to 1.5 m, then shares between thinning and
  area loss down to 0.15 m. Open water below freezing forms ice 0.15–1 m thick.
- **Snow** above 15 kg/m² is its own layer, solved with the interface temperature;
  below that the two temperatures are one. Wind blows a share (0.4 × open
  fraction) into the water. Surface melt takes snow, then ice, then warms the
  ocean. Snow below the waterline floods into ice.
- **Albedo** per band rises with thickness from the water's towards 0.57 visible
  and 0.31 near-infrared over a 0.3 m scale, blending to snow's 0.80 with cover.
  The snow's 0.80 meets CERES's clear-sky albedo over snow-covered Arctic sea ice
  in the first sunlit months (O-83).

## Circulation diagnostics (`circulation`)

- **Streamfunction**: the climatology samples the northward mass flux across
  each latitude-band boundary per layer, in kg/s. The boundary is the edges
  between cells whose centres lie either side; the flux is the model's own edge
  mass flux (δσ × mean surface pressure × normal wind × edge length / g), so
  the column total closes at the surface. Summed from the top down it is the
  mass streamfunction at each layer interface; positive is northward aloft.
  The surface row is the closure residual.
- **Cells**: read at the interface nearest σ = 0.5 (0.4 on the default layers). Each run
  of one sign is a cell, with edges at the zero crossings (linear interpolation). Runs
  under 3% of the largest value are dropped, and same-sign neighbours joined. A
  hemisphere's Hadley cell is its strongest thermally direct cell; its poleward edge is
  the Hadley-cell edge.
- **Trades' edge**: moving poleward in the lowest layer's zonal-mean wind,
  where the easterlies first turn westerly.
- **Jets**: maxima of the zonal-mean westerlies at least 2 m/s and 15% of the
  strongest westerly above their surroundings, refined by a parabola.
- **Belts of westerlies**: the same in the lowest layer, with 1 m/s in place of
  2 m/s. Each belt lies under an eddy-driven jet.
- **Rain belt** (`run` only): the centroid Σ φ P cos φ / Σ P cos φ of
  zonal-mean rain over the latitude bands whose centre is within 20° of the
  equator. It is computed for each month from that month's zonal-mean rain. The
  annual mean is the centroid of the mean of the final 12 months' profiles; the
  swing is the furthest-north monthly value minus the furthest-south.
- **Seasonal range** (`run` only): over the run's last 12 completed months, for
  each latitude band whose centre is within 60° of the equator, the warmest month's
  zonal-mean surface temperature minus the coldest's. The largest of these and its
  latitude are reported; not measured if fewer than 12 months completed.
- `circulation.csv` carries the same values as the summary.

**Run diagnostics** (`climate_outputs`, `eddies`, `column_physics/diagnostics`). They
are read from the state and never fed back. Sea-level pressure reduces the surface
pressure from the terrain's height `z` along a 6.5 K/km lapse rate from the surface
air temperature `T`: `p_s (1 + Γz/T)^(g/(RΓ))`. The 10 m wind is the 10 m speed
(without gusts) along the bottom layer's wind at the last physics step, taken as
the direction opposite the surface stress, whose every tile's stress lies along it.
Each layer's heating (K/day, as the next tendency would add it) is split into
shortwave and longwave (radiation); convection and condensation (the moist physics,
the condensation being large-scale condensation less re-evaporation, with the
sub-grid hills' rain and the snow's freezing); the boundary layer (sensible heat,
entrainment, and the land's and ice's emission beyond the last radiation call's);
dissipation (the kinetic energy the drag and mixing remove); and `top_bound`, the
heat of the bound across the bottom layer's top. Clear-sky radiation is reported
beside them, not in the total. The eddy fluxes sample the layers at cell centres
(Perot's reconstruction), four a day over the final year, and split each flux of `u`
with `v`, of `v` with `T` and `q` into the zonal-mean flow, the stationary eddies and
the transient eddies about each cell's time mean; the eddy kinetic energy is the
transient part. The Held–Suarez benchmark samples after its spin-up.

## Grid-imprint check (`imprint`)

- **Purpose**: under zonally symmetric forcing with no terrain the time mean
  should depend on latitude only. What is left is weather noise or a pattern
  fixed to the grid.
- **Fields**: surface pressure, lowest-layer temperature, upper-layer eastward
  wind and lowest-layer northward wind. Winds are Perot reconstructions at cell
  centres.
- **Halves**: samples after spin-up go alternately, in blocks (default 50
  days), to half A and half B.
- **Residual**: each half's time mean minus its local zonal mean. That is the
  constant term of an area-weighted least-squares quadratic in latitude over the
  cells within w = 2.5 mean grid spacings (spacing = √(4π / cells)), with
  weights Aⱼ(1 − |φⱼ − φᵢ|/w). If the fit is singular it falls back to a line,
  then the mean.
- **Grid symmetry**: the 12 pentagons sit at latitude 0° (longitudes ±58.28°,
  ±121.72°), ±31.72° (longitudes 0°, 180°) and ±58.28° (longitudes ±90°). The
  mesh maps onto itself under a half-turn about the axis and a mirror in the
  equator (cell centres to 3e-8 rad). A pattern fixed to the grid is even under
  both. The residual splits into four parts, even or odd under each (the
  northward wind changes sign under the mirror).
- **Measures**: `persistent` is the square root of the area-weighted mean of the
  product of the halves' residuals. `noise` is the rms of half their difference.
  The cross-half covariance of each symmetry part is kept; they sum to the
  covariance. `locked` = √max(C₊₊ − (C₊₋ + C₋₊ + C₋₋)/3, 0): weather the halves
  happen to share spreads over all four parts, a grid-fixed pattern sits in the
  first. `transient` is the mean standard deviation in time. `pentagon` and
  `ring` are the same shared amplitude over the 12 pentagons, and over them and
  their neighbours. Signed cross power of zonal wavenumbers 1–12 is taken in 15°
  belts.
- **Caveats**: a strong shared pattern without the symmetry lowers `locked`.
  The reconstruction's own error at the pentagons (O-1) shows in the wind fields
  as marks on the pentagons' neighbours.
- **In `run`**: on request (`--imprint-block`) the same check runs over the
  run, with precipitation, evaporation and surface temperature as extra fields.
  With land the residuals hold the land's pattern as well as the grid's. With a
  prescribed sea the surface temperature's `locked` value is only the zonal fit's
  residual of the prescribed profile.

## Restart files (`fms-restart`)

A restart holds state only, never settings. It is a header (magic `FMSRSTRT`,
version, array count, grid fingerprint, step count) then uniquely named `f64`
arrays, little-endian, values kept bit for bit. Saving writes a temporary file
beside the target and renames it.

- **Grid fingerprint** is a hash of the mesh's cell centres and edge list; a
  file from another grid is refused.
- **One call saves everything.** The stepper saves the dynamics under `dynamics.` (both
  leapfrog time levels, the Helmholtz solver's first-guess potentials, the energy and
  water budgets, the solver totals, the time step, the step count), then its forcing's
  state. The column physics saves under `physics.` (its clock and counters, the radiation,
  physics and ocean-transport intervals, the surface pressure the moist physics last ran
  at, budget totals, land temperatures, soil water, snow, with the dry brightening each
  cell's year's mean wetness (`physics.wetness_year`), each cell's runoff and its open
  water's evaporation since the run's start, each cell's precipitation, snowfall and
  evaporation since the run's start (`physics.precipitation_cells`,
  `physics.snowfall_cells`, `physics.evaporation_cells`), the last radiation call, surface
  fluxes and moist physics, and the ocean at the start of a year being measured for a
  jump), the ocean under `ocean.` (which components it has, both layers' temperatures, the
  wind stress and its running mean, the gyres' streamfunction, the latest mass fluxes, the
  transport totals and diagnostics) and the sea ice under `ice.`. A climate run adds its
  monthly normals under `climatology.` ([Monthly normals](#monthly-normals-fms-climatology-fms-sim)).
- **What is saved**: everything that changes as the model runs or that its
  outputs read, never settings or what is built from them (reference state,
  options, geometry). Each save function names every field of its struct, so a
  new field does not compile until it is classed as state or not.
- **Refused**: another grid, other σ levels, a moist/dry mismatch, a different
  land fraction, a file with no physics state, and a file that is not a restart
  or is damaged. A load is all or nothing, and arrays a loader does not know
  are ignored.
- **Warm starts**: each loader returns the adaptations it made, and an empty
  list means an exact continuation. A changed time step loads both time levels
  as they are and re-bases the step count to the nearest count of the new step
  that keeps the model time. Changed radiation or ocean-transport intervals
  load the counters as they are. A file from before the physics' own step loads with the
  physics due at once. A changed ocean-jump schedule drops a year's
  measurement the new schedule does not want; a jump it wants is measured from
  the restart if that is at the year's start, and skipped otherwise. Ekman
  transport, eddy transport, the gyres or sea ice switched on start fresh
  (gyres from rest, no ice); switched off, they are dropped, with their mass
  fluxes left at zero, and dropping sea ice drops its ice and snow with their
  heat and water.
- **Resuming**: loaded into a stepper built with the same settings and the same
  build, the run continues bit for bit, on any thread count.
- **In the CLI**: `--save-restart` writes the state, with a fingerprint of the
  settings that shape the computation (`run.settings`), when the run reaches
  its last step. `--restart` builds the run from its own command line, loads
  the file over it and reports an exact continuation or a warm start, and what became of
  the monthly normals. `--years` counts from the restart; step, year and month numbers go
  on from the file's.

## Monthly normals (`fms-climatology`, `fms-sim`)

A run keeps rolling monthly normals on the climate grid: eight fields, and a ninth by
default. They are read from the run's samples and never fed back, so they cannot change
a run (O-96).

- **A ninth normal** (`RunNormals::with_extra`): `run` keeps `land.temperature_2m`
  (`TEMPERATURE_2M`), the land's 2 m air temperature, after the eight and sampled as they
  are, unless `--climate-temperature surface-air`, which keeps eight. The library's
  `RunNormals::new` keeps eight.

- **Fields** (`NORMAL_FIELDS`): `atm.surface_air_temperature`, `atm.precipitation`,
  `atm.snowfall`, `atm.evaporation`, `land.soil_water`, `land.snow`, `land.runoff` and
  `land.open_water_evaporation`. The runoff is in mm/day per unit area of the whole climate
  cell; open water's is per unit area of open water, 0 where a cell has no land, negative
  where dew forms. The first, second, fifth and sixth are what the terrain-grid climate
  reads.
- **Sampling.** The run's sample loop (four samples a solar day, or as near as whole steps
  allow, and the run's last step) adds one sample of the normals to the month open. The
  normals sit outside the stepper: a run is the same with or without them, on any window.
- **Normals made from totals.** Five normals, the water's flows, are not sampled from
  instantaneous fields: rain falls and the soil bucket overflows in bursts, and open
  water's rate is held between surface-flux passes. The physics sums each over every step
  since the run's start (`TOTALS`), per unit area of the whole climate cell (kg m⁻²), in
  the pass that makes the water budget's terms, from the very rates its precipitated and
  evaporated terms use; it never reads them:
  - precipitation (rain and snow), as the cell field `atm.precipitation_total`;
  - snowfall, as `atm.snowfall_total`;
  - evaporation (the mean over the cell's tiles), as `atm.evaporation_total`;
  - runoff (overflow × land fraction), as `land.runoff_total`;
  - open water's evaporation, as `land.open_water_evaporation_total`.

  A sample's value is the mean rate since the sample before: (total − total at the last
  sample) / the seconds between, in mm/day. Every step's amount is counted. The
  temperature or temperatures, the soil water and the snow are states, sampled from the
  fields of their names.
- **Months.** A year is 12 equal months by steps, counted from the run's first step (the
  March equinox): month `m` ends at step `round(m × steps_per_year / 12)`. This is the rule
  of `monthly_zonal.csv`. A sample is added to the open month, then the month closes if the
  sample's step has reached its end. The months are the model's own, not the calendar's
  (O-94).
- **Means.** A month's mean is the plain mean of its samples: their sum in arrival order
  over their number. A normal is the plain mean of the year-means held, each year weighing
  the same, summed oldest first. Every sum has a fixed order, so a normal does not depend
  on the storage's layout or on where a run was split. A month closed with no samples
  records nothing.
- **Window.** `--normal-years N` (default 5, the true-time years a default run ends
  with): each month keeps its last `N` years' means, and the oldest drops out once `N` are
  held. A window that reaches back before the last ocean jump is warned of. Each month
  counts its own years. A normal exists once every month holds a year;
  `monthly_normals.csv` and the terrain-grid climate are written only then (O-93).
- **A partial month is not a year.** A window that starts empty in the middle of a month
  leaves that month out: its samples up to the month's end are dropped and its close
  records nothing. A start on a month's end, step 0 included, records its first month.

**Restart files.** `--save-restart` saves the normals beside the state; `--restart` loads
them into a run built with the same grid.

- **Arrays.** `climatology.meta` (format version 1, cells, window, number of fields, the
  open month's sample count, twelve year-counts); per field `climatology.<field>.open` (the
  open month's sums) and `climatology.<field>.years` (the year-means, month by month,
  oldest first, unused slots zero); `climatology.run_clock` (steps in the year, the step of
  the last sample taken, months closed, and 1 if the month in progress is left out, else
  0); five `before` arrays, `climatology.runoff_before`, `climatology.open_water_before`,
  `climatology.precipitation_before`, `climatology.snowfall_before` and
  `climatology.evaporation_before` (each total since the start at the clock's step, one
  value a cell).
- **Exact continuation only.** The normals are loaded only when the stepper loads with no
  adaptation. A warm start begins an empty window, as does a file with no normals (an older
  file). Where the window starts empty, each total at the clock's step is taken
  from the fields at the run's start, after any restart is loaded.
- **Bit for bit.** A run that saves and goes on gives the normals of one that never
  stopped, wherever it was split.
- **Where the save sits.** At the run's last step. If that step is a regular sample, the
  state is saved after its sample; otherwise before it, so the file holds what a run going
  on past that step would hold.
- **Loading an exact continuation.**
  - A file saved for another number of steps in the year, or lacking one of the eight fields
    gives an empty window, reported as adapted.
  - A file with another window keeps, for every month, the newest years that fit. Extra
    fields in the file are ignored.
  - The clock must square with the run's start: the same steps in the year, a step at or
    before the start by less than the shortest month, and the months closed those that end
    by it. A clock that does not, a clock without its normals (or the reverse), a file
    holding every field the run keeps without one or more of the five `before` arrays (but
    for the case below), another format version or cell count, and an array of the wrong
    length are refused. The window then starts empty.
  - A file holding every field the run keeps and `climatology.runoff_before` and
    `climatology.open_water_before`, but none of `climatology.precipitation_before`,
    `climatology.snowfall_before` and `climatology.evaporation_before`, held those three
    normals as samples: it gives an empty window, reported as adapted with a message that
    says so.
  - A clock of three values (an older file) leaves nothing out.
  - A file without a further field the run keeps (`land.temperature_2m`) gives an empty
    window, reported as adapted, as does a file lacking one of the eight. A file with one
    the run does not keep restores the run's, reported as adapted too.

**`monthly_normals.csv`**: `month,cell,years,<the eight fields>`, then
`land.temperature_2m` (K), the ninth normal, unless `--climate-temperature surface-air`.
`month` is 1 to 12 from the March equinox, `cell` a climate cell, `years` the years held
of that month; each field's normal has 7 significant digits. Rows run by month, then
cell.

## Climate on the terrain grid (`fms-climatology`, `fms-sim`)

Once the normals hold every month, `fms-climate run` puts them on the terrain grid, month
by month, and reads off Köppen–Geiger classes and biomes. Every month and every quantity
is computed per terrain cell, so nothing depends on the thread count. What it adds over
the climate grid is in O-97, and the grid's cost in O-101.

**Downscaling** (`downscale`, `terrain_climate`). Each terrain cell has a parent climate
cell (the one holding its centre) and three climate cells around it with barycentric
weights.

- **Land** is where the world's sea mask says so (`terrain.sea` is 0), a dry depression
  below sea level included.
- **Temperature**: `T_f = Σ_k w_k (T_k + Γ (z_k − z_f))` over the three cells. `Γ` is the
  lapse rate (K/m, positive where colder higher), `z_k` the height cell `k`'s temperature
  belongs to (the terrain the atmosphere sees there, after `--terrain-smoothing` passes)
  and `z_f` the terrain cell's own height: its elevation on land, below sea level
  included, and 0 at sea. At `Γ = 0` this is plain interpolation bit for bit, and a
  field linear in height comes back exactly.
- **Which temperature** `T_k` is: `TerrainClimateSettings::temperature` names the normal
  the climate reads. `TerrainClimateSettings::new` names `atm.surface_air_temperature`;
  `run` sets `land.temperature_2m` by default, the land's 2 m air temperature (the
  climate cell's where it has no land), which the lapse correction then brings to the
  terrain cell's height as it does the surface air, and keeps the surface air with
  `--climate-temperature surface-air`. The Köppen classes, the biomes,
  `climate.temperature`, `land_climate.csv` and the summary's land temperature lines all
  follow it. The downscaling, the precipitation, soil water and snow are unchanged. With
  the 2 m normal as the surface air's, the climate is bit for bit that of the surface air.
- **The run's lapse rate** is one rate for every climate cell: `surface_layer.air_lapse_rate`
  (0.0065 K/m), the rate with which the model itself brings the bottom layer's air to the
  surface. Where that is 0 (the dry adiabat) it is `g / c_p`, the planet's gravity over the
  gas's heat capacity.
- **Precipitation** is spread by `Spread::Conserving`: interpolation, then one factor per
  climate cell on its children so that their area-weighted mean is the climate cell's
  value. It keeps each climate cell's mean and so the global total (a climate cell counts
  with its children's area, O-110), and a non-negative field stays so. Where a climate
  cell's value is negative, or its interpolated children's mean is not positive, every
  child takes the parent's value. Two other spreads, `Parent` (each child takes its
  parent's value) and `Interpolated`, are used by `fms-climate observed`.
- **Soil water and snow** are held per unit area of the whole climate cell. The land
  tile's rule reads them per unit area of land: the barycentric mean of the quantity over
  the barycentric mean of the land fraction. Where that mean is not positive, it is the
  parent's quantity over its land fraction, and 0 where the parent has no land. Soil
  wetness is soil water over the soil's capacity (`land.soil_water_capacity`), clamped to
  0..1. Both are 0 on sea cells.
- **Parent ties.** A terrain cell exactly between two climate cells takes its parent by
  the tie-break of [Grids](#grids-fms-grid).

**Köppen–Geiger classes** (`koppen`). The criteria are Peel et al.'s (2007), Table 1,
with precipitation in mm and temperature in °C. Land cells only; sea is 0.

- **Terms.** MAP the year's precipitation, MAT the mean of the twelve months; `Thot` and
  `Tcold` the warmest and coldest month; `Tmon10` the months above 10; `Pdry` the driest
  month. `Psdry`, `Pswet`, `Pwdry` and `Pwwet` are the driest and wettest month of summer
  and of winter. `Pth` is 2·MAT if 70% of MAP falls in winter, 2·MAT + 28 if 70% falls in
  summer, else 2·MAT + 14.
- **Order.** B first, then A, then E, then C and D.
  - B: MAP < 10·`Pth`. W if MAP < 5·`Pth`, else S. h if MAT ≥ 18, else k.
  - A: `Tcold` ≥ 18. f if `Pdry` ≥ 60; m if not f and `Pdry` ≥ 100 − MAP/25; else w.
  - C: `Thot` > 10 and 0 < `Tcold` < 18. D: `Thot` > 10 and `Tcold` ≤ 0.
  - C and D, second letter: s if `Psdry` < 40 and `Psdry` < `Pwwet`/3; w if `Pwdry` <
    `Pswet`/10; else f. Where both hold, w if summer's precipitation exceeds winter's,
    else s.
  - C and D, third letter: a if `Thot` ≥ 22; b if not a and `Tmon10` ≥ 4; d (D only) if
    neither and `Tcold` < −38; else c.
  - E: `Thot` < 10. T if `Thot` > 0, else F.
- **Halves.** Summer and winter are the warmer and the cooler of two fixed six-month
  halves. The run's months count from the March equinox, so its halves are months 0–5 and
  6–11. Summer is the half with the higher mean temperature; on an exact tie, the half
  that starts first.
- **Totals.** Monthly precipitation totals are taken over a twelfth of Earth's year
  (365.2422 / 12 days) on any planet, because the thresholds are in mm per Earth month
  (O-95). The model's months against calendar months: O-94.
- **Decisions where the paper is silent.** "70% of MAP" is at least 70%. A year with no
  precipitation takes the 2·MAT + 14 rule. `Thot` of exactly 10 is E. Negative
  precipitation counts as 0.

**Biomes** (`biome`). A biome is an output only, read off a year of monthly temperature,
soil wetness and snow. There are twelve: ice, tundra, boreal forest, temperate forest,
temperate grassland, Mediterranean, tropical rainforest, tropical seasonal forest,
savanna, xeric shrubland, hot desert and cold desert; sea is 0.

- **The rule, in order.**
  1. Ice: `Thot` ≤ 0, or snow of at least `snow_cover` lies in every month.
  2. Tundra: no growing month, or `Thot` ≤ `tree_line`. A growing month is at least
     `growing_temperature` warm with less snow than `snow_cover`.
  3. Hot desert or cold desert where the moisture index `M` < `desert`: hot where MAT ≥
     `hot`.
  4. Xeric shrubland where `M` < `shrubland`.
  5. By thermal zone. Tropical where `Tcold` ≥ `tropical`; boreal where fewer than
     `boreal_months` months are above `tree_line`; temperate otherwise.
     - Tropical: rainforest from `rainforest`, seasonal forest from `seasonal_forest`,
       else savanna.
     - Temperate: forest from `forest`, else Mediterranean with a dry summer, else
       grassland.
     - Boreal: forest from `forest`, else grassland.
- **Moisture index** `M`: the mean over the growing months of
  `min(1, soil wetness / free_evaporation)`, the share of the atmosphere's demand the soil
  can meet. It reads the soil's wetness alone, not `land.surface_resistance`. It is NaN
  where a land cell has no growing month.
- **Dry summer** is the Köppen class's second letter being `s` (Cs and Ds). The rule takes
  from Köppen only that flag and the thermal limits.
- **No half-years.** Rotating the twelve months leaves the biome and `M` unchanged,
  exactly.
- **Numbers.**
  - From Köppen (Peel et al. 2007, Table 1): `tree_line` 10 °C, `tropical` and `hot`
    18 °C, `boreal_months` 4.
  - From the model's land: `free_evaporation` 0.75 (`land.critical_wetness`) and
    `snow_cover` 10 kg/m² (`land.snow_covering`).
  - From Prentice et al. (1992), Table 1: `growing_temperature` 5 °C is the base of its
    degree-days; `desert` 0.18 and `shrubland` 0.33 are the least moisture of its warm and
    its cool grasses and shrubs; `forest` 0.65 that of its trees outside the tropics;
    `seasonal_forest` 0.80 that of its tropical evergreen trees; `rainforest` 0.95 the
    most its tropical raingreen trees bear.
  - The paper's moisture is the year's actual over equilibrium evaporation from its own
    soil bucket. The rule applies the same numbers to `M`, and leaves out the paper's
    degree-day sums and three of its limits (O-104).
  - A run passes the model's own `free_evaporation` and `snow_cover`.

**Fields, maps and tables** (`terrain_climate::register`, `climate_products`).

- **Fields**, on terrain cells and not saved: `climate.temperature` (K, annual mean at the
  terrain's height), `climate.precipitation` (mm/day, annual mean), `climate.koppen`
  (1 to 30, 0 on sea) and `climate.biome` (1 to 12, 0 on sea).
- **Maps**, written by default: `climate.temperature.png`, `climate.precipitation.png`,
  `climate.koppen.png` and `climate.biome.png`. The class maps colour each land cell by
  class and the sea pale blue. The Köppen legend has a row per group, A to E; the biome
  legend one swatch and name per biome.
- **`koppen.csv`**: `class,code,name,group,land_share,area_km2`, the thirty classes in
  index order.
- **`biomes.csv`**: `biome,key,name,land_share,area_km2`, the twelve biomes in index
  order.
- **`land_climate.csv`**: one row per land terrain cell:
  `cell,latitude_deg,longitude_deg,area_km2,height_m,temperature_k,precipitation_mm_day,
  warmest_month_k,coldest_month_k,koppen,moisture,biome`. The temperature and
  precipitation are annual means; the class is its code and the biome its key; `moisture`
  is empty where there is no growing month. Numbers have 7 significant digits and areas
  use the planet's radius.
- **Summary lines**: the terrain grid's cells and land share; the land's annual mean
  temperature the climate reads (the 2 m air by default, else the surface air) on the
  climate grid (weighted by land fraction) and on the terrain grid, and their difference;
  the global annual mean precipitation on each grid with its own areas and their ratio;
  the five Köppen groups' land shares and the five
  largest classes; the biomes' land shares; the moisture index's area-weighted mean and
  the share of land with a growing month. Where there is no land, or the normals do not
  hold every month, a line says so.
- **By default (`2m`)**: the land's temperature lines and the normals' line name
  `land.temperature_2m`, a line says that the climate reads it, and the final year's
  area-weighted 2 m temperature less the skin temperature follows over the land, the sea
  and the ice sheets (`ScreenGaps`, from each sample of the final year). With
  `surface-air` the lines name the surface air and none of this is added.
- **Test.** The climate of normals whose 2 m air is below freezing under a tropical surface
  air is polar when it reads the 2 m temperature, and is bit for bit the climate of
  normals whose surface air is that 2 m air. A run of the binary on the smallest world with
  a continent gives the same fields with `2m` and `surface-air`, a pinned terrain-grid
  climate for each reading, the `2m` run's files when no option is given, and resumes bit
  for bit across legs and thread counts.

## Flow routing (`fms-routing`)

`Routing::new(mesh, heights, outlet)` says where each land cell's water goes, which
depressions it meets and what flows through every cell. `fms-hydro` and `fms-geo` share
it. It knows a mesh, a height per cell and an outlet mask, and nothing of climate. It is
serial and deterministic.

**Inputs.**

- **Outlets** (the sea) are lower than every land cell by definition; their heights are
  never read. Land is every other cell, and its heights must be finite.
- **`-0.0`** is read as `0.0`. **No outlet**: the lowest cell (lowest index among
  equals) becomes the one outlet, recorded in `lone_outlet`.

**The flood.** Priority-Flood with flow directions (Barnes, Lehman & Mulla 2014,
Algorithm 4) with the total order of their §4.

- **Order**: a queue by (height, sequence number), the number rising at every push, so
  equal heights leave in the order they entered. The seeds are the outlets with a land
  neighbour, in increasing index, all before any land cell; other outlets are never
  visited.
- **A popped cell** closes each open land neighbour in the mesh's neighbour order,
  becomes its `parent` and pushes it at its own height. `rank` is the place in the pop
  order.
- **`level`** `= max(height, level[parent])`, `−∞` at outlets: the filled surface, the
  lowest level a cell must be raised to for its water to reach an outlet.

**Descent on the real heights.** Each land cell gets one `receiver`, by the first rule
that applies:

1. **Coast**: a cell with an outlet neighbour drains to its parent, the lowest-index
   outlet neighbour.
2. **Steepest lower neighbour**: height drop over arc length; exactly equal slopes go to
   the lower rank.

The cells left have no lower neighbour. A **plateau** is a connected set of land cells of
exactly one height; its **exits** are its cells that rules 1 and 2 gave a receiver.

3. **Plateau with an exit**: it drains across itself to its exits, by a breadth-first
   search inside it from the exits in increasing rank, neighbours in the mesh's order.
   Each cell drains to the cell that first reached it.
4. **Plateau with no exit** (a floor): it holds exactly one pit, its cell of lowest rank,
   with no receiver. The rest of the floor drains to it by the same search. A cell with
   no lower and no equal neighbour is a floor of one.

- **Why**: in a hollow the flood comes down onto a flat from the rim, so its parents
  would drain a shelf away from its lower edge.

**Pits.**

- **A pit's parent** is strictly higher. The **sill** is the first cell up the flood's
  parents from the pit whose parent is an outlet or strictly lower. Its height is the
  `spill_height`, its parent the `target`, and `path` runs from the pit to the sill,
  then the target.
- **`downstream`** is the receiver, or a pit's target; `None` at outlets. The links are
  acyclic and lead every land cell to an outlet.
- **What this buys**: drainage in a hollow follows the real terrain down to the pit, and
  the pit records where the hollow overflows. A basin can be left dry or filled without
  routing again. `pits` are in rank order; `pit_at` maps a cell to its pit.

**Derived.**

- **`order`**: every land cell once, each before its downstream cell.
- **`accumulate(source)`**: a land cell holds its source plus all that drains into it by
  receivers and pit targets; an outlet holds what arrives from land, its own source
  ignored.
- **`mouths`**: the outlet each land cell reaches by `downstream`. **`roots`**: the pit or
  outlet at the root of its receiver tree.
- **`flooded(pit, ..)`**: the lake a pit holds when full to its spill height: the land
  cells reached from the pit through cells strictly below it, breadth-first, with `cells`,
  `area` and `volume` (`Σ area × (spill − height)`).

**Hollows that join.** `Hollows::new(mesh, routing, heights)` builds the pits' hollows as
a forest (Barnes, Callaghan & Wickert 2020); `Hollows::fill(..)` gives the standing water
they hold for a steady supply and loss. [`Lakes`](#lakes-fms-hydro-fms-sim) makes a run's
lakes from them.

- **Labels**: a land cell's label is the pit at the root of its receiver tree, or the sea
  when that root is an outlet.
- **Saddles**: two neighbouring land cells with different labels. Its weight is the
  higher of their two heights.
- **Order**: the heights are walked in increasing order. At each height:
  - First the pits' exits whose spill height it is, in pit index (below).
  - Then the saddles of that weight in increasing (lower rank, higher rank), the ranks of
    its two cells. Each joins two sets of labels, by Kruskal's algorithm. A saddle inside
    one set, or between two sets already linked to the sea, is skipped.
- **A join**: two sets not yet linked to the sea become one hollow above the saddle.
  - Both children take the weight as their `top` and the join takes it as its `floor`.
  - The first child is the one on the side of the saddle's cell of lower rank.
  - Each child overflows into the saddle's cell on the other's side (`Way::Join`).
- **A pit's exit** (`Way::Sill`): a set not yet linked to the sea whose pit overflows into
  ground already linked becomes a root by that pit's sill.
  - Its `top` is the pit's spill height and its entry the pit's target.
  - Its saddle is the first pair of the pit's path whose first cell is in the set's
    ground and whose second is not.
  - If that second cell is in ground not yet linked, the path first crosses another
    hollow of that height (two hollows share a sill): the pit waits for it. The waiting
    pits are taken again, in pit index, while a pass links one.
  - `roots` are kept in the order they were linked.
- **Fallbacks**: the saddles' own root branch (a set meeting the sea's set across a saddle
  enters the saddle's cell on the linked side, `Way::Saddle`) and hollows each waiting
  for another (a root by the first pair whose second cell is linked). No world has been
  found to reach either.
- **Why**: the flood reaches a pit's whole hollow below its spill height before its sill,
  and its target before both, so the target's ground is linked first. With nothing lost,
  every hollow full, water leaves each hollow where the routing above sends its pit's
  water, on worlds with tied heights too.
- **`floor` and `top`**: a leaf's floor is its pit's height; a join's is its children's
  top. A hollow is full at its top and overflows. A **degenerate** join has floor equal
  to top: its children meet at one height, and it holds no cells.
- **Own cells**: a land cell that drains to a pit belongs to the first hollow up from that
  pit's leaf whose top is above the cell's height; to none if there is no such hollow.
  `cell_hollow` has it, and each hollow lists its own cells by (height, rank).
- **Order of hollows**: leaves first in the pits' order, then joins in the order made, so
  a child's index is lower than its parent's. `post_order(x)` lists a subtree with the
  first child's, then the second's, then `x`, on an explicit stack.

**Standing water (`fill`).** `supply` is what a land cell yields while dry. `loss` is what
it loses of that supply while under water. Both are in one unit (m³/s, say) and are
ignored at outlets.

- **Capacity**: a hollow's loss when full: its own cells' losses plus its children's
  capacities. A level covers the cells strictly below it.
- **Water**: what reaches its pits down the receivers alone, plus the overflows that
  enter its ground. A hollow is **full** when its water is above 0 and at least its
  capacity. It then overflows the rest.
- **A join that is not full**:
  - One child full: it overflows into the other child, which is then settled with that
    water. If that child is full too, see the next case.
  - Both children full: if their excesses together are above 0 and the join is not
    degenerate, the join is a pool below its top, and the excesses fill its own range. If they
    are 0, or the join is degenerate, each child overflows by its own `entry`.
  - Neither full: the children are settled on their own.
- **Degenerate join**: it has no range of its own to fill, so it never becomes a pool.
  - A child full while the other is not overflows into the other.
  - Children full at the end overflow where the join would (its `entry`).
  - A degenerate join that is full is never a pool itself; its children are.
- **Order of trees**: settled in the reverse of the order their roots were linked to the
  sea, so a tree's overflow reaches the tree it enters before that tree is settled. The
  settling runs on an explicit stack.
- **Pools**: the bodies of standing water.
  - **Full**: a full hollow is one pool at its `top`, unless it is a degenerate join or
    lies inside a larger body: a parent that is full and not degenerate, or one that
    holds water in its own range.
  - **Not full**: a hollow with water in its own range is a pool below its top: a leaf
    with water, or a join whose children are both full with excess above 0.
  - Its wet cells are each descendant hollow's own cells, children before parents, then
    its own.
  - **Level when not full**: its water is spent on its own cells in their order. The
    cell that spends the last of it is the marginal cell, wet in part. Its `wet` fraction
    is the water left over its loss, and its height is the level.
- **Per pool**: `area` and `volume` (`Σ wet × area × (level − height)`); `inflow`, the
  water that reaches its pits; `loss`, the capacity when full and the inflow when not;
  `outflow`, `inflow − loss` when full and 0 when not; `into`, the cell the outflow
  enters (it may be an outlet), `NONE` when not full.
- **`flow`**: the supply and the full pools' outflows, passed down the receivers alone. An
  outlet holds what arrives.
- **Conservation**: the land's supply equals the pools' losses plus what reaches the
  outlets.

**What the tests establish.**

- The hierarchy is checked against a breadth-first search from each hollow's pit through
  the cells below its top (at or below it, for a degenerate join).
- The steady state is checked against an independent recount, with known answers on built
  bowls, swapped hemispheres, limits and monotonicity.
- Roots: on 162 worlds, 14,391 roots, none made by a saddle, none forced among hollows
  waiting for each other, none degenerate, 5 made after waiting. The hierarchy test finds
  no fallback on any world, tied heights included.
- A root's entry is checked against the lowest-index pit whose spill height is the root's
  top and whose target was linked earlier, and its saddle against that pit's path.
- Two pinned results: one on a small world, one on the world of the swapped-hemispheres
  test. In the second, pools sit on joins, full pools spill into siblings, full roots
  overflow and a full degenerate join splits.

**Hollows cost.** On 40,962 cells with noise heights and one outlet (5,889 pits, 11,400
hollows, 378 roots, the deepest tree 491 levels), `Hollows::new` took 10.5 ms and `fill`
0.94 ms, with 367 pools. These are one run of a test build on one thread
(`a_deep_world_needs_no_recursion`).

**Swapped world and cost.** Everything on land is the swapped result; a coastal cell with
several outlet neighbours takes the lowest-index one, so the sea cell named can differ.
Routing takes about 0.03 s for 256,002 cells, on one thread.

## Drainage (`fms-hydro`, `fms-sim`)

`Drainage::new(mesh, heights, sea, cell_areas)` is a world's drainage network from its
terrain and sea mask alone. `fms-climate drainage` runs no model and holds no water; a
run builds the same network for its [discharge](#discharge-fms-hydro-fms-sim). It routes the terrain cells'
routing heights with `fms-routing`, the sea as the outlets. Every hollow is taken as full and
overflowing, so a pit's water goes on to its target and every land cell reaches the sea.
[Lakes](#lakes-fms-hydro-fms-sim) and closed basins are the next section's.

**Routing height.** Each terrain cell's lowest point by default (`--routing-height low`),
its mean (`mean`) as the option.

- **Why**: a mean buries a gorge narrower than a cell; a low follows the valley floor and
  loses a ridge inside one cell (O-116 has the measurements).
- **Lows** (`World::terrain_lows`): the world remembers its heightmap's file, PNG range and
  turn, and reads it a second time.
  - Blocks of pixels are reduced by their minimum while reading (`Reduce::Min`, not the
    mean).
  - Each cell takes the lowest pixel it contains (`resample_low`, `resample_low_turned`),
    the same assignment of pixels to cells as the mean. A cell with no pixel centre takes
    the bilinear sample at its centre.
  - The sea level is subtracted. Nothing is clamped: a land cell that holds some sea has
    a negative low.
- **No finer terrain**: the continent, a blank ocean and heights set directly have lows
  equal to their elevations.
- **Unchanged**: the sea mask, the cell areas and every field are those of the mean
  elevation. `build` routes the elevation; `build_on` routes given heights.

**`Drainage`.**

- **`routing`**: the `Routing` on those heights, kept whole.
- **`area`**: `routing.accumulate` of the cell areas: the land area draining through each
  cell, itself included. A sea cell holds the land area that arrives there.
- **`mouth`**: the last land cell a cell's water crosses before the sea; `NONE` at sea.
  A basin is named by its mouth, never by the sea cell beyond it, which depends on the
  numbering.
- **`basins`**: one `Basin` (`mouth`, `area`, `cells`) per mouth, the largest first,
  equal areas by the lower mouth cell.

**Overflow into the sea.**

- A pit whose target is an outlet overflows across its sill. The sill is coastal, so it
  is the mouth of the pit's cells.
- The sill also takes the pit's area, so a mouth's `area` is its basin's. Sea cells'
  areas are unchanged by this.

**A world with no sea.** The routing's lone outlet stands for the sea below. It is no land
cell; its neighbours are the mouths.

**Fields**, registered by whoever routes a world (`fms_sim::drainage::register`), on
terrain cells, not saved:

- **`hydro.drainage_area`** (m²): `area` at land; 0 at sea.
- **`hydro.fill_depth`** (m): `level − routing height` at a land cell below its filled level;
  0 at sea and elsewhere.

**`fms-climate drainage`** builds a world, routes it and writes `<out-dir>/drainage/`.
Tables use seven significant digits, areas in km².

- **`summary.txt`** (also printed): the cells and land; the routing height (with `low`:
  the land cells whose low is more than 1 m below their mean, the largest difference and
  the land cells with a low below sea level); the pits and the share of land
  below its filled level; the basins; the largest basins and the largest hollows (the
  area flooded when full to the spill height), `--largest` rows each; the build time.
- **`drainage.csv`**: one row per land cell, `height_m` and `level_m` on the routing
  height:
  `cell,latitude_deg,longitude_deg,area_km2,height_m,level_m,downstream,drainage_area_km2,mouth,pit`.
- **`basins.csv`**: `basin,mouth,latitude_deg,longitude_deg,area_km2,cells`, at the
  mouth's centre.
- **`pits.csv`**: one row per pit, numbered in the routing's order:
  `pit,cell,latitude_deg,longitude_deg,height_m,sill,sill_latitude_deg,sill_longitude_deg,spill_height_m,target,flooded_cells,flooded_area_km2,flooded_volume_km3`.
- **`drainage.area.png`**: each land cell's drainage area on a logarithmic scale, the sea
  pale blue. Rivers are drawn over it, from each land cell draining at least
  `--river-area` to its next cell's centre, 1 to 4 pixels wide by the logarithm of the
  area. A pit's overflow, along its path to its target, is red. The threshold is for
  the map only.
- **`hydro.fill_depth.png`**: the field's ordinary map.

**Earth's rivers.** `scripts/river_basins.py` reads `drainage.csv` and Dai & Trenberth's
(2002) Table 2, the 50 largest rivers
(`reference/earth/rivers_dai_trenberth_2002.csv`). Nothing in it is asserted.

- **Station**: among the land cells within `--radius` of the river's farthest-downstream
  station, the one whose drainage area is nearest the station's, by the logarithm of
  their ratio.
- **Mouth**: that cell's basin by its mouth, against the paper's area at the river's
  mouth.
- **Printed**: per river, the areas at the station and the mouth with their ratios (model
  over paper) and the largest area within the radius. Rivers that share a model mouth
  are flagged `shared` and listed; ratios outside 0.67 to 1.5 are flagged `off`. The end
  counts the station ratios and the mouth ratios within 20% and within 50%.
- **Scores on Earth**: O-116 in [OBSERVATIONS-2.md](OBSERVATIONS-2.md).

## Discharge (`fms-hydro`, `fms-sim`)

`Discharge::new(drainage, map, land, fine_areas, coarse_runoff)` passes a climate's
runoff down a drainage network, for each month and for the year.
`fms_sim::discharge::build` reads it from a run's monthly normals.

**Source.** The twelve monthly normals of `land.runoff` on the climate grid, mm/day per
unit area of the whole climate cell.

- Each becomes a volume rate per climate cell: `mm/day × 1e-3 × A / 86400` m³/s, `A` the
  climate cell's own area in m² (unit-sphere area times the radius squared).
- An error (a sentence) if the normals are incomplete, lack the field, are not on the
  climate grid, or hold a runoff that is negative or not finite.

**Spread** (`spread_over_land`).

- Each climate cell's volume is shared among its land terrain children (`terrain.sea` is
  0) in proportion to their areas. The volume is kept exactly and the rate is even inside
  a cell. Sea cells get 0.
- A climate cell with runoff and no land child is counted as stranded; expected 0.
- The rate per square metre differs from the model's by the ratio of the climate cell's
  area to its terrain cells' summed area (O-110). Rain on the terrain grid keeps rates
  instead (see
  [Climate on the terrain grid](#climate-on-the-terrain-grid-fms-climatology-fms-sim)).

**`Discharge`.**

- **`runoff`**: m³/s on each terrain cell, `[month][cell]`, month 0 beginning at the March
  equinox; 0 at sea.
- **`flow`**: `Drainage::accumulate` of each month's runoff: at a land cell what flows out
  of it, everything upstream included; at a sea cell what arrives there.
- **`annual_runoff`**: the twelve months summed in order, over 12. **`annual_flow`**: the
  accumulation of that.
- **`stranded`**: by month (m³/s).
- **`Drainage::accumulate(source)`**: `Routing::accumulate`, then a pit whose target is an
  outlet adds what it holds to its sill, as for `area`. Sources at outlets are ignored.

**Left out.**

- Nothing is delayed: a month's runoff is that month's flow all the way down to the mouth.
- `Discharge` is the flow with every hollow full and overflowing: no lake holds or
  evaporates water. See O-118.
- `run` uses the [lakes'](#lakes-fms-hydro-fms-sim) flow in its place unless `--no-lakes`.

**Fields**, registered by whoever runs a climate (`fms_sim::discharge::register`), on
terrain cells, not saved:

- **`hydro.runoff`** (mm/day): the year's mean runoff over the cell's own area; 0 at sea.
- **`hydro.discharge`** (m³/s): `annual_flow` at land; 0 at sea. With lakes, `run`
  overwrites it with the lakes' yearly flow.

**Rivers.** A land cell is river where its yearly mean flow is at least `--river-flow`
(m³/s, 100 by default), the same on every world. A pit whose flow is a river overflows
along its path.

- **`river_mouths(drainage, discharge, threshold)`**: the mouths whose yearly flow is at
  least the threshold, the largest first, equal flows by the lower mouth cell.
- **`RiverMouth`**: `mouth`, `basin_area` (m²), `flow` (the year's, m³/s), `monthly` (the
  twelve months' flow, month 0 beginning at the March equinox) and `months_flowing`, the
  months whose flow is at least the threshold.
- **`hydro.rivers.png`**: the land pale cream, land whose biome is ice white (the biome
  of the terrain-grid climate), the sea pale blue.
  - Each river cell is a segment from its centre to its downstream cell's centre.
  - With the [lakes](#lakes-fms-hydro-fms-sim) it also draws them, and no pit's overflow;
    with `--no-lakes` a pit's overflow is red.
  - Four classes by yearly flow: from the threshold 1 pixel and light blue; from 10 times
    it 2 pixels and mid blue; from 100 times 3 pixels and dark blue; from 1,000 times 4
    pixels and the darkest blue.
  - Drawn class by class from the smallest; within a class the rivers, then the overflow
    reaches, the smallest flow first (equal flows by the lower cell), so the larger lie on
    top.
  - The legend gives the threshold, a key to the four classes in m³/s, the red only when
    the map draws an overflow and an open and a closed lake only when the map holds one.
- **`rivers.csv`**: one row per river mouth, the largest first, areas in km², flows in
  m³/s, `m01` to `m12` the mouth's flow each month, `m01` the month that begins at the
  March equinox:
  `river,mouth,latitude_deg,longitude_deg,basin_area_km2,discharge_m3s,months_flowing,m01,…,m12`.
- **`land_rivers.csv`**: one row per land cell, `downstream` the next cell (a pit's
  target), `runoff_mm_day` the published `hydro.runoff`, `discharge_m3s` the year's flow
  out of the cell, `river` 1 or 0:
  `cell,latitude_deg,longitude_deg,area_km2,downstream,mouth,drainage_area_km2,runoff_mm_day,discharge_m3s,river`.
- **Summary line**: the threshold, the river cells and their share of the land's area, and
  the number of river mouths.
- **Against Earth**: `scripts/river_basins.py` also reads a run's `land_rivers.csv`. Where
  it has `discharge_m3s`, a second table gives, per river, the model's flow out of the
  station cell beside the paper's and at the mouth beside the paper's (the paper's km³/year
  over 365.25 days), with ratios; then the counts of station and mouth flow ratios within
  20% and 50% and the rivers' summed mouth flow, the model's (also over its distinct
  mouths) beside the paper's. Nothing is asserted. Earth's figures: O-91 and O-118 in
  [OBSERVATIONS-2.md](OBSERVATIONS-2.md).

**In a run.** `run` builds the drainage and the discharge when the monthly normals hold
every month, the same condition as the terrain-grid climate, after it.

- **Routing height**: `--routing-height`, `low` by default, as for `drainage`.
- **Fields**: the run publishes `hydro.drainage_area`, `hydro.fill_depth`, `hydro.runoff`
  and `hydro.discharge`. It draws `hydro.rivers.png` and `hydro.basins.png` and writes
  `rivers.csv`, `land_rivers.csv` and, with lakes, `lakes.csv`; `--all-images` also draws
  the four fields' ordinary maps.
- **Summary**, three groups of lines:
  - the land's annual mean runoff on the climate grid (m³/s, and mm/day over the model's
    land), on the terrain grid, their ratio, the stranded runoff and what reaches the sea;
  - the rivers line, then the five largest mouths by annual discharge: latitude,
    longitude, m³/s and the basin's km²;
  - the routing height, as the `drainage` summary gives it.
- **Earth's figures**: O-91 in [OBSERVATIONS-2.md](OBSERVATIONS-2.md).

## Lakes (`fms-hydro`, `fms-sim`)

`Lakes::new(mesh, drainage, heights, areas, discharge, open)` keeps standing water in the
drainage network's hollows ([Hollows](#flow-routing-fms-routing)) from a climate's runoff.
`fms_sim::lakes::build` reads it from a run's monthly normals.

**Inputs.**

- **Runoff**: the [discharge's](#discharge-fms-hydro-fms-sim) `runoff`, by month and for
  the year (m³/s per terrain cell).
- **Open-water balance** `open` (m³/s, `[month][cell]`, of any sign): a land terrain
  cell's open water's evaporation less its precipitation, over its area.
  - Both are the monthly normals of its parent climate cell, taken as they are
    (`mm/day × 1e-3 / 86,400 × area`, the area in m²). 0 at sea.
  - An error (a sentence) if the normals are incomplete, lack either field, are not on
    the climate grid, or hold a value that is not finite.

**The year sets the lakes.**

- **Supply** is the year's runoff.
- **Loss** under water is a cell's year's runoff plus its year's `open` (the twelve
  months summed in order, over 12) where that is above 0, else 0: a lossless cell. A
  lake never adds water.
- `Hollows::fill` of the two gives the pools. **Open lake**: a full pool, at its top.
  **Closed lake**: a pool below its top. **Dry pan**: a pit no pool covers.
- The lakes' extent is the year's in every month.

**Each month passes on.**

- **Monthly loss**: a cell under water loses its month's runoff plus its month's `open`
  (0 for a lossless cell), which may be negative. A lake loses its cells' losses times
  their wet fractions.
- **Monthly inflow**: what reaches the pits under the lake down the receivers that month,
  plus that month's outflows of the open lakes whose water enters its ground. Lakes are
  taken upstream first.
- **A closed lake** passes nothing on.
- **An open lake** is a bucket that spills when full. With `net = inflow − loss` and a
  deficit `D` below the sill: `outflow = max(0, net − D)`, then `D ← max(0, D − net)`.
  - It runs two years from `D = 0`; the second year's are the lake's (`LakeMonths`:
    inflow, loss, outflow, deficit).

**The flows.**

- **Each month's flow** is the runoff plus the open lakes' outflows added where they
  enter (`Routing::accumulate_receivers`), passed down the receivers alone.
- **Into the sea**: an open lake whose outflow enters the sea also adds it to its exit
  sill, the last land cell its water crosses (`Hollows::exit_sill`). That is the sill of
  the lowest-index pit under the lake whose spill height is the top it overflows at and
  whose target is the outlet.
- **The year's flow** is the fill's, with the same additions.
- **Under a lake** the flows are bookkeeping: the routing passes a pit's water along its
  own path, the lakes along the receivers and the outflow.

**Where water ends** (`End`).

- A land cell's water ends in the sea by a mouth (down the receivers, the land cell whose
  receiver is an outlet), in a closed lake or in a dry pan.
- Through an open lake it goes on where the lake's outflow goes: to the exit sill, or as
  the cell the outflow enters.
- **Basins by the climate** (`ClimateBasin`): one per end, the largest first; those
  ending in a lake or a pan are closed basins.
- **River mouths** (`lake_river_mouths`): `river_mouths` on the lakes' flows and basins.

**In a run.**

- `fms_sim::lakes::build` makes the lakes after the discharge; `publish` writes their
  yearly flow into `hydro.discharge` (0 at sea). `hydro.runoff` stays the runoff's.
- What reaches the sea, the river cells, the river mouths, `rivers.csv`,
  `land_rivers.csv`'s `discharge_m3s` and `river`, and `hydro.rivers.png` follow the
  lakes' flow.
- `land_rivers.csv`'s `mouth` and `drainage_area_km2` stay the terrain's.
- `--no-lakes` works out no lakes: every hollow is full and overflowing, and the
  discharge's flow is used everywhere above.

**What a map draws of the lakes** (`Lakes::drawn`, `Lakes::exit`, `Lakes::lake_end`;
`fms-cli`'s `lakes` module).

- **A drawn lake**: a terrain cell is drawn as its pool's lake when at least half wet or
  its pool's only wet cell. Every lake shows at least one whole cell; a closed lake's
  marginal cell rounds to the nearest cell.
- **Exit cell** of an open lake: the last cell its outflow crosses, a neighbour of the
  cell it enters.
  - The hollow it leaves by is the first one up from the pool's whose entry is the
    pool's `into`.
  - Overflowing by a pit's sill, the exit is that sill (`Hollows::exit_sill`); across a
    saddle, the saddle's cell on its own side.
  - None for a closed lake.
- **Where a lake's water ends** (`lake_end`): a closed lake's in itself; an open lake's
  where its outflow ends, the sea by its exit sill or the end of the cell it enters.
- **`hydro.rivers.png` with lakes**:
  - every lake in two colours, open and closed, painted last over every line;
  - a river segment for every river cell that is no drawn lake cell and no pit;
  - an open lake's outflow, when it reaches the threshold, from its exit cell to the cell
    it enters, in its class's order;
  - no red; with `--no-lakes` a pit's overflow is red.
- **`hydro.basins.png`** (by default):
  - each land cell in its basin's colour, the basins by where their water ends; with
    `--no-lakes`, by the terrain's mouths;
  - basins ending in the sea take one of eight cool or neutral colours, closed basins
    (ending in a lake or a pan) one of four warm ones;
  - basins are coloured greedily from the largest down (equal areas by their end), each
    taking the first colour of its family that no coloured neighbour of its family holds,
    else the one held by the fewest; neighbours touch on the terrain mesh;
  - the drawn lakes lie on top; no rivers, no pans;
  - the legend: the colours' meaning; the number of basins, of closed ones and their
    share of the land; a key to the lakes the map holds.
- **`lakes.csv`** (with lakes only): one row per lake by flooded area, the largest first,
  then one per dry pan by its basin's area. Columns: kind (`open`, `closed`, `pan`), the
  lowest cell and its position, wet cells, area, level, depth, volume, the year's inflow,
  loss and outflow, the months spilling, an open lake's exit cell and the cell it enters,
  where its water ends and that end's cell, a closed lake's or pan's basin area, and each
  month's inflow and outflow. A pan's numbers are 0 but its pit's height as level. The
  full header is in [CLI.md](CLI.md).

**What the tests establish.**

- Known answers: one bowl (a closed lake of its inflow over its loss rate, or a spill),
  the bucket month by month by hand, a perched lake feeding another tree's lake.
- Conservation on pseudo-random worlds (three sizes, three outlet layouts, three height
  kinds, four open-water scales): the land's supply equals the lakes' losses plus what
  reaches the sea, to 1e-9 of the supply. Monthly flows agree with the yearly, and ends
  and basins are checked.
- With no loss anywhere, the lakes pass everything on as the routing does: on 108 worlds,
  ties included, flows at outlets and at cells no lake covers agree to 1e-9 for the year
  and each month, every land cell ends in the sea by the routing's mouth, and the basins
  and river mouths are the routing's. Flows under a lake are not compared.
- With no pits the flows, mouths and basins are the discharge's and the drainage's bit
  for bit.
- With no runoff every pit is a dry pan. A huge loss keeps each lake closed on its pit. A
  lossless cell in a lake loses nothing in any month.
- More runoff never shrinks a lake or a mouth; more open-water balance never grows them.
- Swapped hemispheres give the swapped lakes. One thread and four give the same result.
- The periodic year: a third year of the bucket repeats the second, on every open lake.
- One pinned result on a small world: the lakes' counts and hashes of the pools, ends and
  flows.
- A world with no sea drains to its lone outlet; one land cell sends its runoff to the
  sea; values at outlets are never read; each bad input panics.
- In `fms-sim`: the open-water balance by hand, each error sentence, and the published
  flow zero at sea.
- In `fms-hydro`, for the maps: on pseudo-random worlds every lake has a drawn cell, an
  open lake's exit is a land cell beside the cell it enters and the sill its outflow into
  the sea is added at, and a lake's end is that of the cells draining into it.
- In `fms-cli`:
  - the summary's lakes lines against the lakes, and a closed lake taking its basin out
    of its mouth's flow;
  - the river map: the lakes over every line, an open lake's outflow from its exit only
    at the threshold, no red with lakes; without lakes the map pinned as it was; with no
    pit both the same bytes;
  - the basins map: each family's colours, neighbours of a family differing, the sea and
    the lakes, and the terrain's mouths without lakes;
  - `lakes.csv` against the lakes and the summary on a world with each kind of lake, and
    pinned;
  - maps and table on pseudo-random worlds, the same on one thread and four;
  - `run` with and without `--no-lakes`: the same rivers on the continent, whose lakes'
    line finds none; the basins map either way, the table only with lakes.

**Lakes cost.** On 40,962 cells with noise heights and one outlet (the test
`a_deep_world_needs_no_recursion`), `Lakes::new` took 11.9 ms in the dev profile.

## Observed climate (`observed`)

`fms-climate observed` judges the downscaling operator on observed Earth, where the answer
is known. It runs no model.

- **The file.** `FMSOBS 1 <nlat> <nlon>` on one line, then little-endian `f32` arrays of
  `nlat × nlon`, latitude south to north, then longitude from −180°: height (m), land
  share (0–1), then 12 × temperature (K) and 12 × precipitation (mm/day) for the calendar
  months (January first), then the same two blocks for the model's months. The grid is
  regular and cell-centred; every value is finite, and temperatures outside 150 to 350 K
  are refused.
- **The script.** `scripts/build_observed_climate.py` builds it from ERA5's 1991–2020
  monthly climatology at 0.25°: 2 m temperature, precipitation, the surface geopotential
  (height is its value over 9.80665) and the land–sea mask. Each cell is the mean of its
  four corner points. The model's months are the mean over each twelfth of the year from
  the March equinox (day 79.0) of the daily series that keeps each calendar month's mean;
  negative precipitation is set to 0.
- **The truth.** Each terrain cell takes the area-weighted mean of the file's points
  inside it; it is land if its land share is at least ½. The coarse climate is the truth's
  area mean on the climate grid, which the operator brings back. Errors are downscaled
  minus truth, weighted by area over land, and carry no model error.
- **Temperature** is brought back at no rate, at `--lapse-rate` and at the best-fit rate:
  the area-weighted least-squares slope through the origin of (truth − plain interpolation)
  on (interpolated coarse height − own height), over land. The fit is also made by month
  and by latitude band. Errors are the annual and monthly RMS and bias, for all land, six
  latitude bands, three classes of the height difference (under 100 m, 100 to 500 m, over
  500 m), and coast and interior.
- **Precipitation** is brought back by each of the three spreads: the annual RMS, mean
  absolute error and bias, the monthly RMS, and the relative error of the global and land
  totals. The observed rain's spread over land is the scale for them.
- **Classes.** The truth is classified by the model's months (halves from the March
  equinox, totals over twelfths of Earth's year) and by the calendar months (summer half
  April to September, totals over each month's days), as in O-94. The climate returned
  from the climate grid, temperature at `--lapse-rate` and conserving rain, is classified
  too: its agreement with the model months' classes is the ceiling of what the operator
  can reach. Two other returns are scored beside it (no lapse rate, and the parent
  spread). Agreement is the share of land with the same class and with the same first
  letter. Peel et al.'s land shares are printed beside, never asserted.
- **Outputs**, in `<out-dir>/observed/`: `summary.txt`; `temperature.csv`,
  `lapse_rate_fit.csv`, `precipitation.csv`; `koppen_shares.csv`, `koppen_agreement.csv`,
  `koppen_disagreements.csv`; four maps (observed annual temperature and precipitation,
  the temperature error at the fixed rate and the conserving precipitation's error);
  `koppen_observed.png` and `koppen_returned.png`; and three tables in `land_climate.csv`'s
  format, without the biome columns: `land_climate.csv` (the model months' classes),
  `land_climate_calendar.csv` (the calendar months' classes, the model months' annual
  values) and `land_climate_returned.csv` (the returned climate's classes and its own
  values).
- **The reference.** `land_climate.csv` is what `scripts/koppen_agreement.py` scores a
  run's `land_climate.csv` against, cell by cell and by area, on the same terrain grid.
- **Peel et al.'s map** is the second reference. `scripts/build_peel_koppen.py` reads the
  0.1° map of the paper's supplement (an ArcInfo binary grid, class numbers in Table 1's
  order) and writes a table in `land_climate.csv`'s format for the land cells that the
  given tables name.
  - The reader stops unless each value's pixel count equals the grid's own value table.
    The map's land shares are printed beside the paper's.
  - A pixel goes to the nearest named cell, within the circumradius of a hexagon of that
    cell's area. A cell takes the class holding the most pixel area in it.
  - The map is of calendar months and of station records, so a table of ERA5's classes
    scored against it gives what two references agree on.

## Climate run and spin-up (`fms-cli`)

`fms-climate run` starts at rest from a radiative–convective equilibrium in
hydrostatic balance with the terrain.

- The equilibrium is a two-layer single column's, with its own constants.
- Its convective lapse rate scales with gravity (`lapse_rate_with_gravity`, on by
  default; off is the rate per metre), so the difference its layers may hold is
  Earth's on every planet.
- The 3-D model's own lapse rates are not scaled.

The ocean starts shaped by the year's
sunlight. By default the ocean is **jumped** ahead. With currents the deep layer alone
jumps, at the ends of years 4 and 7: each repeats that year's change for twenty
more, moving no temperature over 3 K (O-44).
Without currents both layers jump at the ends of years 2–4, by three years each
(O-37). Five true-time years follow the last jump: a default run is twelve years with
currents and nine without. Pinned tests turn jumps off. `--ocean-jumps 0` is the
true-time check.

**Parameter overrides.** Every physics constant is reachable by a dotted name through
the parameter structs (`radiation.co2_width`, `moisture.clouds.albedo`, `co2`). A
macro lists each struct's fields with no catch-all, so a field added later does not
compile until it is listed as settable or as excluded with the option that sets it.
The spin-up schedule and the three intervals are excluded: the command line derives
them from the time step and its own options. `--params FILE` and `--set` are
applied after the dedicated options, the file first, in order, the later winning;
`fms-climate params` prints every name and value as a file that reads back.

**Inversion watch.** Every step `run` tracks the largest jump in potential temperature
across the lowest interface, the cell-steps and cells over 63 K (the limit of O-56), the
largest step-to-step sawtooth of the bottom layer where the jump is over 58 K and the most
top-heavy pair of layers aloft. It covers the run's own steps and is not saved in restart
files. `--bottom-budget LAT,LON,RADIUS` writes the bottom layer's heat budget by term,
every step, for the cells round a point.

**Thread pool.** The run sizes its own pool. From 8,192 cells, where a layer's
loops are split between threads, it takes every core and keeps all but one thread
*spinning* through the time loop: a thread without work keeps looking for some
instead of sleeping, because waking sleepers for each of a step's short parallel
regions costs more than the regions' work (19% of the run at 20,252 cells). Below
8,192 cells the dynamics has only its layers to share out: the run takes a thread
for every 256 cells and lets idle ones sleep. `--threads` and `--idle` override
both; fewer threads than cores turn the spinning off.
