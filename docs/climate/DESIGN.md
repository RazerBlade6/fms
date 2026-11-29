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
- **Coarse → fine**: barycentric interpolation on the coarse Delaunay triangle.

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
- A relative heightmap path is relative to the file; the printer writes it absolute.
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
mean than the air at its bottom (`surface_layer.air_humidity_profile`).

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
- **Snow.** A pack per land tile, brightening land to 0.65 at 10 kg/m². A skin
  reaching freezing stays there and its surplus melts the pack into the bucket.
  Evaporation takes snow first. The pack counts as a heat deficit, `−L_f × snow`.
- **Ice sheets.** Land fully snow-covered for a whole year becomes a sheet (albedo
  0.82, roughness 1 mm), and reverts when cover is lost. Land starting below 267 K
  starts as a sheet under 1000 kg/m² (O-39).
- **Sub-grid hills.** Upslope wind rains out a share of its moisture (Smith 1979,
  `P = ε ρ q w`), with `ε` reaching 0.5 at 500 m of height spread and only above
  50% bottom-layer humidity. The spread also adds a drag (a simplified Lott &
  Miller) whose energy heats the boundary layer.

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
  at, budget totals, land temperatures, soil water, snow, the last radiation call, surface
  fluxes and moist physics, and the ocean at the start of a year being measured for a
  jump), the ocean under `ocean.` (which components it has, both layers' temperatures, the
  wind stress and its running mean, the gyres' streamfunction, the latest mass fluxes, the
  transport totals and diagnostics) and the sea ice under `ice.`.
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
  the file over it and reports an exact continuation or a warm start. `--years`
  counts from the restart; step, year and month numbers go on from the file's.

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
more, moving no temperature over 3 K, and two true-time years follow (O-44).
Without currents both layers jump at the ends of years 2–4, by three years each
(O-37). Pinned tests turn jumps off. `--ocean-jumps 0` is the true-time check.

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
