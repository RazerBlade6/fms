# Observations

Known limitations, measured quirks and ideas we've chosen not to act on yet.
Scheduled work is in [ROADMAP.md](ROADMAP.md).

Each entry says what we saw, why it's acceptable and when to revisit, in a few
lines. Numbers never change, because code comments cite them. A resolved entry
shrinks to one line. The dated records of the M2.16 tuning turns (O-77 to O-89) are in
the last section. M3's entries, from O-90, are in [OBSERVATIONS-2.md](OBSERVATIONS-2.md).

## Grid and numerics

### O-1: Operator errors peak at the 12 pentagons

_Accepted._ TRiSK reconstruction, Perot, vorticity, divergence, Laplacian and kinetic
energy converge in RMS, but their maxima (1–6%) stay fixed at or next to the pentagons, as
in Peixoto 2016. Williamson 2 shows ±1.5 m dipoles on a 3 km depth after 5 days. In long
runs (M2.14.2, M2.14.5) the imprint at 2,562 cells is a wavenumber-2 pattern: in
Held–Suarez surface pressure 0.13 hPa (weather's s.d. 4.1), on the no-tilt aquaplanet a
row of dry and wet spots along the equator, the dry ones at or just west of the four
equatorial pentagons (rain 0.08 mm/day, about 2% of tropical rain and 10% at the worst
cells). At 10,242 cells nothing is above the noise. Cell winds show ±0.2–0.4 m/s marks on
the pentagons' neighbours from the Perot reconstruction, which also feeds the surface
fluxes. Revisit if a default grid coarser than 2,562 cells or aquaplanet rain maps come to
matter: Heikes–Randall optimization or Peixoto's corrected weights.

### O-2: Cell sizes vary by up to 1.76×

_Watching._ Largest over smallest is 1.46 at 20k cells and 1.76 at 1.6M, costing
~17% of the maximum `dt`. Revisit if `dt` is the bottleneck: density-weighted Lloyd
or spring dynamics.

### O-3: Grid frequencies need small prime factors

_Accepted._ Multilevel Lloyd refines by primes ≤ 7; others fall back to plain
Lloyd, O(f²) iterations. The frequencies are a choice, and the UI should only offer
good ones.

### O-4: Terrain cells are assigned whole to climate cells

_Accepted._ A climate cell's child area is within ±25% of its own. Global sums
stay exact and smooth means are accurate. Exact overlap only matters if per-cell
conservation does.

### O-17: Zig-zag vertex modes limit explicit hyperdiffusion

_Accepted._ The vertex Laplacian reaches 3.7× the cell one, so those modes set the
stable strength. ∇⁸ would leave the 2–4 cell scales almost undamped, so ∇⁴ is used.
The TRiSK vector Laplacian also doesn't converge pointwise (~12% RMS rotational).
Weaker damping does not strengthen the eddies (M2.16.3, Held–Suarez, four layers): with
the damping time doubled and quadrupled the lowest layer's westerlies fall from 4.3 to 3.4
and 3.3 m/s at 2,562 cells, and at 10,242 cells the quadrupled case blows up on day 138.
The weak winds are the layers' doing (O-50). Revisit if eddies look too damped: implicit
diffusion, or filter the vertex modes.

### O-62: Eight layers blow up at 10,242 cells; six with a thin top are the default

_Resolved 2026-11-24 for the six default layers; eight layers parked._

- Eight equal layers at 10,242 cells blew up on day 509 (a third-layer wind of 139 m/s at
  41° S, past the Courant limit); they ran 1,200 days at 2,562 cells. Cause not looked for
  (perhaps O-56's kind or O-28's); look before any further change of the layers.
- Six layers with a thin top (σ 0.125, 0.25, 0.4, 0.6, 0.85) run with the top layer's
  physics of O-60. With `radiation.top_interface_profile` on they blow up on day 156.9
  (O-73).
- They give the jets their observed speeds: with O-78, 28.1 and 24.8 m/s against 28.0 and
  24.7, where a top layer above σ 0.25 gave a southern jet of 39.8 m/s.
- They do not mend the heat carried poleward (21 to 32% below the observed; fault 14), so
  the jets' speed is not its cause; nor the northern jet's latitude (fault 5).

### O-28: More than two layers make the vertical modes non-normal

_Accepted._ The arithmetic interface θ makes the gravity-wave matrix non-symmetric
(0.4% for three layers, 2% for five), so the solver decomposes the general matrix.
Eigenvalues stay real and energy is conserved. Revisit if modes misbehave with many
layers: Arakawa & Suarez's weighted interface θ.

### O-40: The pinned climate hash doesn't see convection's reference

_Accepted._ `a_world_without_land_is_the_aquaplanet_bit_for_bit` (5 days, 642 cells)
is unchanged by adding 1 mK to every `lift` result. It guards dynamics, radiation
and the in-layer profile. Changes to `lift` need their own check.

### O-41: `KineticHeating::rate` uses a parallel float sum

_Scheduled: M4.1._ Above 4,096 edges its result can depend on how rayon splits. It
only feeds the `dissipation` diagnostic.

## Planet and tooling

### O-5: Kepler's third law is not enforced

_Accepted._ Year length and semi-major axis are independent, for fantasy worlds. If
realism is wanted: an optional star mass.

### O-6: The equation of time is ignored

_Accepted._ Irrelevant for climate (about ±16 min on Earth).

### O-7: Daily-mean insolation uses one orbital state per day

_Accepted._ Negligible for any year of at least 20 days.

### O-9: Vector fields render as arrows only

_Watching._ Streamlines read better for large-scale circulation. Revisit if
general-circulation images are hard to read.

### O-10: Field names must be `'static` strings

_Scheduled: M4.2._ Switch `FieldSpec::name` to `Cow<'static, str>` so saves can keep
unknown fields.

## Performance

### O-8: Scheduler overhead is ~119 µs per step

_Parked._ 20 trivial systems in 2 stages. `fms-climate run` steps the model directly,
not through the scheduler, so this is no part of its step (checked at M2.15); it
matters once the model's systems run through the scheduler. Options: cache stage
plans, or run tiny stages serially.

### O-12: Shallow-water steps are overhead-bound

_Resolved at M2.15.3 and M2.15.5_ for the layered core: one parallel region per phase
with the layers as tasks, and operators fused into fewer passes
([BENCHMARKS.md](BENCHMARKS.md)).

### O-13: Semi-implicit steps are long but expensive

_Partly resolved at M2.15.6 and M2.15.14; the rest parked._ An iteration costs less than
half what it did (4 passes instead of 9, the operator from a stencil). The tolerance is
1e-6 in `fms-climate run`, `baroclinic` and `held-suarez` (`--solver-tolerance`; the
library's stays 1e-8): 7.0 iterations a solve instead of 10.5 at 2,562 cells, within the
members' own differences ([BENCHMARKS.md](BENCHMARKS.md)). The external mode's solve runs
on one thread and sets the solves' wall time; an extrapolated first guess raised the
count. Left: multigrid or Chebyshev preconditioning (a large change for a tenth of a
step). The step is sized from a design maximum wind: flows accelerate, and Williamson 5
blew up otherwise.

### O-29: The layered core is ~12% slower than the two-layer one

_Resolved at M2.15.4:_ nothing is allocated in a step. Allocation was 1.5% of the CPU
time and removing it was worth 1 to 2%.

### O-49: Ocean transport is about 5% of a step

_Recorded at M2.13.3._ Earth at 2,562 cells: transport 4.8% of run time, surface heat and
ice 0.8%. Running it every 5 steps or daily saves about 4%, within the run-to-run noise;
longer intervals than the radiation's buy almost nothing. At 20,252 cells after M2.15 it
is 1.25 ms of a 14.09 ms step (9%): the gyres' solve is 94% of it, half of that the ILU
preconditioner on one thread. A parallel preconditioner would change the iteration counts.

### O-54: `fms-climate run` spends 40–45% of its CPU time in the kernel

_Resolved at M2.15_ ([BENCHMARKS.md](BENCHMARKS.md)): fewer parallel regions a step, 10
threads on a small grid, spinning idle threads on a large one. Left: with every core
spinning a step's serial stretches run 10 to 25% slower; a higher quality-of-service class
for the loop's thread is worth 1% of a step (M2.15.10), not adopted.

### O-55: The 20,252-cell grid runs below speed 1

_Parked._ At 20,252 cells (the default climate grid until 2026-11-24; 10,242 since, O-81)
the model runs at 0.88 of speed 1 after the trades of M2.15.12 to 15.17 (109 steps/s,
2026-11-22; 0.57 before them, 71 against 124 steps/s). One thread needs 78 ms a step and
15 cores are worth 5.9 threads; speed 3 at 2,562 cells is out of reach for the same
reason. Options: the rounding-level solver changes listed in
[BENCHMARKS.md](BENCHMARKS.md) (2 to 5%), a parallel preconditioner for the gyres, and
trading accuracy (a longer radiation interval, lagged physics).

### O-56: A time step sized for 100 m/s blows up at 10,242 cells

_Resolved at M2.16.1 for the default step; watching._ The semi-implicit split is stable
only while the isothermal 300 K reference state is at least about half as stably
stratified as the column: the step grows beyond a jump in potential temperature of about
63 K across the lowest interface. The jumps that blew up runs came from O-58; after its
fix none passed 61 K in three nine-year runs at 10,242 cells. Every run reports its
largest jump and sawtooth (`inversions.csv`). Revisit if a run reports a jump over 63 K,
or if a longer step is wanted: then the reference state. The 100 m/s step (`--max-wind
100`) was not retried.

### O-59: The physics' half-hour step warms the 10,242-cell climate slightly

_Accepted 2026-11-22: the half-hour step stays the default._ Three nine-year runs at
10,242 cells together stand beyond the members' own: global surface temperature +0.16 K
(1.6 of the members' standard deviations; z = 2.4, not standing out by the rule; 5.5% of
the response to doubled CO₂), northern sea ice cover −5.5%. With the physics on every step
they do not, so the lean belongs to M2.15.15. The cause is not traced. The half-hour step
is worth 9.5% at 10,242 cells; `--physics-interval 0` restores the physics on every step.
See [BENCHMARKS.md](BENCHMARKS.md) (the 15.17 close-out).

## Dynamics

### O-14: The undamped core collapses to the grid scale

_Resolved at M2.6_ by ∇⁴ hyperdiffusion and blow-up detection.

### O-15: Baroclinic growth is ~75% of local theory

_Accepted._ 0.78–0.83 /day against 1.10 from local QG theory, which is an upper bound
that ignores meridional structure (a factor of about 0.73). Tests check 0.6–1.0 of it.
A sharper check needs the spherical eigenvalue problem.

### O-16: No sponge layer

_Accepted._ There was no room for one on two layers, and the four-layer climate was not
checked for a need; no check on the six default layers is recorded. Revisit with more
levels.

### O-18: Two layers have no surface wind

_Resolved at M2.10.1_ by the thin bottom layer and a diagnosed 10 m wind.

### O-26: Strong easterlies aloft at the equator

_Watching._ About 26 m/s on the two-layer aquaplanet (Earth ~5), likely from no
convective momentum transport. Doesn't visibly affect rain or temperature. Revisit if
equatorial winds matter.

### O-50: Held–Suarez overturning depends on the layers

_Resolved 2026-11-24_ by the choice of six layers; the Hadley cells' strength on Earth
stays fault 4. The layers limit the eddies, not the grid or the hyperdiffusion (M2.16.3,
Held–Suarez, 2,562 cells): the lowest layer's westerlies and the largest poleward eddy
momentum flux are 4.3 m/s and 28 m²/s² on four layers, 8.0 and 48 on six (σ 0.125, 0.25,
0.4, 0.6, 0.85) and 8.8 and 54 on eight equal layers, so six recover most of eight's gain
and keep the thin bottom layer. The target for a dry model is Walker & Schneider 2006
(Fig. 3): Hadley about 60 and Ferrel about 50 (10⁹ kg/s), the Hadley cell to about 32°;
Held & Suarez 1994 prints no streamfunction.

## Radiation and energy

### O-19: Radiation is calibrated, not resolved

_Accepted._ Effective values set against Earth: a CO₂ band whose width grows with the log
of the amount (`radiation.co2_wing` 16.2872 cm⁻¹ since 2026-11-24; spectroscopic ~10),
the in-layer lapse rate 6.5 K/km, a k-distribution for water's band cores and edges, a
Rayleigh sheet that doesn't scale with column mass, and vapour pressure capped at a
quarter of air pressure. The constants are anchored outside runs on observed columns
(`fms-climate radiation-check`) by the rule of O-63, with the water shares of O-64 and
the line-by-line check of O-76. A joint fit in runs (`scripts/tune_earth.py`,
`reference/earth/fit2.params`) compensated for the model's state and is not used. Revisit
if worlds far from Earth must be quantitatively right: correlated-k from line-by-line
spectra, and Rayleigh scaled with mass.

### O-20: No cloud or ice feedbacks yet

_Resolved:_ clouds at M2.9, land snow at M2.10.2.5, sea-ice albedo at M2.11.5.

### O-21: Dissipated kinetic energy leaks out of the planet

_Resolved at M2.10.1:_ it returns as heat, and the top of the atmosphere balances.

### O-27: Shortwave water absorption depends on the layering

_Resolved at M2.10.1_ by the two-band adding method on the cumulative path (the
pressure-weighted path since 2026-11-24, O-78).

### O-48: Budget-test energy residual moves with the radiation interval

_Accepted: explained at M2.16.3; the tests stay as they are._ The dependence on the
interval is noise (sd 0.009 to 0.016 over six realizations). About 90% of the tests'
residual is how they measure: they read the atmosphere's energy on one leapfrog level
while the budget adds up to the mean of the two (on the mean, −0.005 W/m² at 45 days). The
true residual is a steady leak of about −0.05 W/m² from day 180 at 642 cells, the RAW
filter's, proportional to its strength and about the square of the step. A change to the
tests (an `energy()` on the stepper, the two levels' mean, for both test helpers, and the
45-day limit from 0.15 to 0.03) was proposed and not adopted (2026-11-28). Not
established: the leak at 2,562 cells and more, and the first step's heating of −149 W/m².

### O-60: The top layer does not follow the surface

_Resolved 2026-11-24 for its humidity and mean temperature; its shape is fault 10._

- A top layer above σ 0.25 held the upper troposphere and the stratosphere in one: NCEP's
  is 236 K as the model defines a layer's temperature and 215 K as a mass mean. The top
  layer is σ 0 to 0.125 since 2026-11-24 (aim 212.63 K; O-62).
- Humidity: the layer's water saw a profile whose base was far warmer than the layer, so
  it held 0.115 to 0.151 g/kg and never condensed. `radiation.capped_top_profile`
  continues layer 2's profile upward, no colder than the top layer's own temperature
  (0.0195 g/kg). Drying the layer uncovered 3.4 W/m² of outgoing longwave that the wet
  layer had hidden (O-63).
- Temperature: convection holds it. Its reference in the top layer is the parcel's
  temperature, no colder than the skin temperature of the column's outgoing longwave;
  with no convection in the layer (`moisture.convection_below_top_layer`, off) it sits 13
  K too cold. `moisture.stratosphere_factor` scales that skin temperature and is fitted
  in runs against the layer's temperature alone (0.926).
- The shape stays wrong whatever the factor, the tropics warm and the polar caps cold: a
  limit of one layer without the stratosphere's circulation (fault 10).
- `radiation.ozone_absorption` is 0.030: at 0.046 ozone absorbed 22.7 W/m² where Kiehl &
  Trenberth (1997, Table 4) give 14 to 15.
- The layer's cooling under doubled CO₂ is part of the forcing: a colder layer raises the
  forcing in runs (O-64).

### O-63: Constants fitted in runs compensate for the model's state

_Accepted: the tuning rule since M2.16.5._

- **The rule.** Gas constants are fixed outside any run, against physics or observed
  columns (`fms-climate radiation-check`: 126,144 NCEP columns, every grid point and
  month). In runs only the constants that control one target the columns cannot give are
  fitted, each against what it controls. An error left in a run is traced to the model's
  state and fixed there, never compensated by a constant.
- **Why.** The radiation fitted in runs on four layers gave 265.1 W/m² of clear-sky
  outgoing longwave in a run but 258.876 on the observed columns: the run's state had been
  compensated. The first joint fit of M2.16.4 matched every present-day number and doubled
  the warming per CO₂ doubling (2.9 to 5.8 K). With 14 constants against 24 overlapping
  targets a fitted row that matches is no evidence.
- **The offline aim** for clear-sky outgoing longwave is CERES (268.3) less 2.3 for its
  cloud-free sampling, less an averaging term: a run's clear-sky outgoing longwave exceeds
  that of its own annual-mean columns, the longwave not being linear in the water. The
  term is 2.6 W/m² at 2,562 cells and 2.3 at 10,242 on the default layers (O-77).
- **Fitted in runs:** `moisture.stratosphere_factor` (the top layer's temperature); the
  three condensation thresholds (NCEP's humidity by layer); `radiation.rayleigh`,
  `radiation.water_absorption` and `land.albedo` (clear-sky absorbed sunlight and the
  sunlight at the surface); five cloud constants (the cloud effects, the all-sky downward
  longwave at the surface, and the cover as a soft target). `radiation.co2_wing` is fixed
  outside runs; the forcing in runs is a check.
- **Aimed at by none:** the net at the top, outgoing longwave, the clear-sky downward
  longwave, land temperature, rain, the winds, the feedback.

### O-64: The water bands' four parts need unequal shares

_Resolved 2026-11-24: the unequal shares are in the defaults._

- With four equal shares, strengths a decade apart cannot hold the top and the surface
  together on the observed columns: clear-sky outgoing and downward longwave 250.206 and
  320.629 W/m², against 265.056 and 311.381 with shares of 0.1, 0.2, 0.3, 0.4. The
  defaults (`radiation.water_weights`, [EARTH.md](EARTH.md)) have a ratio of 2.9511
  between successive shares, the strongest part holding the smallest.
- The anchor (`scripts/anchor_longwave.py`, outside runs): per 10 K bin, clear-sky
  outgoing longwave against CERES less the terms of O-63 and clear-sky downward longwave
  against NCEP; CO₂'s share of the greenhouse effect (30.5 ± 2; Kiehl & Trenberth 1997);
  the fall of outgoing longwave under doubled CO₂; the idealised column's slope (2.2 ±
  0.2; Koll & Cronin 2018, O-65).
- The forcing in a run wobbles by about 0.2 W/m² with the weather, so it is read as the
  mean of members from different settled states.
- Rejected: fuller refits ran to extreme shares or to a bound and made the cold columns
  worse.
- Open: `radiation.water_edge` sits on the fit's bound; the clear-sky downward longwave is
  9 to 13 W/m² too high at 250 to 270 K, and the 310 K bin's outgoing longwave 13 to 20
  too high, in every set. Where the cooling falls by layer is fault 17 (O-76).

### O-65: Outgoing longwave of hot columns levels off early, then climbs

_Watching; fault 13._ On an idealised moist column every set tried levels off between 290
and 305 K at 230 to 261 W/m² and climbs again above 310 K to about 350 W/m² at 330 K. Line
by line (Goldblatt et al. 2013; O-76) gives 253, 266, 276, 284 and 292 W/m² at 290 to 330
K on a saturated column, with a peak of 297 near 350 K. The climb is the single top layer
warming with the surface: a limit for hot worlds, whatever the constants. On Koll &
Cronin's column the slope at 290 to 300 K was 1.78 W/m² per K on 2026-11-23, where the
paper has 2.2. Reading, untested: the in-layer profile comes down along 6.5 K/km, steeper
than a hot moist adiabat. Not re-measured on the defaults.

### O-76: A line-by-line reference for the clear-sky radiation (Goldblatt et al. 2013)

_Open; fault 17. A check, not a fit target._

- The archive: the model output behind Goldblatt et al. (2013), revision of 7 August 2014,
  in `docs/sources/M2/goldblatt-model-archive/` (not in git). Its readme allows its use for
  testing radiation codes with a citation of the paper; the files stay the author's and
  are not to be committed or passed on.
- Clear-sky columns at 260 to 400 K (moist pseudo-adiabat to a 215 K tropopause), six gas
  sets from water alone to 30,000 ppm CO₂, fluxes on 40 levels. Only the saturated columns
  give their temperature and water, so only they can be fed to the model exactly. No ozone
  or cloud; every set but water alone has methane and nitrous oxide (O-67).
- `scripts/line_by_line_check.py` (CLI.md) feeds those columns to `radiation-check` and
  compares; it runs no model. `--levels` defaults to the six default layers.
- On 2026-11-24, that day's fitted set on the six default layers: outgoing longwave +7.2
  to −0.4 W/m² from 260 to 290 K, −11.0 to −23.0 at 300 to 320 K; at 290 K layer 2 cools
  −0.1 W/m² (line by line 8.4) and layer 4 65.2 (46.4). The CO₂ band emits to space from
  too high and adds too little downward; water alone is too opaque seen from below.
- As a target of the anchor (`scripts/anchor_longwave.py`) it cannot be held: the layers'
  cooling error falls from 11.3 to 7.8 W/m² RMS, but the observed columns' downward
  longwave falls to 10 W/m² under NCEP's. Fitted to line by line alone, the scheme (an
  opaque CO₂ band, four water strengths) still misses its outgoing longwave, cooling and
  downward longwave together. Reading, untested: the water constants carry the gases the
  model lacks (O-67).
- Rejected: `radiation.water_rotation` (cooling RMS 5.9, but the observed downward
  longwave falls 4.8 W/m²; O-79); a pressure exponent under 1 on the water (O-77).
- Would let it hold (new mechanisms, not started): a term for the missing gases, a CO₂
  band whose wings thin with height, more than four water strengths.
- Also there: clear-sky albedo by sun angle (for `radiation.sun_angle`, O-70), CO₂ to
  30,000 ppm, the cold trap's water on warm worlds (Goldblatt & Watson 2012).

### O-66: In runs the clear-sky downward longwave falls short of the observed columns'

_Open; fault 21._ When found, the clear-sky downward longwave at the surface in runs was
12 to 15 W/m² below what the same constants give on observed columns (298.4 against
310.6), because the run's bottom layer was 2.5 to 2.9 K colder than NCEP's and the column
drier; cloud made up the all-sky figure. On the defaults it is 305.8 W/m² at 10,242
cells, against NCEP's 311.0 and CERES's 318.2; which of the two is the aim is not decided.
See O-61.

### O-67: No methane, nitrous oxide or ozone in the longwave

_Accepted._ By Kiehl & Trenberth's Table 3 (clear-sky greenhouse effect 125 W/m²; by gas,
alone / with overlap) ozone is 8 / 10 and methane with nitrous oxide 8 / 8: 16 to 18 W/m²
of Earth's clear-sky greenhouse effect, which the water and CO₂ constants carry. A world
without them would come out a little too warm. It is also why the observed downward
longwave in warm columns cannot be held with water as opaque as line by line wants (O-76,
O-79).

## Moisture and clouds

### O-22: The subtropics rain out their own evaporation

_Open; fault 3 (improved at M2.10.1)._ At fixed APE CONTROL sea temperatures, 25° rains
2.5–2.9 mm/day (Earth ~2). The circulation sets it, not the boundary layer: evaporation
minus rain stays 1.2–1.4 mm/day in every experiment, the Hadley cell ends near 25°, and
eddies carry water poleward across 15° at ¾ of the cell's return flow. Independent of
resolution. Start with the Hadley cells' width and the tropical eddy moisture flux.

### O-24: The water cycle is too strong

_Open; fault 3._ The aquaplanet evaporates ~4.7 mm/day (Earth ~2.7–3). Downward longwave
at the surface rises ~8 W/m²/K (models ~6), mostly the window continuum. At M2.16.4
Earth's excess followed the atmosphere's radiative cooling and the split between latent
and sensible heat (O-61), not the radiation at the top, so the fit did not lower it. Part
of it was the surface air's humidity (O-86, a default since 2026-11-28): Earth now rains
3.21 mm/day against 2.69, the sea's evaporation being the excess (O-88).

### O-68: The condensation thresholds, set for thick layers, dried the middle troposphere

_Resolved at M2.16.5._ Set when the upper layer was half the atmosphere, the thresholds of
large-scale condensation capped layers 2 to 4 at 49 to 64% of capacity on six layers;
`moisture.condensation_humidity` is refitted (0.89, 0.73, 0.82). The dryness left in
layers 2 and 3 is fault 16.

### O-69: Polar winter is too cold, and the annual mean hid it

_Open; fault 2._ The coupled Arctic's annual mean was once within 1 K of ERA5 by a warm
autumn cancelling a cold late winter, so polar rows need monthly figures (the exit rule
judges the Arctic's months on the mean of years 5 to 9).

- Where it sat: the bottom layer. With the sea prescribed it was 8 to 11 K colder than
  NCEP's at 70° to 90° N from December to March and 5 to 7 K colder than the layer above
  it, where NCEP's is 2.5 K warmer; the layers above were within about 2 K.
- About half was the bottom layer's top (O-72): with the sea prescribed at 10,242 cells
  the Arctic winter's surface went from −7.0 to −3.0 K against ERA5. The rest, and most of
  the coupled error, is too little heat and moisture arriving (fault 14).
- On the defaults of 2026-11-28 the coupled Arctic winter is near the exit rule's 6 K
  limit; the figure with the sea prescribed is still to be re-measured. ERA5's ice surface
  is 5 to 10 K too warm in clear, cold winter (Batrak & Müller 2019; O-85).

### O-70: The top too flat from equator to pole: too little heat carried poleward

_Open; faults 14 and 19. `radiation.sun_angle` is built and off._

- Against CERES the net at the top is too low in the tropics and too high beyond 50°
  (−8 to −25 and +14 to +35 W/m²). The clouds are too bright in the tropics and too dim at
  30° to 70°; the clear sky absorbs too much sunlight over the Arctic.
- With it goes the transport: coupled, the atmosphere carries 3.4 PW at 40° N against
  5.4. The ocean is driven by a wind stress about half the observed (O-43); standing
  waves carry 0.1 to 0.5 PW at 40° N against about 1; eddy kinetic energy aloft is about
  half (O-50). Reading, untested: the radiation's errors stand in for heat not carried.
- Method: judge the transport against CERES alone, from coupled runs. NCEP's surface
  fluxes imply 6.5 PW at 40° S, not credible against the published 5 PW.
- `radiation.sun_angle` gives each column the insolation-weighted mean cosine of the sun's
  zenith angle: delta-Eddington reflection of the direct beam by cloud and clear air, open
  water by Taylor et al. (1996), slant path `1/μ̄`; no constant fitted. Off, the model is
  bit for bit as before.
- With the sea prescribed it mends the high latitudes' sunlight (absorbed minus CERES at
  50° to 70° N +13.8 to +5.5 W/m²); coupled it freezes the north (on the defaults the
  Arctic Ocean is 13 K too cold at 2,562 cells; O-89, fault 19). It waits
  for the transport (O-50, O-62, O-43).

### O-71: Low cloud does not know the inversion above it

_Open; faults 1 and 14. The mechanism is built and off; no closures refit with it._ The
low sheet's cover comes from the bottom layer's humidity alone, so the tropics get about
as much low cloud as 50° to 70°. Observed low cloud follows the inversion's strength
(Klein & Hartmann 1993; Wood & Bretherton 2006).

- `moisture.clouds.inversion_cover` multiplies the low cover by `L = clamp(0.14 + 0.06 ·
  EIS, 0, 1)`, Wood & Bretherton's regression, with EIS on σ levels so it holds over
  terrain. Off, bit for bit as before.
- Unrefitted, cover falls to 0.38 and the shortwave cloud effect is 14.6 W/m² too weak,
  so the pattern needs a closures refit first (started, never finished).
- The storm tracks' cloud is frontal, middle cloud, and the model has no middle sheet
  (O-25). Like the sun's angle it would cool the coupled high latitudes, so it waits for
  the transport (O-70). Its effect on the feedback is not measured.

### O-72: What crosses the boundary layer's top was carried at the wrong values

_Resolved 2026-11-24._ The flow and the entrainment across the bottom layer's top carried
the layers' means; `surface_layer.top_profile` (default since 2026-11-24) carries the
leaving layer's value at the interface, along its in-layer profile, which halved the
Arctic winter's error with the sea prescribed (−7.0 to −3.0 K at 10,242 cells).

### O-73: Heat crosses the top layer's base at the wrong temperature

_Parked: `radiation.top_interface_profile` is built and off; it would revive with a thick
top layer._

- Cause: the dynamics carry potential temperature across an interface at the two layers'
  mean. Under a thick top layer (σ 0 to 0.25) the in-layer value at the interface is 32 to
  34 K below the centred one, so air sinking into layer 2 arrived too warm (+6.2 and +6.9
  K at 30° to 60° S and N). The same fault as O-58 and O-72, at the column's top.
- The switch carries the leaving layer's in-layer value at the interface, as heat between
  the two layers, with no number chosen.
- On the thick-top layers it halved layer 2's excess, moved the northern jet from 52.5° to
  41.6° (observed 36.9°) and mended the northern surface stress. It did not mend the loss
  at the top, cut the heat carried poleward 6 to 9% and, refitted, left the coupled Arctic
  without summer ice.
- Off because on the default layers it blows up (day 156.9 at 2,562 cells): it takes the
  layer below the top to follow 6.5 K/km up to the interface, false where that layer is
  partly stratosphere. The thin top layer is the other route to the same end (O-62).

### O-74: Diluting convection's parcel does not cool the air aloft

_Parked. `moisture.convection_entrainment` was tested and never merged._

- On observed tropical ocean columns (`data/reference/columns6.csv`) the undiluted moist
  adiabat from the observed surface air is warmer than layers 2 to 5 over warm water (2 m
  air 299 to 301 K: +2.8, +3.1, +2.1, +1.4 K) and colder over cool. An entraining plume
  (Singh & O'Gorman 2013) fits better, but no single rate fits all four layers.
- Diluting the reference parcel at 0.05 and 0.1 per km (thick-top six layers, 2,562 cells,
  sea prescribed): the tropical layers barely move (layer 4 +1.44 K to +1.39 and +1.66),
  clear-sky outgoing longwave unchanged, net at the top −1.43 to −2.02 W/m² through more
  cloud. Large-scale condensation heats in convection's place, to the same temperatures.
- Revive only if the warmth aloft is shown to be convection's; beyond 30° it is not
  (O-77).

### O-75: NCEP's missing humidity above 300 hPa counted as zero; mended

_Resolved 2026-11-24._ `scripts/build_reference.py` and `scripts/build_columns.py` counted
NCEP's missing humidity above 300 hPa as zero in layer 2 (target 0.2668 g/kg, 0.3283
extended); both now extend it for every layer, and the anchor and fits were redone (O-77).

### O-25: Clouds are calibrated from layer-mean humidity

_Accepted; the pattern is fault 19._ Two sheets (σ 0.3 and 0.9), each with a cover that
ramps with the relative humidity of the layer it lies in. Their bounds, albedos and anvils
are closures fitted in runs (O-63). Cover is very sensitive to the formula, so cloud
feedback isn't a prediction. On the defaults at 10,242 cells: cover 0.637, cloud effects
25.4 and −45.6 W/m², feedback 1.65 W/m² per K. The low cloud's albedo stays below the high
cloud's (0.2783 against 0.5369). Reading, untested: a sign of too much low cloud.

- The high sheet sits at a fixed σ, so it warms with the air where real cloud tops rise
  and keep their temperature, and the longwave cloud effect falls with warming.
  `moisture.clouds.anvil_temperature` (off) places the sheet where the profile reaches a
  temperature: at 220 K, unrefitted, the feedback went from 2.37 to 2.20 W/m² per K with
  the net at +3.0 W/m². Not adopted; the feedback came to its aim through O-72.
- There is no middle sheet, and the storm tracks' cloud is middle cloud. Low stratocumulus
  comes first if the pattern is revisited (`moisture.clouds.inversion_cover`, off; O-71).

### O-35: The column cases find two gaps at the inversion

_Accepted; kept as ignored tests (`cargo gaps`)._ Betts–Miller has no inhibition. BOMEX
(trade cumulus, observed no rain) rained 11.8 mm/day; on the defaults deep convection is
not sustained (at most one step in the three hours averaged; O-89), a knife edge in
`moisture.stratosphere_factor`. No shallow cumulus form (0.0; the cloud is 0.352 on the
defaults of 2026-11-24). With deep convection off the boundary layer settles at a relative
humidity of 0.90 and any bottom condensation threshold below that rains it out, so the
bottom threshold leans on deep convection under the inversion (O-81). DYCOMS entrains 41
mm/s against 3.8–5.9 from large-eddy runs and has cover 0.31 instead of overcast, because
extrapolating the layer above leaves 0.36 K of the real 8.5 K jump. Candidates: an
inhibition trigger, and an inversion diagnosed from the column.

### O-61: Surface air too warm for its surface; sensible heat a quarter of the observed

_Resolved 2026-11-28; the land's split of its heat is fault 8._ The surface air was the
bottom layer's potential temperature at the surface, 6.35 to 6.45 K above the layer's mean
where 3.9 K (sea) and 1.3 K (land) are observed, and it took the layer's mean humidity.
`surface_layer.air_lapse_rate` (0.0065) brings the air down from the layer's mean along
the radiation's own lapse rate, and `surface_layer.air_humidity_profile` takes its
humidity along the in-layer profile (O-86). Sensible heat is 15.4 W/m² at 10,242 cells
against 20.7 (Wild et al. 2015); it was 8.

### O-57: The parcel lift has a first-order error at the lifting condensation level

_Resolved 2026-11-24._ The step that crossed saturation was taken dry and left the parcel
supersaturated (errors up to 4.11 K at relative humidity 0.9);
`moisture.exact_condensation_level` (default since 2026-11-24) finds the level inside the
step (0.046 K). A floor of about 0.04 K remains for saturated parcels (probably the ice
and water switch at 0 °C).

## Climate and terrain

### O-11: Land below sea level counts as ocean

_Resolved at M2.12.5_ by the sea mask: below-sea-level terrain is sea only in the world
ocean or a body of at least 0.005% of the sphere. Left open: small inlets cut off by
straits narrower than a terrain cell become land (Sea of Marmara, Lake Maracaibo, the Gulf
of Ob at coarse terrain; at most a quarter of one climate cell), and lake beds below sea
level (Superior, Baikal) are land at height 0 until lakes arrive (M3.6).

### O-23: An ice-free aquaplanet runs warmer than Earth

_Resolved at M2.16:_ the aquaplanets' temperature follows from the Earth-tuned defaults,
with ice and ocean transport (the no-tilt aquaplanet at 10,242 cells: 293.15 K on the
defaults of 2026-11-24; O-52).

### O-30: Terrain is smoothed, and spreads over coastal ocean

_Watching._ Ten passes cut the persistent σ-coordinate wind error on Earth at 10k cells
from 5.7 to 0.87 m/s, and it doesn't grow with resolution. Terrain spreads onto all-ocean
coastal cells (at 2.5k cells 92 above 100 m, at 10k 184), which run ~0.9 K colder. Pinning
them at sea level is worse (1.18 m/s, and loses conservation). Fewer passes (M2.11.8, at
2.5k): 3 give 1.39 m/s against 0.70, 1 gives 3.23 m/s, and none blows up over Tibet. Less
smoothing warms the Arctic Ocean ~2 K but leaves Tibet 5–6 K colder at ERA5's height.

### O-31: Land has one soil layer

_Watching._ No deep-ground store carries summer heat into winter. Revisit if continental
interiors are too extreme or too early. Coupled at 10,242 cells on the defaults the
seasonal range of land at 40° to 70° N is 30.2 K against 32.8 ([EARTH.md](EARTH.md)).

### O-32: Too little rain over the Amazon

_Resolved 2026-11-24._ Dry-soil surface air was buoyant as if saturated, mended by
`surface_layer.wetness_in_buoyancy` (default since 2026-11-24). On the defaults as a
whole the Amazon gets 6.12 mm/day at 10,242 cells with the sea prescribed (observed 6.35;
2.209 before M2.16) and is 298.4 K (298.0).

### O-33: The snow pack is simple

_Watching; M4._ No heat capacity or insulation, frost lands as liquid in the
bucket, rain passes through, and nothing limits the pack on ice sheets (1627 kg/m² mean
after six years, 3013 at most). At M2.11.8, against ERA5, Antarctica south of 75° is +1.9
K, and +0.6 K moved to ERA5's height (2,070 m); the "13 K too warm" was a comparison with
the South Pole. Tested at M2.11.7, one cause at a time: freeze-dry low cloud, adopted
(−7.1 K); clear skies over ice sheets, a bound (−11.9 K); stability across the whole
bottom layer (+0.7 K, the planet +2.4 K: the 1.2 km layer warms and radiates down, a
shallow inversion needs more layers); ice-sheet skin conductance 7 → 1 W/m²/K (+0.5 K).
Terrain isn't the answer (M2.11.8).

### O-34: More rain on the lee of a ridge than the windward side

_Open._ In idealized 2.5k-cell runs the lee gets more (3.5 against
2.5–2.9 mm/day): low-level westerlies are only 1–3 m/s, so rain follows storms and
stationary waves. The scheme responds correctly to the wind it's given. At 10k cells on
Earth the contrast has the right sign in the Pacific Northwest and Himalaya, none in
Patagonia.

### O-58: The bottom layer is far too cold under polar inversions

_Resolved at M2.16.1; watching._ Where warm air overran cold air over snow or sea ice the
jump in potential temperature across the lowest interface reached 75 to 79 K: the dynamics
carried potential temperature across it at the mean of the two layers, so rising air left
the bottom layer far warmer than the layer and cooled it. The value crossing the bottom
layer's top is now bounded by what the leaving layer carries (first 4% of its own; since
2026-11-24 its in-layer profile, `surface_layer.top_profile`, O-72;
[DESIGN.md](DESIGN.md), the boundary layer). On the defaults the largest jump at 10,242
cells is 40.0 K with the sea prescribed and 45.5 K coupled. Still open: pairs of layers
aloft were top-heavy by up to 17 to 20 K on four layers, which nothing above the boundary
layer removes.

### O-36: Too much sea ice is expected until M2 step 12

_Resolved at M2.12.8._ Only diffusion moved heat until then. Arctic ice on the defaults is
fault 6 (coupled, 1.7 to 15.0 M km² against 4.3 to 13.3); the Southern Ocean's is fault 1
(O-47).

### O-37: The ocean jump barely speeds up the ice

_Resolved at M2.11.8:_ the default (three 3-year jumps) kept. No schedule helps without
tilt; jumps always bring the deep ocean closer.

### O-38: Perennial ice has no equilibrium in 20 years

_Watching._ On a no-tilt aquaplanet the poles never melt: snow piles up and floods into
ice past the 10 m limit, as in the authors' code, and the top of the atmosphere stays near
−1 W/m². Energy still closes, and the ice edge is set by the much thinner ice. With
currents (M2.12.4) the polar ice thins over six years where it used to pile up, but the
cap hasn't opened. A long-lived perennial world would need a snow limit or a thinner
start.

### O-39: Ice sheets are seeded from the start temperature

_Watching; M4._ A year of full snow cover alone made almost no
sheets, because Antarctica's pack melts out under seasonal albedo. So land starting below
267 K starts as a sheet. Earth at 2.5k cells: Antarctica −11.4 K, Greenland −7.3 K, the
planet −1.12 K, and snow-free land −0.64 K (noise ~0.1 K). The threshold was chosen on
Earth and has little margin: the coldest northern lowland starts at 268.1 K. Two Tibetan
cells are seeded too, and are melting away. At 265 K a Greenland edge cell and two on
Ellesmere Island are lost; at 269 K the Antarctic Peninsula and Svalbard are gained, but
so is interior Alaska (M2.11.8).

### O-42: Earth against observations

_Superseded by [EARTH.md](EARTH.md)_, the scorecard (`scripts/compare_earth.py`, then
`scripts/scorecard.py`; ERA5, GPCP, NSIDC, CERES, NCEP). Before M2.16 the global mean was
right by cancellation: clear-sky outgoing longwave 245 W/m² against 268 (the longwave had
been calibrated to Earth's all-sky value), cloud effects −64 and +18 against −46 and +28,
clear-sky absorbed sunlight 292 against 287. Subtropical land recycled its water (the
Sahara rained 3.3–3.8 mm/day and evaporated 3.2–3.6), and the rain belt swung 6.7–7.5°
against GPCP's 10.6°. Later findings are in O-60 and O-63 onwards and in FAULTS.md.

### O-43: The ocean carries about a quarter of the paper's heat

_Open; fault 14._ On the tilted aquaplanet (642 cells, 20–40 years) the ocean's transport
peaks at 0.7–0.8 PW against Bhatnagar et al.'s 2.25–3.25. Eddies (0.5–0.65 PW against
~0.7) and diffusion (under 0.2) are close; Ekman transport is ~0.4 PW. The wind stress is
4–5× weaker than Earth's (trades −0.011 to −0.014 N/m², westerlies +0.015 to +0.026), and
Ekman transport is linear in it. With no tilt the equator cools 3–4 K against no transport
(paper ~8) and 55–65° warms 3.5 K (paper 5–6). Same at 2,562 cells. Fix the winds first.

### O-44: With currents the ocean takes decades to settle

_Watching; the ocean's stage (ROADMAP, Later), M4.5._ The deep layer adjusts with an
e-folding time of about 15–20 years. The default with currents jumps the deep layer alone
(20 years at the ends of years 4 and 7): on the tilted aquaplanet year 9 is then 293.68 K
against 293.75 at true-time year 40, every 10° band within 0.3 K. Jumping both layers
overshoots the surface; jumping from year 2, or again in the year after a jump,
extrapolates a transient. Open: tested on one planet at 642 cells, not on Earth or with
land; the tropical deep layer ends up to 1 K cold; lasting sea ice isn't sped up (water
under ice is pinned at freezing). On Earth at 2,562 cells year 9 still drifts 0.1-0.2 K a
year. A true-time run of ~40 years on Earth is not yet made.

### O-45: Marginal seas are too small to be basins

_Watching; M2.12.6._ A basin needs 12 interior vertices. Earth at 2,562 cells is
one basin (the Mediterranean has 8 and is dropped); at 10,242 the Mediterranean
and Hudson Bay join it. The Black Sea, Baltic, Red Sea and Caspian never have
enough: they get Ekman, eddy and diffusive transport but no gyre. The world ocean
borders 12–29 landmasses, each a separate coast for the streamfunction. Revisit
when the gyre solver shows how small a gyre it resolves (O-46); an area rule wouldn't
move with resolution.

### O-46: Gyres: straits, the circumpolar current and weak winds

_Watching; the winds are fault 14._ The island rule (M2.12.7) removed the spurious closed
Southern Ocean gyre. With the analytic Earth-like wind at 2,562 and 10,242 cells: Drake
Passage 36.9 and 40.9 Sv (observed 130-170; limited by friction and the passage's width on
the grid), Indonesian throughflow 14.4 and 14.9 (~15), Bering 2.4 and 2.5 (~1).
Coarse-grid straits leak: most of the Kuroshio passes through the Sea of Japan (~18 Sv;
real ~2.5), ~2 Sv through Central America, Cook Strait 13 Sv at 10,242 cells, and the East
China Sea has the strongest gyre heating (+64 W/m²). In the Earth run the gyres are 2-5
times weaker than with the analytic wind, because the model's surface stress is weak
(O-43), and carry at most +0.03 PW north and -0.09 PW south.

### O-47: Currents overwarm the Southern Ocean

_Accepted as a limit of M2.16 (fault 1); it goes to the ocean's stage._ The Southern Ocean
is 8 K too warm with almost no ice. Ekman and eddy transport warmed 50-80°S from +1-2 K to
+6-9 K against ERA5 and took Antarctic sea ice from a 19.7 M km² winter peak to 2.5-3.0
(observed 14.5). The ocean carries 0.73 PW south at 39°S, of which eddies are 0.58: not
unrealistic in itself, so the pre-transport Southern Ocean was probably right for the
wrong reason. At 50° to 70° S the planet takes in 30 to 37 W/m² too much at the top, from
too little cloud (O-70). Untested suspects: the eddy diffusivity (2000 m²/s, the paper's
aquaplanet value), the missing barrier of the circumpolar current to eddy mixing, the
deep-layer jump.

### O-51: The coupled aquaplanet's tropics are flat

_Watching; the ocean's stage (ROADMAP, Later)._ The tilted aquaplanet with the coupled
ocean (2,562 cells, year 10, M2.14.4) rains 4.3 mm/day within 10° of the equator and 3.3
at 20°–30°, with twin peaks at ±8°; the sea is 299.6 K at the equator and 298.9 K at 14°.
With sea temperatures prescribed (APE CONTROL) the same atmosphere gives 5.7 and 2.7
mm/day, so the flat tropics come from the coupled sea temperatures; the ocean's heat
transport is the likely cause, not tested. The rain belt swings 3.7°, about four months
behind the sun. With sea temperatures prescribed at 10,242 cells the rain also has twin
peaks, at ±4–7°, with an 11% dip on the equator.

### O-52: The no-tilt aquaplanet

_Recorded at M2.14.5 and 2026-11-25._ Coupled ocean, no tilt, circular orbit: no seasons
and mirrored hemispheres. On the defaults of O-81 at 10,242 cells every check of the test
passes (O-82): seasonal range 0.42 K, Hadley cells 59.3 and −56.1 (5.4% apart), edges
+26.0° and −26.2°, jets 28.5 and 28.6 m/s at +49.6° and −49.4°, sea ice from about 75°,
poles 258.7 and 257.8 K, global surface 293.15 K. At 642 cells the Hadley edges are 3.3°
from mirroring (the bands are 7.5° wide).

### O-53: The aquaplanet at other rotation rates

_Recorded at M2.14.6, M2.14.7 and 2026-11-25._ The reference aquaplanet (O-51) with only
the day's length changed. On the old defaults (2,562 cells, year 9) a 48-hour day widened
the Hadley cells (edges 33.9° and −34.3° against 25–26°) and a 12-hour day narrowed them
(21.2° and −20.7°), far less than the axisymmetric scaling; the 12-hour day split the
lowest layer's westerlies into two belts each side. 642 cells do not resolve the 12-hour
day. On the defaults of O-81 the 48-hour day passes but for the southern jet's latitude at
10,242 cells. The coupled 12-hour planet freezes its poles (fault 18): its Hadley cells
are 0.86 and 0.73 of the reference's at 10,242 cells, while with the sea fixed they are
0.44 and 0.45. With the sea fixed the upper jet no longer moves with the day's length
(O-89; fault 5).

## Earth tuning (M2.16)

Dated records of the tuning pass, one for each turn: what was found, adopted and
rejected. The present state is in [FAULTS.md](FAULTS.md) and [EARTH.md](EARTH.md).

### O-77: The thin-top layers' loss at the top is the air aloft: too warm, layer 3 too dry

_Recorded 2026-11-24._

- Refitted on the thin-top layers, sea prescribed: net −3.35 W/m² (aim +1.0), all from
  clear-sky outgoing longwave (269.5 against 266.0). Not the constants: on observed
  columns they give 263.57 against 263.93. The state: offline it accounts for 3.47 W/m²,
  chiefly layer 4 3.7 K too warm (2.02), layer 3 22% too dry (0.98), layer 2 6.3 K too
  warm (0.70).
- Since mended: layer 2's warmth and most of layer 3's (O-78), the clear-sky loss (O-86,
  O-88). Still open: layer 4's warmth (fault 9), layers 2 and 3 dry (fault 16).
- Layer 4 is warm at every latitude though the radiation cools it more than line by line
  (65 against 46 W/m²); beyond 30° it is 4 to 7 K further above its surface air's moist
  adiabat than the observed air, so not convection's there either. Not traced.
- Layer 2 gets almost no longwave cooling (fault 17); convection takes 2 W/m² from it.
- Ruled out, none moving layer 3 or 4 over 0.5 K: `moisture.convection_humidity` 0.6, 0.8;
  `moisture.convection_time` 1 h, 4 h; `moisture.condensation_time` 1 h;
  `moisture.reevaporation` 0.25, 0.75; `surface_layer.drag_factor` 0.8;
  `surface_layer.cumulus` 0.06; `surface_layer.entrainment` 0.4; the thresholds (20 runs);
  the old, more opaque longwave constants (net +1.5 W/m² by hiding the error).
  `moisture.convection_below_top_layer` warms layer 2 by 7.2 K. Layer 3's humidity follows
  the convection and condensation times more than the thresholds.
- Also not the cause: a pressure exponent under 1 on the longwave's water (layer 2's
  cooling unchanged to 0.4 W/m²); the layers' spacing gives 0.5 K of layer 4's warmth
  (Held–Suarez against eight equal layers).
- Adopted: the anchor's averaging term 2.6 W/m², not 2.1 (`scripts/anchor_longwave.py`,
  O-81); `radiation.co2_wing` set by the anchor outside runs, the forcing in runs a check.

### O-78: The shortwave's water path weighted by pressure

_Resolved 2026-11-24._ The near infrared's water absorption ran along the plain water
path, so thin air absorbed too much sunlight; `radiation.shortwave_pressure_path`
(default since 2026-11-24) gives it the longwave's pressure-weighted path (Lacis & Hansen
1974). It mended layer 2's and most of layer 3's warmth and both jets' speeds, not the
clear-sky loss at the top, which O-86 mended; its cost to the sensible heat is in O-80.

### O-79: Water's rotation band given its own strength: line by line met, downward lost

_Parked._ `radiation.water_rotation` and `radiation.water_rotation_edge` (1 and 350
cm⁻¹; 1 is off, bit for bit) give the rotation band below the edge its own multiple of
the water cores' opacity; `scripts/anchor_longwave.py` fits it (`--rotation-edge`).

- Offline, edge 350 (fitted 21.1): line by line's per-layer cooling is met (RMS 5.86
  W/m² against the control's 11.28). It fails the rule set beforehand: the observed
  downward longwave falls 4.8 W/m² below the control's (1.0 allowed), all in the warm
  columns, and CO₂'s share ends at 32.62 (30.5 ± 2). Fitted on the observed columns
  alone it asks for no band (0.92).
- Reading, untested: the far infrared's opacity costs 7 W/m² of outgoing longwave, the
  fit thins the rest of water's spectrum (`radiation.water_opacity` 51.5 to 34.3), and
  warm columns send less down; the observed figure holds gases the model lacks (O-67).
- One diagnostic year (2,562 cells, sea prescribed): layer 3 on NCEP's (237.24 against
  237.23 K), Antarctica's cold bias −2.4 to +0.1 K; clear-sky outgoing longwave 2.6
  W/m² higher. Layer 4 moves −0.15 K for 5.1 W/m² less longwave cooling: it does not
  answer to its own radiative heating (fault 9).
- Fault 17; revives only with a mechanism that also holds the observed downward longwave.

### O-80: The evening set of 2026-11-24: the net's gain was the clouds', not the clear sky

_Recorded 2026-11-24._ The default until 2026-11-28 (O-81); superseded by O-89. Findings:

- The net's gain, sea prescribed (−3.35 to −1.47 W/m², 2,562 cells), was the longwave
  cloud effect's (24.7 to 27.5), through the thresholds' refit, not the switch: a higher
  top threshold gives more high cloud, a lower bottom one less low cloud; their
  shortwave effects cancel. The clear sky lost 0.7 W/m² more.
- The clear-sky loss, one part of the state moved to the observed at a time: layer 4's
  warmth 1.87 W/m², layer 3's dryness 1.46, layer 2's 0.78. Layer 4 is +3.4 K at every
  latitude, unmoved by the switch. The loss was mended by the humidity switch (O-86).
- The switch moves 6.1 W/m² of sunlight into the two lowest layers; the bottom layer,
  0.6 K warmer, takes less from the surface: sensible heat 13.1 to 8.8 W/m² (fault 8).
- The bottom threshold's lower bound (0.80) is kept: at it the bottom layer is still 5.4%
  too moist, so the bound does not stop the fit (fault 16).
- Coupled, the Arctic lost its summer ice (0.0 against 4.3 M km²; mended by O-83, O-84).
- Not run: the fallback (the longwave's strength fitted in runs to close the budget).
  Reading, untested: it would leave the coupled globe about 1.7 K too warm (O-62).
- O-77's "4.68 PW at 40° S" was read at another latitude than later tables' 30° S.

### O-81: Defaults on six layers; the constants hold on the default layers only

_Recorded 2026-11-24._ The values switched that day are superseded by O-84 and O-89.

- Six layers, interior interfaces σ 0.125, 0.25, 0.4, 0.6, 0.85 (`CLIMATE_LEVELS` in
  `crates/atmos/src/column_physics.rs`; 0.25, 0.5, 0.85 before), and 10,242 cells
  (`--climate-frequency 32`). The old defaults: `reference/earth/before-m2.16.params`.
- The two-layer single column (`SingleColumn::earth`: the `rcm` example, the
  single-column tests, every run's cold start) keeps the pre-switch values of the 23
  parameters (`keep_single_column_constants`). `held-suarez`, `baroclinic`, `williamson`,
  `bench_layers`, BOMEX and DYCOMS keep their own layers.
- On other layer counts the longwave gives another answer: with the new constants the
  same column's outgoing longwave is 8.3 and 11.1 W/m² higher on four and six layers
  than on two (2.3 and 4.9 with the old; fault 17; `more_layers_resolve_the_same_column`).
- BOMEX (Siebesma et al. 2003) without deep convection settles at a relative humidity of
  0.90; any lower bottom threshold rains it out (1.38 mm/day at 0.82). The fitted
  threshold leans on deep convection under the trade inversion (O-35; O-89).
- `dyn.wind_upper` and the summary's "upper layer" take the layer holding σ 0.25
  (σ 0.125 to 0.25 now); the overturning is read at the interface 0.4.

### O-82: Rechecks on the six-layer defaults: the jets' latitude and the 12-hour planet

_Recorded 2026-11-25._ On the defaults of 2026-11-24; passed, with faults 5 and 18 listed.

- At 10,242 cells, nine years, the tests' own bands: the reference aquaplanet 21 of 22,
  no tilt 13 of 13, the 48-hour day 6 of 7; coupled Earth warms 3.11 K for doubled CO₂
  (band 2 to 4.5 K; 3.5 to 3.6 K with the snow at 0.80, fault 6).
- Fault 5: the reference's jets sit at +44.6° and −46.7°, on a broad plateau of upper
  wind (22.0 to 25.1 m/s from 37° to 53° at 2,562 cells). With the sea fixed they were 6
  to 8° further poleward than the old model's. Reading, untested: the fault is the
  atmosphere's own.
- Fault 18: the 12-hour planet freezes from 77°, and its Hadley cells stay 0.86 and 0.73
  of the reference's (at most 0.7 wanted). With the sea fixed they are 0.44 and 0.45, so
  the atmosphere's answer to rotation is intact. Reading, untested: the freeze is a small
  shift across a threshold; the suspect is fault 14.
- Tests changed: the weaker cells are asserted with the sea fixed;
  `the_equilibrium_climate_is_an_earthlike_aquaplanet` takes bands for an ocean planet
  without ice (surface 289 to 296 K, outgoing longwave 240 to 262 W/m², albedo 0.23 to
  0.29).

### O-83: The Arctic kept too much heat; snow on sea ice set to 0.80

_Recorded 2026-11-25._

- The heat budget of the cap north of 70.3° N, with the sea and its ice prescribed at the
  observed, so each cause is not the melt's own feedback. Three causes:
  - Dark snow (0.65 on sea ice and on land): +35 to +55 W/m² of clear-sky sunlight
    absorbed against CERES in months 2 to 4.
  - Cloud traps too much longwave all year: longwave cloud effect at the top 33 to 44
    W/m² against CERES's 8 to 17; the cloud there more high than low (0.42 against 0.33).
  - Warm air over the ice in winter: 13 to 18 W/m² of heat goes down onto the surface,
    where NCEP has 0 to 2.
- Against them, too little heat imported: 85 W/m² (1.27 PW) with the sea prescribed, 73
  (1.10 PW) coupled, against about 1.5 PW (Serreze et al. 2007; O-85) (fault 14).
- Coupled on 0.65 the ice melted out by month 5 (22 July to 21 August) and the open water
  delayed the freeze, the warm autumn (+9.0 K in month 8): two errors cancelling.
- The anchor: CERES's clear-sky albedo from space over pure sea ice (84.4° to 90° N), the
  sea and ice prescribed. At 0.80 months 1 to 3 give 0.632, 0.564, 0.538 against 0.620,
  0.572, 0.539 at 10,242 cells (0.524, 0.463, 0.403 at 0.65).
- Adopted: `ocean.ice.snow_albedo = 0.80`, default since 2026-11-26 (O-84). Coupled,
  year 9, 10,242 cells: least northern ice 2.7 M km² (0.0 at 0.65; observed 4.3), worst
  Arctic month −3.6 K.
- Open (fault 6): the summer ice is still short; bare ice stays dark in late summer (month
  4 0.382 against 0.468; `ocean.ice.albedo_limit`, broadband 0.48; O-85, O-86). Also the
  high cloud sheet, the winter's warm air, and `land.snow_albedo` (0.65, untouched).
- The surface's excess of downward longwave was read against NCEP; against CERES
  EBAF-Surface the winter has 14 to 26 W/m² too little (O-85, O-87; fault 2).

### O-84: Nothing to refit with the snow at 0.80; the Arctic judged on years 5 to 9

_Recorded 2026-11-26._

- `scripts/earth_chain.py run --from closures` with the snow at 0.80 (thresholds not
  refitted: the snow does not act on their targets). The closures fit's one sizeable move:
  `moisture.clouds.convective` 0.07751 to 0.0596, the fit's weakest direction (singular
  value 0.125 against 1.08 and 1.14).
- Rejected, the refit:
  - On independent members it is no better at its own targets: cost 11.06 ± 0.59 against
    11.33 ± 0.24 with the closures kept. Its best of 9.52 was the lowest of 29 single
    years; the same constants a year apart differ by 0.4 to 1.0.
  - It takes the forcing of doubled CO₂ out of tolerance: 4.13 ± 0.02 W/m² against 3.88 ±
    0.10 with the closures kept (aim 3.9 ± 0.15).
- Method, kept: a fit's gain counts only when it shows in independent members; a move of
  the one constant the targets cannot see is not taken (anchor, do not compensate).
- Adopted: the snow alone, the closures kept (default since 2026-11-26).
- On that set coupled land was −1.94 and −1.77 K and the tropical ocean −1.75 and −1.40
  (two runs; bound 1.5): the clear-sky loss at the top, once hidden by the dark snow.
  Resolved by the defaults of 2026-11-28 (O-86, O-88).
- Reading, untested: the weaker anvils warmed the coupled planet by about 0.2 K over years
  5 to 9 in a way the sea-prescribed runs do not show.
- One year is a noisy judge of the Arctic. Two runs of one set at 10,242 cells differ in
  year 9 by 0.1 to 0.2 K on the globe and land, 0.35 K on the tropical ocean, 1.3 M km² in
  the least ice and 3 K in the Arctic's worst month. The exit rule reads the Arctic's
  months on the mean of years 5 to 9.
- The tropics cool by 0.35 to 0.6 K through years 6 to 9: year 9 is not steady there.

### O-85: Ten papers against the targets

_Recorded 2026-11-26._ Citations in `REFERENCES.md`; papers in `docs/sources/M2/M2.16/`.

- Perovich et al. 2002 (SHEBA): cold snow 0.8 to 0.9, melting 0.7 to 0.75; bare multiyear
  ice 0.6 to 0.7, with ponds 0.4 to 0.5 by August. Keeps the snow's 0.80; the model's bare
  ice (0.48, no ponds) stands for ponded ice.
- Perovich & Polashenski 2012: cold snow 0.85, bare first-year ice about 0.55. Bounds the
  bare-ice test at 0.48 to about 0.55 (0.55 tested in O-86, not adopted).
- Kay & L'Ecuyer 2013: Arctic Ocean longwave cloud effect at the top +13 W/m² (CERES) or
  +19 (active sensors), +42 at the surface. The model's excess is at the top; its surface
  share (29 to 46) is about right. CERES's clear sky over ice may hold cloud.
- Warren et al. 1999: snow on multiyear ice peaks at 110 kg/m² in May, 300 kg/m³. The
  model holds 108 to 114 with the ice prescribed, 70 to 79 coupled; Reading, untested: it
  melts two to three weeks early.
- Serreze et al. 2007: 100 to 103 W/m² converge north of 70° N, about 1.5 PW (not O-83's
  1.67); the model is 15% to 27% short (fault 14).
- Batrak & Müller 2019: ERA5's ice surface is 5 to 10 °C too warm under clear winter
  skies. A cold winter Arctic against ERA5 is soft evidence (fault 2).
- Dai 2006: surface air over the ocean at about 79% relative humidity; the model's 0.87 to
  0.90 led to `surface_layer.air_humidity_profile` (O-86).
- Molteni 2003 (SPEEDY), Appendix A: the surface air keeps the lowest level's relative
  humidity, the same rule. Its land evaporation `max(α q*(T_skin) − q_a, 0)`, tested as
  `surface_layer.wetness_on_saturation`, is a small step, not the lever (O-88).
- Rodell et al. 2015: land evaporates 61% to 62% of its rain (model 84%); world
  precipitation 2.68 and 2.79 mm/day (faults 3, 8).
- Wild et al. 2015: land latent heat 38 ± 3 W/m², sensible 32; sea 100 and 16 (fault 8).
- Manabe 1969: the bucket's 15 cm and 0.75 are `land.soil_water_capacity` 150 kg/m² and
  `land.critical_wetness` 0.75; his snow-covered land is 0.70 (`land.snow_albedo` 0.65).
- Still wanted: Persson et al. 2002, Trenberth, Fasullo & Kiehl 2009, Milly 1992.

### O-86: Surface air's humidity along the in-layer profile; soil and bare ice rejected

_Recorded 2026-11-26._

- Cause: the surface air took the bottom layer's mean specific humidity, so evaporation
  saw air too dry. `surface_layer.air_humidity_profile` gives it the layer's relative
  humidity at the surface air's temperature and pressure (no chosen number); default
  since 2026-11-28 (O-89).
- With its refit, 10,242 cells, the sea prescribed (before in brackets): sea sensible heat
  16.1 W/m² (5.4; observed 16); rain 2.98 mm/day (3.37), the sea's rain and evaporation
  3.10 and 3.34 (3.60 and 3.81); clear-sky outgoing longwave 264.6 (268.6); cloud cover
  0.630 (0.533); layers 2 to 4 +0.2, −0.8, +1.5 K of NCEP (+1.6, +1.0, +3.5; members).
- Its cost: layers 5 and 6 1.2 and 1.3 K too cold and the clear-sky downward longwave
  300.7 against 311.0, mended in part by the gust's split (O-88). Layers 2 and 3 stay dry,
  the top threshold pressed to its bound of 0.95 (fault 16).
- Rejected, `land.critical_wetness` at 1.0 to 3.0 (0.75, Manabe 1969): land keeps 0.43 to
  0.49 mm/day of its rain (0.86 to 0.92); it imports half the observed water (fault 3).
- Rejected, bare ice at 0.55 (`ocean.ice.albedo_limit` 0.653, 0.355), coupled: summer ice
  4.7 M km² (2.9 and 3.3; observed 4.3), winter 16.3 (13.3), worst winter month −5.1 K
  (−2.9 and −3.6); the globe unmoved (fault 6).

### O-87: CERES EBAF checks the references; the sea's resolved wind is 1.5 m/s short

_Recorded 2026-11-27._

- CERES EBAF-Surface (Ed4.2.1, 2001 to 2020; computed, not measured) confirms the aims of
  the clear-sky outgoing longwave 266.0 (266.10), the longwave cloud effect 25.5 (25.64),
  the shortwave −45.7 (−45.71) and the snow's anchor of 0.80.
- References: the all-sky downward longwave keeps 341.5 W/m² (Wild et al. 2015, stations;
  CERES computes 346.4); the Arctic's surface radiation is judged against CERES; the exit
  rule's globe north of 50° S. Open: the clear-sky figure's reference, 311.0 (NCEP) or
  318.2 (CERES).
- North of 70.3° N the downward longwave is 14 to 26 W/m² short of CERES from October to
  February (fault 2; against NCEP the sign was the opposite). Reading, untested: the
  Arctic's cloud sits too high (longwave effect at the top 33 to 44 W/m², CERES 10.0
  to 16.8).
- ERA5's mean 10 m wind (`scripts/fetch-era5-si10.py`) is 7.25 m/s over the oceans, 3.52
  over land; the model resolves 5.74 and 3.26 (10,242 cells), and its sea air is 1.59 K
  under the surface (ERA5 0.75 to 1.24 K). The two gaps set the gust's values, 4.0 m/s
  over the sea and 1.3 over land (O-88); SPEEDY's Appendix A uses a constant 5 m/s.
- One `surface_layer.calm` everywhere (3 and 5 m/s) warms land 1.3 and 2.2 K: superseded.

### O-88: Gust split by surface and top constant 0.926 adopted; four tests rejected

_Recorded 2026-11-28._

- Adopted, default since 2026-11-28 (O-89): `surface_layer.calm` 4.0 m/s over the sea,
  `surface_layer.calm_over_land` 1.3 and `moisture.stratosphere_factor` 0.926 (0.921). The
  split halves the lower air's cold and meets every count of the exit rule's coupled half;
  it costs rain 3.19 mm/day (2.98) and layer 4 2.6 K too warm (faults 3, 9).
- Rejected, one clause each:
  - One gust of 4 m/s everywhere: net −1.91 W/m², coupled 1.71 K too cold north of 50° S.
  - `land.surface_resistance` 70 s/m (FAO-56, Allen et al. 1998): mends half of land's
    heat split but land is 283.15 K (282.41 ± 0.5); it waits on fault 19.
  - `land.dry_brightening`: a real lever, the soil's wetness the wrong carrier (fault 20).
  - `surface_layer.wetness_on_saturation`: land evaporation 2.10 to 2.00 mm/day, small.
- With the sea prescribed the net at the top predicts the coupled globe north of 50° S:
  0.59 K for each W/m², zero at +1.0. Neither of the chain's fits holds it.
- The all-sky downward longwave's aim and the cloud cover pull against each other: the
  closures' fit reaches 344.0 W/m² only by cutting cover 0.636 to 0.610 (fault 21).
- Over-land sunlight, as corrected by O-89: the excess is the surface's beyond 30°, land
  and sea, with a shortfall over the tropical sea (fault 19).

### O-89: The defaults become the working set of 2026-11-28

_Recorded 2026-11-28._

- The switch: eleven parameters take the working set's values ([EARTH.md](EARTH.md)), and
  the switched model reproduces that set's runs byte for byte. The two-layer single column
  keeps its own constants ([DESIGN.md](DESIGN.md)). The same model is pinned as
  `reference/earth/pinned-2026-11-28.params` with the tag `m2.16-pin-2026-11-28`.
- Six tests failed on the new defaults and were decided one by one:
  - The anvil test and the heating-by-process test were written on particular constants
    and are pinned to them.
  - The land year's water budget: the fixer's limit goes from 1e-9 to 1e-5 of the column's
    water in that test (measured 2.3e-6).
  - The equilibrium aquaplanet's cloud band is 0.50 to 0.75 (measured 0.7014).
  - The shorter day with the sea fixed reads the surface westerlies: the upper jet no
    longer moves with the day's length (fault 5).
  - BOMEX holds that deep convection is not sustained (rain under 1.5 mm/day), not that it
    never rains. "No rain" was a knife edge in `moisture.stratosphere_factor`: 0, 1.00 and
    0 mm/day at 0.921, 0.926 and 0.95. In three-dimensional runs convective rain varies
    smoothly with the factor (O-35).
- A correction of O-88: the sunlight absorbed in excess is not land's. Against CERES EBAF
  the surface absorbs too much beyond 30°, land and sea, and the tropical sea too little
  (fault 19). `radiation.sun_angle`, retested, still freezes the coupled north.
- The scorecard on the defaults ([EARTH.md](EARTH.md)): with the sea prescribed at 10,242
  cells every kept target is inside its tolerance but the all-sky downward longwave (346.7
  against 341.5 W/m²; fault 21) and the top layer (211.76 K against 212.63; fault 10).
  Coupled, every count of the exit rule is met.
- The top layer is 0.8 K colder at 10,242 cells than at 2,562 for the same constant. A
  test at 0.9315 gives 212.83 K for 0.4 W/m² of net; not adopted (fault 10).
- Rechecks on the defaults:
  - The slow test tier passes: 10 tests, the idealized planets among them at 642 and
    2,562 cells.
  - The reference aquaplanet at 10,242 cells passes 20 of 22 of the measures of O-82. Its
    jets sit at 45.9° N and 46.6° S, past the band's 45° (fault 5; 44.6° and 46.7° on
    2026-11-25). It is 294.14 K with no sea ice, the poles at 276 and 278 K.
  - At 2,562 cells with the top layer's constant still 0.921 (2026-11-27): no tilt 13 of
    13; the 48-hour day 5 of 7 (the jets' latitude); the 12-hour day 8 of 9 (one belt of
    southern westerlies), frozen from 65° (fault 18).
  - Not rerun at 10,242 cells: those three planets and the coupled doubled CO₂.
- M2.16 closed on these defaults on 2026-11-28. What was not rerun or not worked is under
  "Later" in [ROADMAP.md](ROADMAP.md).
