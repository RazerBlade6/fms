# Observations

Known limitations, measured quirks and ideas we've chosen not to act on yet.
Scheduled work is in [ROADMAP.md](ROADMAP.md).

Each entry says what we saw, why it's acceptable and when to revisit, in a few
lines. Numbers never change, because code comments cite them. A resolved entry
shrinks to one line.

## Grid and numerics

### O-1: Operator errors peak at the 12 pentagons
*Accepted.* TRiSK reconstruction, Perot, vorticity, divergence, Laplacian
and kinetic energy converge in RMS, but their maxima (1–6%) stay fixed at or next
to the pentagons, as in Peixoto 2016. Williamson 2 shows ±1.5 m dipoles on a 3 km
depth after 5 days. The risk is grid imprinting in long runs. If visible:
Heikes–Randall optimization or Peixoto's corrected weights.

Held–Suarez, pattern with the grid's symmetry that two halves of the run share (M2.14.2):
- 2,562 cells, four layers, 6,000 days: surface pressure 0.13 hPa (peaks 0.5; weather's
  s.d. 4.1), lowest-layer temperature 0.07 K (peaks 0.24; s.d. 3.4). A wavenumber-2
  pattern in mid-latitudes, not marks on the pentagons.
- 2,562 cells, two layers, 6,000 days: temperature 0.03 K; surface pressure not above
  the noise.
- 10,242 cells, four layers, 4,000 days: nothing above the noise (about 0.1 hPa and
  0.05 K).
- Cell winds show ±0.2–0.4 m/s marks on the pentagons' neighbours at both resolutions.
  Perot reconstruction of a purely zonal flow with the run's mean wind gives the same
  marks, so they come from the reconstruction, which also feeds the surface fluxes in
  `run`.

No-tilt aquaplanet, same measure (M2.14.5):
- 2,562 cells, coupled ocean, 9 years: rain 0.08 mm/day (worst cells 0.6, where the
  rain is 4–5; weather's s.d. 9.6). A wavenumber-2 row of dry and wet spots along the
  equator, the dry ones at or just west of the four equatorial pentagons. Evaporation
  not above the noise. Surface temperature 0.17 K, up to 1.1 K at the sea-ice edge
  (±70°), which follows the rows of cells.
- 2,562 cells, sea temperatures prescribed, 12 years: rain 0.09 mm/day (worst cells
  0.5, where the rain is 5.7), the same pattern; evaporation 0.04 mm/day.
- 10,242 cells, sea temperatures prescribed, 6 years: rain and evaporation not above
  the noise (below about 0.05 mm/day).
- Surface pressure (0.12–0.19 hPa) and lowest-layer temperature (0.03–0.09 K) are as
  in Held–Suarez.

At 2,562 cells the rain's pattern is about 2% of tropical rain overall and 10% at the
worst cells, far below what land does; no fix. Revisit if a default grid coarser than
2,562 cells or aquaplanet rain maps come to matter.

### O-2: Cell sizes vary by up to 1.76×
*Watching.* Largest over smallest is 1.46 at 20k cells and 1.76 at 1.6M, costing
~17% of the maximum `dt`. Revisit if `dt` is the bottleneck: density-weighted Lloyd
or spring dynamics.

### O-3: Grid frequencies need small prime factors
*Accepted.* Multilevel Lloyd refines by primes ≤ 7; others fall back to plain
Lloyd, O(f²) iterations. We choose the frequencies, and the UI should only offer
good ones.

### O-4: Terrain cells are assigned whole to climate cells
*Accepted.* A climate cell's child area is within ±25% of its own. Global sums
stay exact and smooth means are accurate. Exact overlap only matters if per-cell
conservation does.

### O-17: Zig-zag vertex modes limit explicit hyperdiffusion
*Accepted.* The vertex Laplacian reaches 3.7× the cell one, so those modes set the
stable strength. ∇⁸ would leave the 2–4 cell scales almost undamped, so we use ∇⁴.
The TRiSK vector Laplacian also doesn't converge pointwise (~12% RMS rotational).
Revisit if eddies look too damped: implicit diffusion, or filter the vertex modes.

### O-28: More than two layers make the vertical modes non-normal
*Accepted.* The arithmetic interface θ makes the gravity-wave matrix non-symmetric
(0.4% for three layers, 2% for five), so the solver decomposes the general matrix.
Eigenvalues stay real and energy is conserved. Revisit if modes misbehave with many
layers: Arakawa & Suarez's weighted interface θ.

### O-40: The pinned climate hash doesn't see convection's reference
*Accepted.* `a_world_without_land_is_the_aquaplanet_bit_for_bit` (5 days, 642 cells)
is unchanged by adding 1 mK to every `lift` result. It guards dynamics, radiation
and the in-layer profile. Changes to `lift` need their own check.

### O-41: `KineticHeating::rate` uses a parallel float sum
*Scheduled: M4.1.* Above 4,096 edges its result can depend on how rayon splits. It
only feeds the `dissipation` diagnostic.

## Planet and tooling

### O-5: Kepler's third law is not enforced
*Accepted.* Year length and semi-major axis are independent, for fantasy worlds. If
realism is wanted: an optional star mass.

### O-6: The equation of time is ignored
*Accepted.* Irrelevant for climate (about ±16 min on Earth).

### O-7: Daily-mean insolation uses one orbital state per day
*Accepted.* Negligible for any year of at least 20 days.

### O-9: Vector fields render as arrows only
*Watching.* Streamlines read better for large-scale circulation. Revisit if
general-circulation images are hard to read.

### O-10: Field names must be `'static` strings
*Scheduled: M4.2.* Switch `FieldSpec::name` to `Cow<'static, str>` so saves can keep
unknown fields.

## Performance

### O-8: Scheduler overhead is ~119 µs per step
*Parked.* 20 trivial systems in 2 stages. `fms-climate run` steps the model directly,
not through the scheduler, so this is no part of its step (checked at M2.15); it
matters once the model's systems run through the scheduler. Options: cache stage
plans, or run tiny stages serially.

### O-12: Shallow-water steps are overhead-bound
*Resolved at M2.15.3 and M2.15.5* for the layered core: one parallel region per phase
with the layers as tasks, and operators fused into fewer passes
([BENCHMARKS.md](BENCHMARKS.md)).

### O-13: Semi-implicit steps are long but expensive
*Partly resolved at M2.15.6; the rest parked.* An iteration costs less than half what
it did (4 passes instead of 9, the operator from a stencil), and the solves are 10% of
a step at 2,562 cells and 14% at 20,252 (1.99 of 14.09 ms). The iteration count is unchanged: 22 a solve
in the external mode, which runs on one thread and sets the solves' wall time. An
extrapolated first guess raised it. Left: multigrid or Chebyshev preconditioning (a
large change for a tenth of a step), a looser tolerance (changes results). Size the
step from a design maximum wind: flows accelerate, and Williamson 5 blew up otherwise.
*2026-11-20 (M2.15.14):* a tolerance of 1e-6 was tried and is now the default of
`fms-climate run`, `baroclinic` and `held-suarez` (`--solver-tolerance`; the library's
stays 1e-8). Solves take 7.0 iterations instead of 10.5 at 2,562 cells, the Helmholtz
phase 28.9 s instead of 40.8 s of a nine-year run (3.1%), and two yardstick trials
stand out on 2 of 42 scalars and 0 of 91 patterns together, within the members' own
([BENCHMARKS.md](BENCHMARKS.md)). It was judged on the climate run only. *Decided
2026-11-22:* 1e-6 stays the default of `baroclinic` and `held-suarez` too, and their
results at it are the reference from now on; revisit if a tighter tolerance is wanted.

### O-29: The layered core is ~12% slower than the two-layer one
*Resolved at M2.15.4:* nothing is allocated in a step. Allocation was 1.5% of the CPU
time and removing it was worth 1 to 2%.

### O-49: Ocean transport is about 5% of a step
*Recorded at M2.13.3.* Earth at 2,562 cells, 4 threads, background priority: transport 4.8% of run time, surface heat and ice 0.8%; advection needs 1 sub-step per call. 90-day runs (3,780 steps): 94.0 s and 102.5 s with transport every step, 97.9 s and 97.3 s every 5 steps, 91.8 s daily. The expected saving of about 4% is within the run-to-run noise; surface temperature after 90 days is 285.52, 285.53, 285.54 K. Longer intervals than the radiation's buy almost nothing. At 20,252 cells after M2.15 it is 1.25 ms of a 14.09 ms step (9%): the gyres' solve is 94% of it, half of that the ILU preconditioner on one thread. A parallel preconditioner would change the iteration counts.

### O-54: `fms-climate run` spends 40–45% of its CPU time in the kernel
*Resolved at M2.15* ([BENCHMARKS.md](BENCHMARKS.md)). The kernel time was the thread
pool's idle workers yielding, sleeping and being woken between a step's many short
parallel regions (72% of the CPU time on 15 threads at 2,562 cells, 35% at 20,252).
The step has fewer regions, a small grid takes 10 threads, and on a large grid the
idle threads spin instead of sleeping (context switches at 20,252 cells: 323 million
a year to 25 million). Left: with every core spinning, a step's serial stretches run
10 to 25% slower, on whichever core took the step; macOS can't pin a thread to a core. A
higher quality-of-service class for the thread that runs the loop brings those
stretches back to one-thread speed but is worth 1% of a step (M2.15.10): not adopted.

### O-55: The default grid runs at 0.57 of speed 1
*Parked.* After the trades of M2.15.12 to 15.17 the default grid runs at 0.88 of speed 1
(109 steps/s, 2026-11-22). Before them: 71 steps/s at 20,252 cells against 124 for speed 1 ([BENCHMARKS.md](BENCHMARKS.md)). One thread needs 78 ms a step and 15 cores are worth 5.9 threads (the dynamics' phases gain 3 to 5 times, the column physics 10); speed 3 at 2,562 cells is out of reach for the same reason (10.3 ms on one thread against 0.79). Options: the rounding-level solver changes listed in BENCHMARKS.md (2 to 5%), a parallel preconditioner for the gyres, and trading accuracy (a longer radiation interval, lagged physics), which this pass did not do. A higher thread priority for the loop's thread was measured at 1% (M2.15.10) and not adopted.

### O-56: A time step sized for 100 m/s blows up at 10,242 cells
*Parked (M2.15.12; diagnosed 2026-11-21).* `fms-climate run --max-wind 100` lengthens
the step: 2,469 s against 2,057 s at 2,562 cells, 1,200 s against 993 s at 10,242. At
2,562 cells it ran 12% faster and was borderline on accuracy
([BENCHMARKS.md](BENCHMARKS.md)). At 10,242 cells the run blew up on day 2138.57
(year 6, early November): the bottom layer's potential temperature went to −78.6 K at
cell 1589 (56.81° N, 91.93° W, the south-west shore of Hudson Bay). The wind was not
the cause (largest 111.3 m/s against a limit of 166.7).

The run was repeated with every step of the last nine days traced around the cell
(`output/m2.15/w100-blowup/`). What it shows:

- Over the last day the bottom layer over snow-covered sea ice and land cooled to
  217–222 K while the layer above it (500–850 hPa) warmed to 299 K as warm air moved in
  from the south-west: a jump of 77 K in potential temperature between the two lowest
  layers, about 50 K in temperature. Two days earlier the jump was 40–50 K.
- From the step the jump passed about 65 K, the bottom layer's potential temperature
  and the surface pressure of four neighbouring cells swung in a sawtooth, opposite in
  sign from one step to the next and from one cell to its neighbour, growing by about
  1.2 a step until the state failed 45 steps (15 h) later.
- This is the semi-implicit split's own stability condition (Simmons, Hoskins &
  Burridge 1978; see `layered_si`'s module documentation): the reference state must be
  at least about half as stably stratified as the column. The reference is isothermal
  at 300 K, a jump of 29.7 K between the two lowest layers. The step's arithmetic for
  one column and the grid's shortest wave, with the time filter and the hyperdiffusion,
  is neutral up to a jump of about 63 K and grows beyond it:

  | Jump | 993 s step | 1,200 s step |
  | --- | --- | --- |
  | 62 K | decays | decays |
  | 66 K | 1.024 a step (e-folding 11.6 h) | 1.048 (7.1 h) |
  | 70 K | 1.057 (4.9 h) | 1.089 (3.9 h) |
  | 76 K | 1.100 (2.9 h) | 1.142 (2.5 h) |
  | 80 K | 1.126 (2.3 h) | 1.175 (2.1 h) |

  The growth the trace shows (1.19 a step at a jump of 78 K) matches (1.16).

That arithmetic says the default step should grow too (about two thirds as fast), and
**the unchanged model shows it does not.** A nine-year run of the unchanged model at
10,242 cells with the jump recorded every step (`output/m2.15/jump-probe-120/`)
reaches the same inversions: a largest jump of 78.6 K, over 70 K in seven of the nine
years, 143 cells over 63 K at some time (north-east Siberia, the Greenland Sea, the
Chukchi Sea, Hudson Bay) for 4,579 steps in all, the longest unbroken spell 32 h, and
the layers above near neutral or top-heavy in most of the strongest cases, as in the
failed run. Through all of it the sawtooth in the bottom layer never passes 0.25 K
(median 0.008 K), where the arithmetic would give growth of up to ×470 over an
episode. So there is a real limit on the step between 993 s and 1,200 s for these
columns, which the one-column arithmetic gets wrong: it explains the form of the
failure and its rate at 1,200 s, not where the limit lies. The default step's margin
below that limit is under 21% and otherwise unknown; the limit depends on the step
through c²Δt²/Δx², which the design wind holds the same on every grid.

What would remove it: a reference state with a stronger jump at the lowest interface
(the threshold is about twice the reference's), or a floor on the exchange between the
surface layer and the layer above so the inversion cannot grow to 77 K (a temperature
inversion of 50 K is itself far beyond observed ones, 10–25 K; in the unchanged model
the bottom layer falls to 211 K in potential temperature over the Greenland Sea in late
November: O-58). A second, smaller
effect seen in the same columns: the 500–850 hPa layer became warmer in potential
temperature than the layer above it by up to 6 K, which nothing in the physics removes
(convection starts from a surface parcel). The unchanged model has such pairs of layers
somewhere in 99% of its steps (up to 98 at once, the largest 21 K) without harm, though
the same arithmetic gives growth for them too (1.03 to 1.11 a step for 2 to 8 K).

*Decided 2026-11-21:* no change to the dynamics. The reference state stays isothermal
at 300 K and the default design wind stays 120 m/s, at which the model is stable
through the strongest inversions it makes; the longer step of M2.15.12 stays rejected.
The inversions themselves are O-58. Revisit the reference state only if a longer step
is wanted again or a run at the default step shows this sawtooth.

*2026-11-22:* a run at the default step has now failed the same way. The final code
at 10,242 cells with the physics on every step (`closeout-10242-p0-b`) blew up at day
2131.86 of year 6, at cell 8637 (58.8° N 86.7° W, south-west Hudson Bay). Nine
continuations from a state 13 days earlier gave one failure, two with a sawtooth
(0.91 K and 2.03 K) and the rest none, and no setting explains which: the default step
is at the edge of the instability in these columns, and a run trips it by chance. Nine-year
runs at 10,242 cells and the default step: the 15.9 model 8 of 8 ran, the branch's code
5 of 6; one failure in so few runs does not show that the branch fails more often. The
material is in `output/m2.15/default-step-blowup/` and the account in
[BENCHMARKS.md](BENCHMARKS.md) (the 15.17 close-out). This is the condition the decision
named for revisiting; the decision of 2026-11-21 stands until the user decides again.

*Decided 2026-11-22:* still no change to the dynamics or the step. The cold bottom layer
(O-58) is the first item of M2.16, since it removes the columns that set this off. Until
then a nine-year run at 10,242 cells can fail this way by chance. If it still shows once
O-58 is fixed, the reference state or a shorter step is next.

### O-14: The undamped core collapses to the grid scale
*Resolved at M2.6* by ∇⁴ hyperdiffusion and blow-up detection.

### O-15: Baroclinic growth is ~75% of local theory
*Accepted.* 0.78–0.83 /day against 1.10 from local QG theory, which is an upper bound
that ignores meridional structure (a factor of about 0.73). Tests check 0.6–1.0 of it.
A sharper check needs the spherical eigenvalue problem.

### O-16: No sponge layer
*Accepted.* There was no room for one on two layers, and the four-layer climate
hasn't been checked for a need. Revisit with more levels.

### O-18: Two layers have no surface wind
*Resolved at M2.10.1* by the thin bottom layer and a diagnosed 10 m wind.

### O-26: Strong easterlies aloft at the equator
*Watching.* About 26 m/s on the two-layer aquaplanet (Earth ~5), likely from no
convective momentum transport. Doesn't visibly affect rain or temperature. Revisit if
equatorial winds matter (M2.16).

### O-50: Held–Suarez overturning depends on the layers
*Watching; M2.14.* On 2,562 cells, days 200–500, streamfunction at σ 0.5 (10⁹ kg/s):
- Two layers: Hadley cells 24, edges at 36°; Ferrel cells 27, as strong as the Hadley
  cells; jets at 50°.
- Four layers (σ 0.25/0.5/0.85): Hadley 51–58, edges at 23–24°; Ferrel 31; jets at
  42–43°. The Hadley cell is shallow, peaking near 110 at σ 0.85 and reversing weakly
  above σ 0.25.
- No polar cell clears the 3% floor in either.
- Held & Suarez 1994 prints no streamfunction. Walker & Schneider 2006 (a dry model with
  similar but not identical forcing, Fig. 3, Earth's rotation): Hadley about 60 and
  Ferrel about 50 (10⁹ kg/s), Hadley cell to about 32°, strongest near σ 0.75.
- Ours, four layers at 10,242 cells: Hadley 62–64 at σ 0.5, Ferrel 37–39, edge at 24°.
  Two layers at 2,562 cells: Hadley 23, Ferrel 26–27, edge at 36°.
- The Hadley-edge assertions rest on the moist four-layer runs of M2.14.4–7.

## Radiation and energy

### O-19: Radiation is calibrated, not resolved
*Accepted.* Effective values set against Earth's global-mean column: CO₂ band growth 30
cm⁻¹ (spectroscopic ~10), in-layer lapse rate 6.5 K/km, the single column's 4.4 K/km,
a two-region k-distribution, a Rayleigh sheet that doesn't scale with column mass, and
vapour pressure capped at a quarter of air pressure. Gives 3.6 W/m² and 2.4 K per CO₂
doubling. Revisit if worlds far from Earth must be quantitatively right: correlated-k
from line-by-line spectra, and Rayleigh scaled with mass.

### O-20: No cloud or ice feedbacks yet
*Resolved:* clouds at M2.9, land snow at M2.10.2.5, sea-ice albedo at M2.11.5.

### O-21: Dissipated kinetic energy leaks out of the planet
*Resolved at M2.10.1:* it returns as heat, and the top of the atmosphere balances.

### O-27: Shortwave water absorption depends on the layering
*Resolved at M2.10.1* by the two-band adding method on the cumulative path.

### O-48: Budget-test energy residual moves with the radiation interval
*Watching; M2.16, else a step after M2.* The 45-day energy-closure tests on 642 cells leave -0.05 to -0.11 W/m²
depending on how often radiation runs (Ekman test, 21 steps a day: -0.089, -0.111,
-0.071, -0.050 for every 1, 2, 3, 6 steps), with no trend. Cause not found. A year of
Earth at 2,562 cells leaves +0.007. The test limit was raised from 0.1 to 0.15 at M2.13.2. Tuning (M2.16) may resolve it; if not, it goes to a dedicated step after M2.

## Moisture and clouds

### O-22: The subtropics rain out their own evaporation
*Improved at M2.10.1; rest at M2.16.* At fixed APE CONTROL SSTs, 25° rains 2.5–2.9
mm/day (Earth ~2). The circulation sets it, not the boundary layer: evaporation minus
rain stays 1.2–1.4 mm/day in every experiment, the Hadley cell ends near 25°, and eddies
carry water poleward across 15° at ¾ of the cell's return flow. Independent of
resolution. Start with Hadley width and the tropical eddy moisture flux.

### O-24: The water cycle is too strong
*Scheduled: M2.16.* The aquaplanet evaporates ~4.7 mm/day (Earth ~2.7–3). Downward
longwave at the surface rises ~8 W/m²/K (models ~6), mostly the window continuum.
Options: a radiation sublayer in the boundary layer, or recalibrating the continuum.

### O-25: Clouds are calibrated from layer-mean humidity
*Accepted.* Bounds, albedos and emissivities are tuned to Earth-like cover (~0.62) and
cloud effects (−70, +19 W/m²); the longwave effect is below Earth's +28. Cover is very
sensitive to the formula, so cloud feedback isn't a prediction. Revisit if the response
to CO₂ matters or M2.16 shows the pattern off; low stratocumulus would come first.

### O-35: The column cases find two gaps at the inversion
*Accepted; kept as ignored tests (`cargo gaps`).* BOMEX rains 11.8 mm/day (observed
none) because Betts–Miller has no inhibition; this may be part of O-22. DYCOMS entrains
41 mm/s against 3.8–5.9 from large-eddy runs, and has cover 0.31 instead of overcast,
because extrapolating the layer above leaves 0.36 K of the real 8.5 K jump. BOMEX
cover with deep convection off is 0.80 (large-eddy 0.13). Candidates at M2.16: an
inhibition trigger, and an inversion diagnosed from the column.

### O-57: The parcel lift has a first-order error at the lifting condensation level
*Parked (found at M2.15.16).* The convective parcel is lifted in steps of 0.05 in ln p.
The step that crosses saturation is taken dry and leaves the parcel supersaturated; the
next step clips q to q* without releasing that vapour's latent heat. The error is about
L/c_p × dq*/dT times the dry overshoot, about 4 times the overshoot near 300 K, so it
shrinks with the step but only to first order. Largest temperature error of a parcel
from 1000 hPa, 250 to 310 K, lifted to 900 to 200 hPa, against a reference of step
0.0005, by starting relative humidity:

| RH | step 0.1 | 0.05 (the model's) | 0.005 | 0.001 |
| --- | --- | --- | --- | --- |
| 0.3 | 1.61 K | 1.05 K | 0.19 K | 0.039 K |
| 0.6 | 4.99 K | 3.21 K | 0.35 K | 0.075 K |
| 0.9 | 4.22 K | 4.11 K | 0.28 K | 0.093 K |
| 1.0 | 0.103 K | 0.055 K | 0.040 K | 0.039 K |

Saturated parcels are accurate apart from a floor of about 0.04 K, probably the switch
between ice and water at 0 °C. The worst cases are warm (310 K) parcels lifted to 200
hPa. The fix is to find the saturation point inside the crossing step, or to release the
clipped vapour's heat. It changes the convection's reference profiles and so the
climate; its effect is not measured. Left for the validation step (M2.16) or after.
It is also why a coarser step (0.1) was not adopted at M2.15.16: it fails the rule of
0.05 K by a wide margin (largest difference of a lifted parcel 4.64 K against a step
of 0.005, 8.32 K against the model's step).

### O-59: The physics' half-hour step warms the 10,242-cell climate slightly
*Accepted 2026-11-22: the half-hour step stays the default.* Three nine-year
runs of the final defaults at 10,242 cells (`trades-10242`, `closeout-10242`,
`closeout-10242-b`), taken together, stand beyond the members' own: global surface
temperature +0.16 K, northern sea ice cover −5.5%, summer ice near 86° N thinner, and
the rain belt's northern extreme in June in two runs of three (May in seven members,
April in one). Each run alone is within the members' own. Two runs with the physics on
every step (`--physics-interval 0`) are within the members' own together (surface
temperature +0.04 K), so the lean belongs to M2.15.15, the physics' half-hour step.

The size: +0.16 K is 1.6 of the members' standard deviations (z = 2.4, not standing out
by the rule) and 5.5% of the response to doubled CO₂ (+2.91 K at 2,562 cells). At 2,562
cells, where the physics has always had a step of 34 minutes, the members' surface
temperature is 288.05 K and northern ice cover 0.0414; at 10,242 cells the members have
287.75 K and 0.0451, and the half-hour step gives 287.91 K and 0.0426, between the two.
That is an observation, not a traced cause. Nothing was judged at 20,252 cells: there are
no members there.

`--physics-interval 0` restores the physics on every step. The half-hour step is kept as
the default (it is worth 9.5% at 10,242 cells and 14.6% at 20,252). The yardstick's
10,242-cell members are of the model before it, so a later change is judged there against
`trades-10242`, `closeout-10242` and `closeout-10242-b` until the members are rerun
after the tuning pass of M2.16 (O-58).
See [BENCHMARKS.md](BENCHMARKS.md) (the 15.17 close-out).

## Climate and terrain

### O-11: Land below sea level counts as ocean
*Resolved at M2.12.5* by the sea mask: below-sea-level terrain is sea only in the
world ocean or a body of at least 0.005% of the sphere. Left open: inlets cut off
by straits narrower than a terrain cell become land if small (Sea of Marmara, Lake
Maracaibo, the Gulf of Ob at coarse terrain), which moves at most a quarter of one
climate cell; lake beds below sea level (Superior, Baikal) are land at height 0
until lakes arrive (M3.6); and Lake Superior's bed is within 5% of the threshold.

### O-23: An ice-free aquaplanet runs warmer than Earth
*Scheduled: M2.16.* The ice-free four-layer slab settles at 290.7 K. Ice and
ocean transport cool it further; M2.16 sets the final temperature. With currents
the tilted aquaplanet is heading for about 294 K.

### O-30: Terrain is smoothed, and spreads over coastal ocean
*Watching.* Ten passes cut the persistent σ-coordinate wind error on Earth at 10k cells
from 5.7 to 0.87 m/s, and it doesn't grow with resolution. Terrain spreads onto all-ocean
coastal cells (at 2.5k cells 92 above 100 m, at 10k 184), which run ~0.9 K colder. Pinning
them at sea level is worse (1.18 m/s, and loses conservation). Fewer passes (M2.11.8, at
2.5k): 3 give 1.39 m/s against 0.70, 1 gives 3.23 m/s, and none blows up over Tibet.

### O-31: Land has one soil layer
*Watching.* No deep-ground store carries summer heat into winter. Revisit at M2.16 if
continental interiors are too extreme or too early. The 10.2.8 close-out wrote annual
means only, so that comparison hasn't been made.

### O-32: Too little rain over the Amazon
*Scheduled: M2.16.* About 3.4 mm/day at 10k cells (Earth 6 or more), and Borneo 4.4 (8 or
more). Going from 2.5k to 10k cells doesn't fix it. Dry-soil surface air is also still
buoyant as if saturated, in `exchange`.

### O-33: The snow pack is simple
*Watching; M2.16, M4.* No heat capacity or insulation, frost lands as liquid in the
bucket, rain passes through, and nothing limits the pack on ice sheets (1627 kg/m² mean
after six years, 3013 at most). Antarctic land south of 75° is 236.9 K, still ~13 K above
the ~224 K noted from memory. M2.11.7 tested one cause at a time, against twin-run noise
of 0.01 K (annual), ~1 K (seasonal) and 1.6 K over Greenland:
- clear skies over ice sheets, a bound: −11.9 K;
- freeze-dry low cloud, adopted: −7.1 K from 244.0 K, and the 60–80°N winter −4.4 K;
- stability across the whole bottom layer: +0.7 K, the planet +2.4 K. The 1.2 km layer
  warms and radiates down; a shallow inversion needs more layers;
- ice-sheet skin conductance 7 → 1 W/m²/K (insulation): +0.5 K.

Terrain isn't the answer (M2.11.8): the region averages 1,860 m at 2.5k cells and 2,030 m
at 10k, both ~237 K, and 1–3 smoothing passes cool it only 1–1.5 K. The ~224 K is the
South Pole (2,835 m), while this mean includes the warmer ice shelves. Against ERA5
(O-42) the region is +1.9 K, and +0.6 K moved to ERA5's height (2,070 m), so most of
the "13 K" was the point comparison.

### O-34: More rain on the lee of a ridge than the windward side
*Scheduled: M2.16.* In idealized 2.5k-cell runs the lee gets more (3.5 against 2.5–2.9
mm/day): low-level westerlies are only 1–3 m/s, so rain follows storms and stationary
waves. The scheme responds correctly to the wind it's given. At 10k cells on Earth the
contrast has the right sign in the Pacific Northwest and Himalaya, none in Patagonia.

### O-58: The bottom layer is far too cold under polar inversions
*Scheduled: M2.16, the first item of the tuning pass (decided 2026-11-22).* Where warm air moves over snow or sea ice in early
winter, the bottom layer (σ 0.85 to 1) cools away from the layer above it instead of
being held by it. In nine years of the unchanged model at 10,242 cells
(`output/m2.15/jump-probe-120/`), the potential temperature of the 500–850 hPa layer
exceeds the bottom layer's by more than 63 K in 143 cells at some time, mostly from
October to December (north-east Siberia, the Greenland Sea, the Chukchi Sea, Hudson
Bay), and by 78.6 K at most: about 50 K in temperature between roughly 925 and 680 hPa,
where observed polar inversions are 10 to 25 K. The coldest bottom layer recorded is
205 K in potential temperature (about −71 °C as the layer's mean) at 72° N 4° W over
the Greenland Sea in late November. The sensible heat flux and the surface are not the
cause in the traced case (the surface was warmer than the air and heating it by 30 to
70 W/m²). What cools the layer was not traced; the likely gap is that nothing
exchanges heat between it and the air above under strong stability. To look at in the tuning pass: winter surface-air temperatures over the
Arctic and its coasts against the reference, and a floor on the exchange between the
bottom layer and the layer above (or another limit on its cooling). It changes the
climate, so the yardstick's members would be rerun. These columns are also the ones
that broke the longer step of M2.15.12 (O-56), so a fix here widens that margin.

### O-36: Too much sea ice is expected until M2 step 12
*Resolved at M2.12.8.* Only diffusion moves heat until then. Tests must not require Earth's
ice extent or SSTs, and excess ice isn't a reason to retune. On aquaplanets the
comparison with Bhatnagar et al.'s no-transport and diffusion-only cases holds in sign
and rough size, with no hemispheric lock-in. On Earth (2.5k cells, year 20) the seasons
are in phase. Against NSIDC's area (O-42) the northern minimum is close (3.9 against 4.3
million km²), but the southern is 4.4 against 2.4, and winter peaks of ~20 million km² are
7 too large in the north and 6 in the south. Revisit with full transport on.
With currents (Earth, 2,562 cells, year 9 of the spin-up preset) northern ice is closer
to NSIDC: annual mean 10.7 against 9.4 M km² (13.4 before), winter peak 15.3 against
13.3 (19.3 before), summer minimum 2.4 against 4.3 (3.7 before). But southern ice has
almost gone; see O-47.

### O-37: The ocean jump barely speeds up the ice
*Resolved at M2.11.8:* default kept. Against year 20 of true time at 2.5k
cells, with freeze-dry: on the tilted aquaplanet the default (three 3-year jumps) is
−0.26 K with southern ice 6.8 million km² (target 4.6), and three 6-year jumps −0.03 K
and 6.2. On Earth the default is +0.44 K, 6-year jumps +0.66 K, and plain true time at
year 6 +0.24 K. Jumps always bring the deep ocean closer. No schedule helps without
tilt. Earth hasn't settled at year 20 either (−0.68 W/m² at the top).

### O-38: Perennial ice has no equilibrium in 20 years
*Watching; revisit at M2.12.* On a no-tilt aquaplanet the poles never melt: snow piles
up and floods into ice past the 10 m limit, as in the authors' code, and the top of the
atmosphere stays near −1 W/m². Energy still closes, and the ice edge is set by the much
thinner ice. A long-lived perennial world would need a snow limit or a thinner start. With currents (M2.12.4) the polar ice thins over six years where it
used to pile up, but the cap hasn't opened.

### O-39: Ice sheets are seeded from the start temperature
*Watching; M2.11.7, M2.11.8, M2.16, M4.* A year of full snow cover alone made almost no
sheets, because Antarctica's pack melts out under seasonal albedo. So land starting below
267 K starts as a sheet. Earth at 2.5k cells: Antarctica −11.4 K, Greenland −7.3 K, the
planet −1.12 K, and snow-free land −0.64 K (noise ~0.1 K). The threshold was chosen on
Earth and has little margin: the coldest northern lowland starts at 268.1 K. Two Tibetan
cells are seeded too, and are melting away. At 265 K a Greenland edge cell and two on
Ellesmere Island are lost; at 269 K the Antarctic Peninsula and Svalbard are gained, but
so is interior Alaska (M2.11.8).

### O-42: Earth against observations
*Watching; M2.12, M2.16.* First comparison with observations (`scripts/compare_earth.py`;
year 20 of true time at 2.5k cells; ERA5 temperature and wind, GPCP rain, NSIDC ice,
CERES radiation and cloud):
- Global −1.7 K and rain +25% (3.37 against 2.69 mm/day). RMS over latitude and month:
  T 3.5 K, rain 1.1 mm/day, absorbed sunlight 26 W/m², outgoing longwave 18 W/m².
- **Clouds are the largest error.** Albedo 0.338 against 0.291, so 225 W/m² absorbed
  against 241. Shortwave cloud effect −64.5 against −45.7 W/m², longwave +16.5 against
  +27.9. Over tropical oceans similar cover (0.72 against 0.66) reflects twice as much
  (−88 against −45): too bright and too low. Polar cloud is too thin (0.3–0.46 against
  0.5–0.77), and the Sahara is cloudy (0.47 against 0.23).
- North of 55°N −6 to −9 K, with seasons 8–20 K too wide; the Arctic Ocean −8 K (−5 K
  against NCEP). Greenland −5 K at 950 m (ERA5 1,800 m). 45–60°S +1 to +3 K.
- The subtropics are too wet: 3.1–3.7 mm/day at 20–31° against 1.8–2.3, the Sahara 3.9
  against 0.2 and Tibet 5.0 against 1.3. The Amazon is too dry (4.4 against 6.3).
- The circulation is weak: the bottom layer's trades are 1.7–2.7 m/s and the southern
  westerlies 3.5, against 3–4 and 6.8 at 10 m in ERA5, though they should be stronger.
- Antarctica: see O-33. Sea ice: see O-36.
- Across the M2.11.8 runs the T RMS spans 3.2–3.65 K (default 3.46). Less smoothing
  warms the Arctic Ocean ~2 K (O-30) but leaves Tibet 5–6 K colder at ERA5's height
  and doubles the terrain wind error, so the defaults stand.

Heat transport (M2.12) should warm the north and shrink the ice. Clouds, the subtropics'
rain and the winds belong to M2.16's tuning pass; the bright clouds are likely the main
reason the planet is cold.
- After M2.12 (currents on, year 9 of the preset, so not the same spin-up as the year-20
  figures above): global 287.89 K against 288.28 observed; RMS temperature 4.09 K (3.46
  for the same-length run without currents), absorbed sunlight 27.5 W/m², rain still
  +27%, albedo 0.330 against 0.291; 60-70°N -3.6 K, north of 70°N still -7 K. Details in
  O-47.
- After M2.15 (the final model, year 9; `tables-2562` and `closeout-10242`), where
  M2.16 starts:
  - Global 288.0–288.1 K against 288.28, by cancellation: clear-sky outgoing longwave
    245 W/m² against 268, the clouds' effect −64 shortwave and +18 longwave against −46
    and +28, clear-sky absorbed sunlight 292 against 287. The clear column's 245 is the
    figure the longwave was calibrated to (`RadiationParams::default`, ~244), which is
    Earth's all-sky value; to be confirmed at M2.16.4.
  - Latent heat 97 W/m² and sensible 3.7: their sum is about right, the split is not
    (rain +25%). Of 3.4 mm/day of rain 0.6–0.8 is convective.
  - Subtropical land recycles its water: the Sahara rains 3.3–3.8 mm/day and evaporates
    3.2–3.6. The Amazon gets 4.2 mm/day at 2,562 cells and 1.8 at 10,242, where its soil
    has dried out (about 6 mm of 150; 303.5 K against 298.0).
  - The eastward stress under the southern westerlies is 0.03–0.04 N/m². The rain belt
    swings 6.7–7.5° against GPCP's 10.6° by the same measure.
  - At 10,242 cells: Arctic Ocean −5.7 K with a seasonal range of 45 K against 26;
    Southern Ocean +5.8 K; sea ice 15.8 to 1.6 M km² in the north (13.3 to 4.3) and 1.6
    in the south's annual mean (8.9). RMS over latitude and month: T 3.58 K, rain 1.08
    mm/day, absorbed sunlight 26.8 W/m², outgoing longwave 16.6 W/m².

### O-43: The ocean carries about a quarter of the paper's heat
*Scheduled: M2.16.* On the tilted aquaplanet (642 cells, 20–40 years) the ocean's
transport peaks at 0.7–0.8 PW against Bhatnagar et al.'s 2.25–3.25. Eddies (0.5–0.65
PW against ~0.7) and diffusion (under 0.2) are close; Ekman transport is ~0.4 PW. The
wind stress is 4–5× weaker than Earth's (trades −0.011 to −0.014 N/m², westerlies
+0.015 to +0.026), and Ekman transport is linear in it. With no tilt the equator cools
3–4 K against no transport (paper ~8) and 55–65° warms 3.5 K (paper 5–6), with the ice
edge moving from 57° to 67°. Same at 2,562 cells. Not tuned here: fix the winds first
(O-42).

### O-44: With currents the ocean takes decades to settle
*Watching; M2.13.5, M2.16, M4.5.* The deep layer adjusts with an e-folding time of
about 15–20 years: on the tilted aquaplanet in true time the top of the atmosphere is
still +2 W/m² at year 20 and +0.8 at year 40. Jumping both layers overshoots the
surface, because it extrapolates the mixed layer's fast response. The default with
currents now jumps the deep layer alone (20 years at the ends of years 4 and 7): year 9
is then 293.68 K against 293.75 at true-time year 40, with every 10° band within 0.3 K.
Jumping from year 2, or again in the year after a jump, extrapolates a transient. Open:
tested on one planet at 642 cells, not on Earth or with land; the tropical deep layer
ends up to 1 K cold; and lasting sea ice isn't sped up, since water under ice is pinned
at freezing (no-tilt ice is 20 million km² at year 10 against 12 at true-time year 30).
On the still ocean a deep-only jump cools the deep layer, so that default is unchanged.
On Earth at 2,562 cells the preset's year 9 is still drifting 0.1-0.2 K a year in global
mean surface temperature (top of the atmosphere +0.08 W/m² with gyres, +0.31 without).
A true-time run of ~40 years to check the preset on Earth is deferred to M2.16, after
restart files (M2.13.5) and the performance pass (M2.15).

### O-45: Marginal seas are too small to be basins
*Watching; M2.12.6.* A basin needs 12 interior vertices. Earth at 2,562 cells is
one basin (the Mediterranean has 8 and is dropped); at 10,242 the Mediterranean
and Hudson Bay join it. The Black Sea, Baltic, Red Sea and Caspian never have
enough: they get Ekman, eddy and diffusive transport but no gyre. The world ocean
borders 12–29 landmasses, each a separate coast for the streamfunction. Revisit
when the gyre solver shows how small a gyre it resolves (O-46); an area rule wouldn't
move with resolution.

### O-46: Gyres: straits, the circumpolar current and weak winds
*Watching; winds and gyre depth are for the Earth tuning step (M2.16).* Resolved in
M2.12.7: the island rule replaced Ψ = 0 on every coast, removing the spurious closed
Southern Ocean gyre (27-31 Sv). With the analytic Earth-like wind, at 2,562 and 10,242
cells: Drake Passage 36.9 and 40.9 Sv eastward (observed 130-170; limited by friction and
by how narrow the passage is on the grid; in a test channel a barrier with a 10 degree
gap still passes 90-94% of the open flow), Indonesian throughflow 14.4 and 14.9 (observed
~15), Bering 2.4 and 2.5 (observed ~1), North Atlantic gyre 12.0 and 13.2, North Pacific
20.0 and 21.7. Strength rises 5-10% per doubling of resolution (upwind numerical
friction is about r at 2,562 cells).

Coarse-grid straits, from the half-ocean rule for wet cells: most of the Kuroshio passes
through the Sea of Japan (~18 Sv; real ~2.5), ~2 Sv leaks through Central America, Cook
Strait carries 13 Sv at 10,242 cells, and Madagascar is split at 2,562. In the climate
run the strongest gyre heating anywhere (+64 W/m2) is in the East China Sea from this.

In the Earth climate run (2,562 cells) the gyres are 2-5 times weaker than with the
analytic wind (North Atlantic 4.9 Sv, North Pacific 6.2, Drake ~13-25) because the
model's surface stress is weak (O-43). They carry at most +0.03 PW north and -0.09 PW
south; global mean surface temperature changes by -0.05 K and southern sea ice from 1.45
to 1.14 M km2. Run time +1%.

### O-47: Currents overwarm the Southern Ocean
*Scheduled: M2.16.* Earth at 2,562 cells, year 9, against the 6-year pre-transport run
(`output/e_default`, older code and not settled, so differences under ~1 K are noise).
With Ekman and eddy transport 50-80°S goes from +1-2 K to +6-9 K against ERA5, and
Antarctic sea ice from a 19.7 M km² winter peak to 2.5-3.0 (observed 14.5), summer
minimum 0.2 (observed 2.4). The tropics go from about right to -2 to -2.5 K near the
equator. The ocean carries 0.73 PW south at 39°S, of which eddies are 0.58: not
unrealistic in itself, so the pre-transport Southern Ocean was probably right for the
wrong reason (clouds, O-42). 50-70°N warms 2-3 K, as wanted. The gyres add at most 0.03
PW north and 0.09 south. Untested suspects: the eddy diffusivity (2000 m²/s, the
paper's aquaplanet value), the missing barrier of the circumpolar current to eddy
mixing, the deep-layer jump, and cloud brightness over the Southern Ocean. Tune with the
winds (O-43) at M2.16.

### O-51: The coupled aquaplanet's tropics are flat
*Scheduled: M2.16.* The tilted aquaplanet with the coupled ocean, 2,562 cells, year 10
(M2.14.4):
- Rain is 4.3 mm/day within 10° of the equator, 3.3 at 20°–30° and 4.3 again near
  40°, with twin peaks at ±8°. At fixed APE sea temperatures it is about 6 at 5° and
  2.7 at 25°.
- The sea is 299.6 K at the equator and 298.9 K at 14°. The ocean's heat transport is
  the likely cause; not tested.
- The rain belt swings 3.7° over the year, from 1.8°S in month 2 to 1.9°N in month 8
  (months from the northern spring equinox), about four months behind the sun.
- Equator to pole is 21 K at the surface and 18.5 K in the lowest layer, with no sea
  ice and poles at 278.5 K.
- Lowest-layer westerlies reach 3–3.5 m/s. Upper jets are 31 m/s at 32°, and the
  Hadley cells 36–38 (10⁹ kg/s) with edges at 25–26°.
- At 642 cells the measures are close (edges 23–24°, contrast 16 K, swing 3.7°), but
  the belt flips between about 1.4°S and 2°N instead of swinging smoothly.

From M2.14.5 (no tilt, 2,562 cells):
- With sea temperatures prescribed (APE CONTROL) the same atmosphere gives 5.7 mm/day
  within 10° of the equator and 2.7 at 20°–30°, Hadley cells of 92–103 (10⁹ kg/s) with
  edges at 24–25°, and jets of 62–65 m/s at 30–31°. So the flat tropics come from the
  coupled sea temperatures, not the atmosphere.
- Coupled, no tilt: the sea is 301.3 K at 3° and 299.7 K at 14° (the prescribed
  profile drops 3.3 K over the same span); rain peaks at ±8° (5.0 mm/day) with a 17%
  dip on the equator; 4.6 mm/day within 10° against 3.1 at 20°–30°.
- With sea temperatures prescribed at 10,242 cells the rain also has twin peaks, at
  ±4–7°, with an 11% dip on the equator.

### O-52: The no-tilt aquaplanet
*Recorded at M2.14.5.* Coupled ocean, no tilt, circular orbit, 2,562 cells, year 9:
- No seasons: the largest seasonal range of surface temperature within 60° is 0.5 K;
  the rain belt stays within 0.2°N to 0.5°S (annual mean 0.07°S). With sea
  temperatures prescribed it still moves 0.7–1.0° month to month, which is weather.
- Mirrored: Hadley cells 46 and 47 (10⁹ kg/s) with edges at 25.6° and −26.7°, trades
  ending at 26.9° and −27.5°, jets 39.5 and 38.5 m/s at 32.4° and −32.9°.
- The poles get no sunlight and freeze: sea ice poleward of about 72°, poles at
  247–249 K, global surface temperature 290.8 K. Equator to pole is 41.5 K in the
  lowest layer, against 18.5 K with Earth's tilt (O-51).
- At 642 cells the Hadley edges are 3.3° from mirroring (23.3° and −26.6°; the bands
  are 7.5° wide) and the cells' count differs (2 north, 4 south); temperature mirrors
  to 0.17 K within 60°.

### O-53: The aquaplanet at other rotation rates
*Recorded at M2.14.6 and M2.14.7.* The reference aquaplanet (O-51) with only the
day's length changed and the year kept the same in seconds; 2,562 cells, year 9.

A 48-hour day:
- Hadley cells 79 and 84 (10⁹ kg/s) against 36–38, with edges at 33.9° and −34.3°
  against 25–26°. The trades end at 29–30° against 26.5°.
- Upper-layer jets 44–45 m/s at 39° against 31 m/s at 32–33°. The mid-latitude rain
  peaks at 48° against 37–42°.
- Equator to pole is 16.5 K in the lowest layer against 18.0–18.5 K, and 18.3 K at
  the surface against 21 K. The ocean carries 1.6 PW against 0.8–0.9, since its eddy
  scale doubles; the atmosphere's share of the change is not separated.
- The rain belt swings 4.8° against 3.7°.
- The edge moves 8° poleward, far less than the doubling of the axisymmetric scaling.
- At 642 cells: edges at 35.7° and −35.8° against 22.6° and −24.1°, jets at 41°
  against 30°, contrast 15.8 K against 16.3 K.

A 12-hour day:
- Hadley cells 17 (10⁹ kg/s) against 36–38, with edges at 21.2° and −20.7° against
  25–26°. The trades end at 23° against 26.5°.
- Upper-layer jets 22 m/s at 25.5° against 31 m/s at 32–33°.
- Two belts of lowest-layer westerlies each side against one: 3 m/s at 31–37° and
  4.8 m/s at 68–71°, with 1.2–1.4 m/s between.
- Equator to pole is 24.1 K in the lowest layer against 18.0–18.5 K, and 27–30 K at
  the surface against 21 K. The ocean carries 0.5 PW against 0.8–0.9, since its eddy
  scale halves; the atmosphere's share of the change is not separated.
- The rain belt swings 2.1° against 3.7°. The planet is 2.5 K warmer (295.1 K), with
  an albedo of 0.294 against 0.311.
- The edge moves 5° equatorward, far less than the halving of the axisymmetric
  scaling.
- At 10,242 cells, against the reference there (Hadley cells 35–37 with edges at 27.4°
  and −26.0°, jets 29–32 m/s at 32°, contrast 19.0 K, one belt each side): Hadley
  cells 19–22 with edges at ±20.0°, jets 25 m/s at 23°, contrast 22.4 K, belts of 3.0–3.2
  m/s at 32° and 3.3–4.4 m/s at 60° with easterlies poleward of 71°. The northern upper
  layer has a second jet (15 m/s at 58°); the southern one's rise of 2 m/s is under
  the jet threshold.
- 642 cells do not resolve it: the overturning breaks into 4–9 weak cells each side
  and the contrast is 61 K.
