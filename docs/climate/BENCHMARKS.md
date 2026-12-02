# Benchmarks

Timings of the climate run, how to take them, and how a trade of accuracy for speed is
judged. The performance pass (M2.15, 2026-11-17 to 22) is the reference for every later
timing. Every timing here was taken on four layers, but for the six-layer row of
2026-12-03 under "Where the model stands". The default run has six layers since
2026-11-24.

## Conditions

- One configuration at a time, never beside tests or builds; repeats, with the median
  reported.
- Recorded with each run: the machine, power source and mode, what else is running, CPU
  idle and free memory at the start (`top -l 2`) and the end, macOS and rustc versions,
  the commits compared and the date (`scripts/perf.sh conditions` prints the machine's
  state).
- A warm machine drifts: after about three hours of all-core load the same run was about
  7% slower and repeats differed by several percent, with no thermal warning in `pmset -g
  therm`. Only runs alternated in the same state are compared; final timings are taken on
  a cool machine.
- The machine: MacBook Pro, Apple M5 Pro, 15 cores (5 "Super", 10 "Performance"), 24 GB;
  macOS 26.6.2 (25G83); rustc 1.99.1; release profile; AC power, High Power mode (`pmset`
  powermode 2).

## How to time and profile a run

`scripts/perf.sh` runs `fms-climate run` under `/usr/bin/time -l` or the
[samply](https://github.com/mstange/samply) profiler (`cargo install --locked samply`),
from a restart file it makes once per resolution:

```sh
scripts/perf.sh spinup 2562       # a full Earth run from rest; saves the restart file
scripts/perf.sh bench 2562        # one timed year from it
scripts/perf.sh sweep 2562        # the same at 1, 4, 8 and 15 threads
scripts/perf.sh profile 2562      # the same under samply
scripts/perf.sh view profile-earth-2562
scripts/perf.sh phases bench-earth-2562           # a run's time loop by phase
scripts/perf.sh compare <before> <after>          # two runs' phases, in ms a step
scripts/perf.sh same <run> <reference>            # are two runs' results identical?
scripts/perf.sh top profile-earth-2562            # the profile as text: CPU by function
scripts/perf.sh conditions        # the machine's state
```

- Cells are 642, 2562, 10242 or 20252; options to `fms-climate run` follow `--`.
- Each run gets a folder with its log and the machine's state before and after; `RUNS.txt`
  holds every command and `results.tsv` a row per run: steps a second in the time loop, CG
  iterations, and the process's user and kernel time, context switches, page faults and
  peak memory.
- `phases` and `compare` read the timing report every run writes ([CLI.md](CLI.md)): wall
  time by phase of a step, and CG iterations by vertical mode.
- Options (the script's header): `WORLD=aqua`, `THREADS` and `IDLE=spin|sleep` to override
  the run's own choice of threads, `COLD=1` for a run from rest, `YEARS=N`, `STEPS=N` to
  stop after N steps with the timing report alone, `THROTTLE=1`.
- The benchmark at 2,562 cells is one model year from a restart file saved after the
  default nine-year spin-up (`scripts/perf.sh bench 2562`, 15,340 steps). At 10,242 and
  20,252 cells it is 1.1 years from rest without ocean jumps (`COLD=1 YEARS=1.1
  scripts/perf.sh bench 20252`): 34,953 and 49,818 steps.
- Repeats of full runs agree within about 1%; 3,000-step runs at 20,252 cells vary by 10%
  and are only a guide.
- Results are bit-identical on any number of threads, and the climate outputs do not
  depend on the machine's state.

## Where the model stands

Steps a second in the time loop, the run's own choice of threads (10 sleeping at 2,562
cells; 15 with 14 spinning from 8,192 cells). Speed 2 at 2,562 cells (a model week a
second, 2,057 s step) is 294 steps a second; speed 1 at 20,252 cells (a model day a
second, 697 s step) is 124.

| Model                                    | 2,562 cells | 10,242 cells | 20,252 cells |
| ---------------------------------------- | ----------- | ------------ | ------------ |
| Baseline (15.2, `22b0240`), 2026-11-17   | 176         | not measured | 36.6         |
| Close-out (15.9, `38f884e`), 2026-11-19  | 346         | not measured | 71.0, 71.7   |
| The 15.9 model again, 2026-11-22         | 350.6       | 132.0, 131.7 | 77.4         |
| The trades' close-out (15.17, `5ccc3c7`) | 395.0       | 178.1        | 109.3        |
| Six layers (M3 step 4, `6757cea`)        | 280         | 128          | not measured |

- The baseline at 2,562 cells is on 15 threads (189 at best, on 8 to 10): 0.60 of speed 2.
  The 15.9 close-out is 1.18 of speed 2. At 20,252 cells: 0.30, 0.57 and 0.88 of speed 1.
- The trades' close-out (code of `8df8636`) against the 15.9 model on the same day:
  +12.7%, +35% and +41%. CG iterations a solve: 10.5 to 6.9, 9.7 to 5.9, 9.5 to 5.7.
- One thread, the trades' close-out: 8.955 ms a step at 2,562 cells (full year); 28.74 ms
  at 10,242 and 51.28 ms at 20,252 (first 3,000 steps from rest).
- A default nine-year run at 20,252 cells (407,610 steps) takes about 62 minutes at 109.3
  steps a second. Nine years at 10,242 cells took 1,605.5 and 1,726.7 s (a warm machine, a
  guide).
- Out of reach with this design: speed 1 at 20,252 cells (the target was set at half of
  it, 62 steps a second, and is met) and speed 3 at 2,562 cells (about 1,260 steps a
  second; the dynamics there has only its layers to share out, O-55).
- Added since: the bound on the boundary layer's top (16.1) costs about 0.15 ms a step at
  10,242 cells (about 3%, a busy machine).
- The six default layers, 2026-12-03, the median of three runs each (279 to 280 at 2,562
  cells, 127 to 130 at 10,242): 0.71 and 0.72 of the four-layer close-out, a step costing
  1.4 times as much (3.57 and 7.71 ms). That is 0.95 of speed 2 at 2,562 cells and, with 87
  steps to the day, 1.47 of speed 1 at 10,242. CG iterations a solve: 6.1 and 5.4.
  - The run also keeps the monthly normals and writes the terrain-grid climate at its end
    (0.2 s, outside the time loop).
  - Conditions: AC power, High Power mode, 99% idle at the start with nothing else
    running; forty minutes idle after three and a half hours of all-core load, no thermal
    warning. `output/m3-bench/` holds the runs and the machine's state before and after
    each.

Wall time by phase at the trades' close-out, ms a step, the run's own threads (the
physics, the dynamics tendency and the hyperdiffusion run side by side as "tendencies"):

| Phase                    | 2,562     | 10,242    | 20,252    |
| ------------------------ | --------- | --------- | --------- |
| Tendencies               | 0.773     | 1.934     | 3.359     |
| of which moisture        | 0.433     | 0.698     | 0.821     |
| Implicit right-hand side | 0.184     | 0.340     | 0.624     |
| Helmholtz solves         | 0.206     | 0.763     | 1.138     |
| Back-substitution        | 0.143     | 0.235     | 0.426     |
| Humidity transport       | 0.515     | 1.024     | 1.791     |
| Surface fluxes           | 0.202     | 0.224     | 0.298     |
| Radiation                | 0.202     | 0.322     | 0.426     |
| Ocean transport          | 0.066     | 0.162     | 0.277     |
| **A step (the loop)**    | **2.520** | **5.526** | **9.113** |

At 10,242 and 20,252 cells the gain of the trades is mostly the physics' half-hour step
(moisture and surface fluxes), then the Helmholtz solves and the ocean transport; at 2,562
cells it is the solver's tolerance, the tables and the gyres.

## What made it faster

Bit-identical to the baseline unless stated. Gains at 2,562 cells on 15 threads unless
stated.

- 15.3, thread scheduling: each phase of the dynamics is one parallel region with the
  layers (or vertical modes) as tasks; a loop goes to the pool only from 8,192 elements.
  176 to 209 steps a second.
- 15.4, no allocation in a step: every per-step array owned by its user. 1 to 2% (O-29).
- 15.5, fused loops and merged regions (O-12): a CG iteration is 4 passes instead of 9;
  mass fluxes and time filter 0.23 to 0.01 ms a step.
- 15.6, the Helmholtz operator from a per-cell stencil (O-13): the solves 0.51 to 0.29 ms
  a step on 8 threads, iterations unchanged. The one rounding-level change of the pass;
  the golden hash was updated.
- 15.7, column physics and radiation: all-sky and clear-sky fluxes in one pass, nothing
  allocated per column, one parallel region per physics phase, parcels lifted four columns
  side by side. On one thread moisture 5.02 to 2.12 ms a step, a radiation call 21.6 to
  9.7 ms. With 15.8, 208 to 285 steps a second.
- 15.8, sampling: Exner functions computed once a sample, per-cell fields built once. 0.20
  to 0.05 ms a step.
- 15.8, single-threaded loops at large grids on the pool from 8,192 elements, split loops
  handed out in pieces of 1,024 instead of 4,096 (5% of a step), order-sensitive sums kept
  in the old order. +8.7% over the year at 20,252 cells (65.3 to 71.0).
- Thread pool sized by the run (`a6a04ba`, O-54): from 8,192 cells every core with all but
  one spinning; below, a thread for every 256 cells, idle ones sleeping. +19% at 20,252
  cells (59.8 to 71.0 over a year). `--threads` and `--idle spin|sleep` override it.
- The trades of 15.13 to 15.16 (below): +12.7% at 2,562 cells, +35% at 10,242, +41% at
  20,252, against the 15.9 model on the same day.

## Measured and not adopted

- Thread priority on macOS (15.10): the main thread as the pool's first worker, at a
  higher quality-of-service class. 1.4% at 20,252 cells, below the 2% between repeats;
  nothing at 2,562. Needs the workspace's first `unsafe` block.
- Spinning workers at 2,562 cells: 1 to 3% for twice the CPU time.
- Running the whole time loop inside the pool: no change.
- An extrapolated first guess for the solver: iterations rose in every mode.
- The next step's dynamics tendencies beside the physics' advance: nothing saved.
- The time step for a design wind of 100 m/s (15.12): borderline at 2,562 cells, blew up
  at 10,242 (below).
- Coarser steps for the convective parcel (0.1 in ln p, 15.16): 4.64 K against the 0.05 K
  rule; found O-57.
- Not tried, each changing results: pipelining the physics a step behind the dynamics, a
  longer radiation interval, a thinner clear-sky calculation.
- Open, estimated (shares of a one-thread step at 2,562 cells): exp(−τ) in the longwave
  2.2%; the Exner functions' one `pow` a column, shareable, 1.2%; `pow` in the radiation's
  set-up 1.1%; `exp` and `ln` in the parcel lift's set-up 1.1%; the saturation table's
  look-up is 3.5%. At 20,252 cells (of 11.6 ms a step): the solvers' dot products in
  pieces of 1,024 (0.2 to 0.5 ms), the gyre preconditioner by stored reciprocal (0.05 to
  0.1 ms) or in parallel (up to 0.4 ms).

## The yardstick

How a change to the model's accuracy is judged (15.11, 2026-11-19): is its change larger
than the difference between two runs of the unchanged model that differ only by chance?

- Members: default Earth runs, nine years from rest, differing only in CO₂: member n has
  420 + n × 0.0001 ppm (member 0 is the model as it is), enough to send the weather down
  another path. Every diagnostic is of the last year. Ten members at 2,562 cells, eight at
  10,242.
- 42 scalars (circulation, global annual means, ice cover, ocean heat transport): z =
  (trial − members' mean) / (members' standard deviation × √(1/trials + 1/members)). A
  scalar stands out when |z| > 3 and the trial is outside the members' range.
- 91 patterns (every column of the zonal, per-cell, monthly, ocean heat transport and
  overturning outputs): the trial's RMS distance from the members' mean against the
  members' own. A pattern stands out when the ratio is above 2 and the distance is above
  the largest member's.
- 11 counts and months (cells, jets, westerly belts, the rain belt's extreme months):
  starred when the trial takes a value no member has.
- Noise floor, a member against the others: at 2,562 cells 0 to 2 of 42 scalars (mean 0.5)
  and 0 to 2 of 91 patterns (mean 0.3); at 10,242 cells 0 to 2 scalars, or one group that
  moves together (6 for one member 0.23 K warmer), and 0 to 2 patterns. Five members are
  too few at 2,562 cells and four at 10,242.
- Doubled CO₂ (2,562 cells, `--co2 840`): 21 of 42 scalars and 65 of 91 patterns stand
  out; global surface temperature +2.91 K (z = 36).
- Chance, not judged: the northern jet's latitude (near 31° or near 62°), the northern
  Hadley cell's latitude (it snaps to a band), the months of the rain belt's extremes,
  Hadley cell strength (8%, one standard deviation).
- Judging a trade: run it as a trial at 2,562 cells (about seven minutes) and compare.
  Counts within the members' own: accepted on accuracy. More: each change is set against
  the model's error against observations and against the doubled-CO₂ response, and
  decided trade by trade. A borderline trial gets a second trial as another member; the
  tool compares the mean of the trials. A change that does nothing at 2,562 cells is
  judged at 10,242.
- On 2026-11-22 the members (the model of 2026-11-19) were to be rerun after M2.16 (O-58);
  until then a change at 10,242 cells is judged against the three runs of the final
  defaults, and after 16.1 against the runs with the 4% bound (`excess04-10242`,
  `excess04-10242-b`, `excess04-2562`, `excess04-2562-b`).

```sh
scripts/yardstick.sh member <cells> <n>
scripts/yardstick.sh trial <cells> <label> [n] [-- options...]
scripts/yardstick.sh compare <label>... [-- options...]
python3 scripts/compare_runs.py TRIAL_DIR... --against MEMBER_DIR...
```

`compare` leaves a member under comparison out of the members. `compare_runs.py` uses the
Python standard library only: `--all` prints every quantity, `--top N` sets the lines per
list, `--self-test` checks it on synthetic runs.

## The trades (15.12 to 15.16)

Scalars / patterns standing out against the yardstick; savings from 2026-11-20 on a busy
machine are indicative.

- 15.12, a step for a design wind of 100 m/s (`--max-wind 100`; default 120): rejected.
  12% at 2,562 cells; two trials 2 / 3, just beyond the members' own on patterns; 90 m/s
  gave 0 / 10. Blew up at 10,242 cells.
- 15.13, the gyres solved every five days (`--ocean-gyre-interval 5`): adopted. 2.4%; two
  trials 2 / 0. `GyreParams::default()` stays at one day.
- 15.14, the Helmholtz solver stops at 1e-6 (`--solver-tolerance`): adopted for `run`,
  `baroclinic` and `held-suarez`. 3.1%, iterations 10.5 to 7.0; two trials 2 / 0.
  `LayeredSemiImplicitOptions::default()` stays at 1e-8 (O-13).
- 15.15, the column physics on its own step (`--physics-interval`, 30 minutes; 0 for every
  step): adopted (the user's decision, 2026-11-22, O-59). The moist physics and surface
  fluxes run every m = round(1800 s / step) steps: 1 at 2,562 cells, 2 at 10,242, 3 at
  20,252; held rates keep the budgets closed. +9.5% at 10,242 cells, +14.6% at 20,252.
  Three runs of the final defaults at 10,242 cells together: 4 / 5, all leaning the same
  way: surface temperature +0.16 K (1.6 of the members' standard deviations, 5.5% of the
  doubled-CO₂ response), northern ice cover 5.5% less, the rain belt's northern extreme a
  month later in two of three. The other trades without it: 0 / 0.
- 15.16, Exner functions with one `pow` a column, saturation and Planck emission from
  Hermite tables (largest relative errors 2.8e-9 and 1.8e-9): kept in the code (not an
  option). 14% of a one-thread step at 2,562 cells; two trials 0 / 0.
- 15.16, parcel step 0.1: rejected on the column test (above).

## Known hazards

- The blow-up at 10,242 cells (O-56): a sawtooth in the bottom layer's potential
  temperature grows step to step (about 1.08 times a step) in cold Hudson Bay columns with
  a jump of over 58 K between the two lowest layers; it trips the semi-implicit split's
  stability condition.
- With the step for 100 m/s (1,200 s) the run blew up on day 2138.57 (year 6). At the
  default step (993 s), with the physics on every step, one nine-year run in six blew up
  on day 2131.86 (year 6); continuations from its saved state showed that chance decides,
  so the default step is at the edge. The user decided no change to the dynamics or the
  step.
- The guard since 16.1: the bound on the potential temperature crossing the bottom layer's
  top (`--boundary-top-excess`, default 0.04, O-58). At 10,242 cells with 4% the largest
  jump is 54.9 K and no cell-step is over 63 K (unbounded: 75 to 79 K, 4,579 cell-steps);
  the failed run's configuration reached 59.0 K.

## Earlier benchmarks

Before the performance pass, the same machine, quiet, on AC power:

- Building blocks (criterion, 2026-11-07, `--quick`; `cargo bench -p fms-grid --bench
  geo`, `-p fms-sched --bench sched`, `-p fms-planet --bench planet`; `-- --save-baseline
  before` and `-- --baseline before` compare a change): `build/geodesic_f160` 11.3 ms,
  `build/centroidal_f45` 406 ms, `planet/insolation_20k` 128 µs,
  `scheduler/step_20_systems` 119 µs (O-8). f45 is 20,252 cells, f160 256,002.
- Layers (M2.9.5, 2026-11-08, `bench_layers`, 2,562 cells, 15 threads): moist aquaplanet
  7.41, 9.46 and 13.66 ms a step on two, three and five layers; dry Held–Suarez 3.14, 4.33
  and 6.85. The layered core cost 12% over the two-layer one (O-29).
- Everyday conditions (2026-11-10, battery, laptop in use): the full Earth run at 2,562
  cells on 8 threads ran at 145–155 steps a second.
