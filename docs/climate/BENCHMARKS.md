# Benchmarks

Timings of the climate run, and how to take them. The performance pass of
M2.15 is the reference: every later timing is compared against its tables.
Earlier benchmarks are summarized at the end.

2026-11-24 note: since this date the default climate run has six layers (σ 0.125, 0.25,
0.4, 0.6, 0.85), not four. Every timing in this file was measured on four layers (or as its
section states). In the test suite the climate runs took about 1.4 times as long on six
layers (77 s against 55 s, on a shared machine, so not a benchmark). The timings were not
re-measured.

## Conditions

Every benchmark is run one configuration at a time, never alongside tests or
builds, with repeats and the median reported, and logged here with:
the machine, power source and mode, what else is running, CPU idle and free
memory at the start (`top -l 2`) and end, macOS and rustc versions, the
commits compared and the date.

## Timing and profiling the climate run

`scripts/perf.sh` runs `fms-climate run` under `/usr/bin/time -l` or the
[samply](https://github.com/mstange/samply) profiler
(`cargo install --locked samply`), from a restart file it makes once per
resolution:

```sh
scripts/perf.sh spinup 2562       # a full Earth run from rest; saves the restart file
scripts/perf.sh bench 2562        # one timed year from it
scripts/perf.sh sweep 2562        # the same at 1, 4, 8 and 15 threads
scripts/perf.sh profile 2562      # the same under samply
scripts/perf.sh view profile-earth-2562
scripts/perf.sh phases bench-earth-2562           # a run's time loop by phase
scripts/perf.sh compare <before> <after>          # two runs' phases, in ms a step
scripts/perf.sh same <run> <reference>            # are two runs' results identical?
scripts/perf.sh top profile-earth-2562            # the profile as text: CPU time by function
scripts/perf.sh conditions        # the machine's state, as logged below
```

Each run gets a folder in `output/m2.15/` with its log and the machine's
state before and after; `RUNS.txt` there has every command and `results.tsv`
a row per run: steps a second in the time loop, CG iterations, and the whole
process's user and kernel time, context switches, page faults and peak
memory. `phases` and `compare` read the timing report every run writes
([CLI.md](CLI.md)): wall time by phase of a step, and CG iterations by
vertical mode. The script's header lists the options (`WORLD=aqua`, `THREADS`
and `IDLE=spin|sleep` to override the run's own choice of threads, `COLD=1`
for a run from rest, `STEPS=N` to stop after N steps with the timing report
alone, `THROTTLE=1`).

## Performance pass (M2.15)

The target is the full climate run, `fms-climate run`, on Earth at 2,562
cells: speed 2, one model week a second, is 294 steps a second at its 2,057 s
step. That is the floor, not the ceiling. The default 20,252 cells (697 s
step) is timed at the start and the end; speed 1, a model day a second, is
124 steps a second there and speed 2 is 868.

**Result.** At 2,562 cells the run went from 176 steps a second on 15 threads
(189 at best) to 346, 1.18 of speed 2. At 20,252 cells it went from 36.6 to 71
steps a second, 0.30 to 0.57 of speed 1. Results are bit-identical throughout
except for one rounding-level solver change (15.6); no accuracy was traded.

**The benchmark** is one model year from a restart file saved after the
default nine-year spin-up (`scripts/perf.sh bench 2562`: 15,340 steps, with
the year's statistics, monthly means and outputs as in any run). At 20,252
cells it is 1.1 years from rest without ocean jumps
(`COLD=1 YEARS=1.1 scripts/perf.sh bench 20252`: 49,818 steps). Steps a
second are for the time loop; the median of three runs where three were
made. Repeats agree within about 1% in full runs; the 3,000-step runs at
20,252 cells vary by 10% and are only a guide.

**Conditions.** 2026-11-17: MacBook Pro, Apple M5 Pro, 15 cores (5 "Super",
10 "Performance"), 24 GB; macOS 26.6.2 (25G83); rustc 1.99.1; release
profile. On AC power in High Power mode (`pmset` powermode 2), battery 95%.
Only the Ghostty terminal, Activity Monitor and the agent driving the runs
were open; CPU 96–98% idle before and after every run (`top`), 8–10 GB of
memory unused. Runs went one at a time.

2026-11-19 (close-out, 13:45 to about 14:45 IST): the same machine, macOS and
rustc; AC power, High Power mode, battery 95%. The machine had been on minimal
workloads for about 36 hours and restarted twice. Only Ghostty, Activity
Monitor and the agent driving the runs were open. CPU 94 to 98% idle before
and after the sets of runs (`top`); 3 to 4.6 GB of memory unused before, 1 GB
after the last run. `syspolicyd` was busy for a few minutes after the profile
run (67% of a core, then 17%, then 9%); the 20,252-cell runs started once the
machine was 93% idle or more. Runs went one at a time.

### Baseline (15.2, commit `22b0240`)

| Threads | 1 | 2 | 4 | 6 | 8 | 10 | 12 | 15 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Steps a second, 2,562 cells | 53 | 94 | 162 | 179 | 189 | 189 | 186 | 176 |
| User time (s) | 306 | 322 | 331 | 361 | 391 | 414 | 436 | 470 |
| Kernel time (s) | 1 | 2 | 8 | 42 | 90 | 143 | 200 | 302 |

Results are identical at every thread count, to the last byte of every
output. The run is 0.60 of speed 2 on all cores and fastest on 8 to 10. A
step is 18.9 ms of work on one thread and takes 5.7 ms on 15: 3.3 times
faster for 2.5 times the CPU time, most of that in the kernel.

Wall time by phase, in ms a step (the physics and the dynamics tendencies run
side by side, so the tendencies take the longer of the two):

| Phase | 2,562 cells, 1 thread | 8 threads | 15 threads | 20,252 cells, 15 threads |
| --- | --- | --- | --- | --- |
| Physics tendency: moisture | 5.02 | 1.03 | 0.84 | 4.88 |
| Physics tendency: column tendencies | 0.57 | 0.40 | 0.53 | 1.97 |
| Dynamics tendency | 1.08 | 1.08 | 0.95 | 5.60 |
| Hyperdiffusion | 1.09 | 0.39 | 0.55 | 2.38 |
| Implicit right-hand side | 0.57 | 0.35 | 0.53 | 1.70 |
| Helmholtz solves (with the interface ratios) | 2.03 | 0.72 | 0.75 | 6.41 |
| Back-substitution | 0.19 | 0.14 | 0.22 | 0.53 |
| Humidity transport | 1.26 | 0.79 | 0.98 | 3.23 |
| Time filter and fixers | 0.10 | 0.13 | 0.14 | 1.48 |
| Surface fluxes | 1.99 | 0.39 | 0.42 | 1.66 |
| Radiation (every 5th step; every 15th at 20,252) | 4.32 | 0.74 | 0.54 | 1.23 |
| Ocean, sea ice, land | 0.16 | 0.18 | 0.18 | 1.52 |
| Health check, sampling, state copy | 0.20 | 0.23 | 0.28 | 0.91 |
| **A step** | **18.87** | **5.29** | **5.69** | **27.34** |
| **Steps a second** | **53** | **189** | **176** | **37** |

- The column physics is 63% of the work (11.9 ms on one thread) and the part
  that gains from threads: 5 to 8 times on 15.
- The dynamics gains almost nothing: 6.3 ms on one thread, 4.1 on 15. At this
  grid every array is below the smallest piece handed to a thread, so the
  only parallelism is across the four layers, in dozens of regions a step
  with tens of microseconds of work each.
- The profile at 15 threads (`scripts/perf.sh top`) has 72% of the CPU time
  in the kernel: the thread pool's idle workers yielding (33%), sleeping and
  being woken (36%), and waiting on the pool's own lock (3%). That is where
  the kernel time of O-54 goes. Allocation is 1.5%, and page faults don't
  grow with the threads.
- Of the time in the model itself, radiation's `column_fluxes` is 28%
  (two calls a column: all-sky and clear-sky), `pow` 10% and `exp` 6%.
- The solver takes 22.0 iterations a solve in the external mode, then 11.0,
  5.0 and 3.8 (10.5 on average): the external mode alone, 0.69 ms on one
  thread, sets the solves' wall time.
- Setup is 7 s (building the world from the heightmap) and output 0.6 s.
- At 20,252 cells the run makes 37 steps a second, 0.30 of speed 1, with 35%
  of its CPU time in the kernel.

### Thread scheduling and allocation in the dynamics (15.3, 15.4)

Bit-identical to the baseline. Steps a second at 2,562 cells:

| Commit | 15 threads | 8 threads | 4 threads |
| --- | --- | --- | --- |
| Baseline `22b0240` | 176 | 189 | 162 |
| 15.3, thread scheduling `83fbd5b` | 209 | 214 | |
| 15.4, no allocation in a step `2d60891` | 208 | 216 | 176 |

- 15.3: each phase of the dynamics is one parallel region with the layers
  (or the vertical modes) as its tasks, each running its layer's whole chain
  of operators; the couplings between layers are plain loops. A loop over one
  layer's cells or edges goes to the pool only when it is long enough to be
  split (8,192 elements), and otherwise runs where it is, waking no worker.
  The implicit right-hand side fell from 0.53 to 0.24 ms a step, the solves
  from 0.75 to 0.54, back-substitution from 0.22 to 0.14, humidity transport
  from 0.98 to 0.75 and the filter from 0.14 to 0.10.
- A parallel region still costs 50 to 70 µs on the critical path at 15
  threads, mostly waking sleeping workers, and the kernel's share of the CPU
  time is still 70%: the regions that remain are the floor of this design.
- 15.4: every array the dynamics used to allocate each step is owned by the
  stepper, the model, the transport or the solver. Worth 1 to 2%: allocation
  was never the cost at this grid (O-29).

### Fusion, solver, column physics and sampling (15.5 to 15.8)

Steps a second at 2,562 cells, each row on top of the one above. Every row
but the stencil gives results identical to the baseline, to the last byte of
every output, at every thread count tried.

| Commit | 15 threads | 8 threads | 10 threads |
| --- | --- | --- | --- |
| 15.3 and 15.4 `2d60891` | 208 | 216 | |
| 15.7 column physics and radiation, 15.8 sampling `2a475dd` | 285 | 306 | |
| 15.7 kinetic heating reads the moist physics' Exner functions `f2a56e5` | 293 | | 311 |
| 15.5 fused loops and merged regions `9b9ecb2` | 306 | | |
| 15.6 Helmholtz operator from a stencil `0a6ae45` | 302 to 328 | 342 | 345 to 347 |

One thread, with 15.7 and 15.8 alone: 53 to 79 steps a second.

- **15.7, column physics and radiation.** The all-sky and clear-sky fluxes
  are computed in one pass that shares the profile, the Planck emission of
  every level, the ozone transmissivities, and each slab whose optics are the
  same in both skies. Nothing is allocated per column; each of moisture,
  surface fluxes, radiation and the column tendencies is one parallel region
  (chunks of 8 columns, 128 for the column tendencies, measured against 16 to
  4,096); convective parcels are lifted four columns side by side; the
  surface exchange shares its logarithms. On one thread moisture fell from
  5.02 to 2.12 ms a step, a radiation call from 21.6 to 9.7 ms, surface
  fluxes from 1.99 to 1.66 ms. The kinetic heating reused the Exner functions
  the moist physics had just computed (column tendencies 0.36 to 0.23 ms).
- **15.8, sampling.** The zonal climatology computed each cell's Exner
  functions 16 times a sample, and the run built its per-cell fields twice:
  0.20 to 0.05 ms a step. The ocean's per-step code was left: 0.13 ms a step
  at 2,562 cells, 60% of it the gyres' solve.
- **15.5, fusion (O-12).** Operators have per-element forms, so one pass
  computes what several did: the dynamics' second layer region is 6 passes
  instead of about 16, a conjugate-gradient iteration is 4 passes instead of
  9, the back-substitution's region also does the mass fluxes, and the
  transport's last region also does the time filter. Mass fluxes and filter
  together fell from 0.23 to 0.01 ms a step.
- **15.6, solver (O-13).** The Helmholtz operator is applied from a per-cell
  stencil (a diagonal and one coupling per edge, the same number in both
  rows, so the matrix is exactly symmetric) instead of a gradient and a
  divergence: the solves fell from 0.51 to 0.29 ms a step on 8 threads.
  Iterations are unchanged (22.0, 11.0, 5.0 and 3.8 a solve by mode, 10.5 on
  average). This is the one change of the pass that alters results, at
  rounding level: the tolerance (1e-8), the preconditioner and the first
  guess are as before, and the golden hash was updated.
- The sum of the kinetic-energy dissipation used the pool's own order of
  additions, which depends on the thread count from 8,192 edges; it now adds
  in a fixed order. It feeds only the energy budget's printed line.

The stencil's year against the baseline's, and against a third year whose
solver differed within the same tolerance (an extrapolated first guess, not
kept): the differences are those of any two years.

| Final-year value | Baseline | Stencil | Third trajectory |
| --- | --- | --- | --- |
| Surface temperature (K) | 288.06 | 288.02 | 288.04 |
| Outgoing longwave (W m⁻²) | 228.2 | 228.1 | 228.1 |
| Precipitation (mm/day) | 3.44 | 3.45 | 3.45 |
| Northern Hadley cell (10⁹ kg/s) | 40.8 | 47.3 | 44.7 |
| Southern Hadley cell (10⁹ kg/s) | −59.8 | −56.7 | −52.1 |
| Northern Hadley edge | 26.3° | 26.1° | 26.2° |
| Southern jet (m/s) | 28.7 at −35.3° | 29.3 at −35.8° | 29.2 at −35.3° |
| Equator − pole (K) | 44.3 | 44.4 | 44.6 |
| Rain belt's seasonal swing | 7.6° | 8.0° | 7.7° |

Wall time by phase after 15.8, 2,562 cells on 10 threads (run `auto-2562-1`,
348 steps a second), against the baseline's best (8 threads), ms a step:

| Phase | Baseline, 8 threads | After, 10 threads |
| --- | --- | --- |
| Tendencies (physics, dynamics and hyperdiffusion side by side) | 1.58 | 0.83 |
| Implicit right-hand side | 0.35 | 0.19 |
| Helmholtz solves | 0.72 | 0.29 |
| Back-substitution, mass fluxes | 0.23 | 0.16 |
| Flux-corrected transport, time filter | 0.81 | 0.53 |
| Surface fluxes | 0.39 | 0.26 |
| Radiation | 0.74 | 0.25 |
| Ocean, sea ice, land | 0.18 | 0.18 |
| Health check, sampling, state copy | 0.23 | 0.13 |
| **A step** | **5.29** | **2.87** |

### Threads and idle workers (O-54)

The pool's workers yield and then sleep when they have no work, and a step is
a sequence of short parallel regions: every region wakes them and every gap
puts them back. That is the kernel time and the context switches of O-54.
Keeping workers spinning instead (looking for work in a loop, never
sleeping) was measured at both grids, results identical in every case.

2,562 cells, steps a second, after 15.6:

| Threads | 6 | 8 | 10 | 12 | 15 |
| --- | --- | --- | --- | --- | --- |
| Workers sleep | 328 | 342 | 345 | 342 | 326 |
| Kernel time (s) | 24 | 50 | 79 | 106 | 160 |
| Spinning workers (how many) | | 350 (4) | 348 (5) | | 355 (5), 349 (14) |

20,252 cells, the first 3,000 steps from rest, ms a step (repeats in the same
state of the machine; see the note on drift below):

| Threads | 1 | 5 | 8 | 10 | 12 | 15 |
| --- | --- | --- | --- | --- | --- | --- |
| Workers sleep | 75.4 | 20.5 | 17.0 | 16.5 | 16.1 | 16.2 to 17.4 |
| Context switches (millions) | 0 | 1.2 | 2.3 | 4.4 | 6.8 | 10 to 14 |
| All but one spinning | | 21.0 | | 15.3 | | 13.1 to 14.9 |
| Context switches (millions) | | 0.9 | | 1.4 | | 2.6 to 4.1 |

- At 20,252 cells spinning is 15 to 24% faster on 15 threads, in runs
  alternated with plain ones, for 5 to 14% more CPU time in all: the sleeping
  pool was already spending a third of its CPU time in the kernel.
- At 2,562 cells it gains 1 to 3% over the best plain thread count for twice
  the CPU time. The dynamics there has only its four layers to share out, so
  most spinners find nothing.
- Threads beyond 10 lose time at 2,562 cells; at 20,252 cells 10 and 15
  sleeping threads are equally fast, and 5 threads (the Super cores alone)
  reach 80% of 15.
- A spinner on every thread is slower than all but one (15.0 against 13.6 ms):
  the thread that runs the loop is one more than the cores. Twelve of 15 is
  the same as 14 within the noise. A pause of 200 spins between looks for
  work is no better than none, and 2,000 is worse.
- With every core spinning, a step's serial stretches run 10 to 25% slower
  (ocean transport 1.16 to 1.42 ms at 20,252 cells): they land on whichever
  thread took the step, more often a Performance core than a Super one.
  Threads can't be pinned without `unsafe` code or a new dependency.
- Running the whole time loop inside the pool changes nothing (16.2 and
  17.0 ms on 15 and 10 threads).
- Splitting the dynamics' loops finer than 4,096 elements, with spinning, is
  worth about 2% at 20,252 cells and was left.

**Adopted** (`a6a04ba`): the run sizes its own pool. From 8,192 cells, where
a layer's loops are split between threads, it takes every core and keeps all
but one spinning; below, it takes a thread for every 256 cells (10 at 2,562)
and lets idle ones sleep. `--threads` and `--idle spin|sleep` override it,
and fewer threads than cores turn the spinning off unless it is asked for.

### The default grid (20,252 cells)

2026-11-24 note: the default climate run has six layers since this date; the timings below
are on four and were not re-measured (the test suite's climate runs took about 1.4 times as
long on six: 77 s against 55 s, a shared machine, not a benchmark).

The same run as the baseline's: 1.1 years from rest, 49,818 steps.

| | Steps a second | ms a step | Share of speed 1 | User time (s) | Kernel time (s) | Context switches (millions) |
| --- | --- | --- | --- | --- | --- | --- |
| Baseline `22b0240`, 15 threads | 36.6 | 27.34 | 0.30 | 9,965 | 5,286 | 323 |
| After 15.6 `47981a9`, 15 threads | 55.4 | 18.05 | 0.45 | 6,470 | 3,170 | 199 |
| After 15.6, 10 threads | 56.2 | 17.81 | 0.45 | 5,772 | 1,350 | 76 |
| 14 of 15 threads spinning | 65.3 | 15.33 | 0.53 | 10,521 | 432 | 34 |

The spinning run's results are identical to the plain run's.

Wall time by phase, ms a step, in those runs:

| Phase | Baseline | After 15.6 | Spinning |
| --- | --- | --- | --- |
| Tendencies | 8.10 | 5.39 | 4.92 |
| Implicit right-hand side | 1.70 | 1.16 | 0.85 |
| Helmholtz solves | 6.41 | 2.78 | 1.69 |
| Back-substitution, mass fluxes | 0.96 | 0.99 | 0.67 |
| Flux-corrected transport, time filter | 4.03 | 2.82 | 2.15 |
| Surface fluxes | 1.66 | 1.21 | 1.28 |
| Radiation (every 15th step) | 1.23 | 0.47 | 0.53 |
| Ocean transport (every 15th step, one thread) | 1.03 | 1.16 | 1.42 |
| Ocean surface, land, budgets, humidity fill | 1.30 | 1.32 | 0.91 |
| Health check, sampling, state copy | 0.91 | 0.74 | 0.87 |
| **A step** | **27.34** | **18.05** | **15.33** |

On one thread a step is 75 ms (first 3,000 steps), so 15 threads make it 4.6
times faster asleep and 5.4 spinning: tendencies 7 times, surface fluxes and
radiation 10 times, the implicit right-hand side, the solves, the
back-substitution and the transport 3 to 5 times. The close-out has the
final figures.

### Single-threaded loops at large grids (15.8, `e64d918` to `788b5c3`)

After the threads spun, a fifth of a step at 20,252 cells was loops over the
cells or edges still on one thread. They now use the pool from 8,192
elements and are plain loops below. Results are identical: at 10,242 cells
against a run from before (on 15 threads spinning and on 4 sleeping) and at
2,562 cells against `auto-2562-1`, where the speed is unchanged (346 and 347
steps a second).

20,252 cells, the first 3,000 steps from rest, 15 threads with 14 spinning
(runs `lg-before` and `lg-final`, taken an hour apart on a warm machine;
radiation, which wasn't touched, differs by 2% between them):

| Phase (ms a step) | Before | After |
| --- | --- | --- |
| Physics tendency | 4.16 | 3.43 |
| of which column tendencies | 0.94 | 0.52 |
| Dynamics tendency, beside it | 4.16 | 4.00 |
| Hyperdiffusion, beside it | 3.78 | 3.36 |
| Budgets and lagged tendencies | 0.14 | 0.07 |
| Implicit right-hand side | 0.83 | 0.58 |
| Helmholtz solves | 1.61 | 1.66 |
| Back-substitution, mass fluxes | 0.63 | 0.42 |
| Flux-corrected transport | 1.56 | 1.25 |
| Negative-humidity fill | 0.24 | 0.08 |
| Ocean transport | 1.35 | 1.07 |
| Land and budgets | 0.27 | 0.08 |
| Health check | 0.45 | 0.08 |
| Diagnostics | 0.10 | 0.02 |
| **A step** | **13.92** | **11.61** |
| **Steps a second** | **71.8** | **86.1** |

Over the year the gain is 8.7% (65.3 to 71.0 steps a second); the
3,000-step window overstated it.

- The health check summarizes the fields side by side and scans in order
  only a state with a problem, so the error it reports is the same.
- Sums whose order matters (the land and water budgets, the humidity fill's
  totals) have their terms computed side by side into a kept buffer and are
  added in the old order.
- The implicit right-hand side, the back-substitution's θ and the interface
  mass fluxes do all layers in one region instead of a region per layer.
- A loop that is split (8,192 elements or more) is handed out in pieces of
  1,024 instead of 4,096: 5% of a step, measured; 512 gained nothing more.
- Ocean transport: the gyre solver keeps its vectors and does its matrix
  products and updates on the pool; advection and diffusion gather per cell
  in the links' order. The solve is still 94% of the transport, half of that
  its ILU preconditioner on one thread (O-49).

### Drift on the day

From the afternoon of 2026-11-17, after about three hours of all-core load,
the same run was about 7% slower than in the morning and repeats differed by
several percent (15 threads at 20,252 cells: 16.2, then 16.7 to 17.4 ms; the
2,562-cell run on 15 threads: 302 straight after the test suite, 321 to 328
otherwise). `pmset -g therm` recorded no warning. Comparisons above are
between runs alternated in the same state. **The close-out on a cold machine
showed that full-year runs had lost little to it.**

### Measured and not adopted

- An extrapolated first guess for the solver (twice the last solution minus
  the one before): iterations rose in every mode (642,056 to 648,689 a year
  in all). The last two solutions are of alternating leapfrog levels.
- Pipelining the physics a step behind the dynamics, a longer radiation
  interval, a thinner clear-sky calculation, coarser parcel steps, tabulated
  saturation, Planck and `pow`, a looser solver tolerance: each changes the
  model's results for a few percent, and speed 2 didn't need them.
- Computing the next step's dynamics tendencies beside the physics' advance:
  the advance is shorter than those tendencies on four steps in five, so
  nothing is saved.
- Left for a decision, each changing results at rounding level or more, with
  estimated gains at 20,252 cells (of 11.6 ms a step): the solvers' dot
  products in pieces of 1,024 instead of 4,096 (0.2 to 0.5 ms in the
  Helmholtz solves, 0.1 ms in the gyres'); the gyre preconditioner
  multiplying by a stored reciprocal (0.05 to 0.1 ms) or made parallel (up
  to 0.4 ms, with other iteration counts).

### Close-out (15.9, commit `38f884e`, 2026-11-19)

Conditions as above for 2026-11-19. Final code against the baseline.

**2,562 cells**, one model year from the restart file (15,340 steps). Three
runs with the run's own choice of threads (10, idle ones sleep): 350, 345 and
346 steps a second. The median is 346, 2.89 ms a step, 1.18 of speed 2 (294).
The baseline's best was 189 (8 to 10 threads) and 176 on all 15.

| Threads | 1 | 4 | 8 | 10 (the run's choice) | 15 | 15, 14 of them spinning |
| --- | --- | --- | --- | --- | --- | --- |
| Baseline `22b0240`, steps a second | 53 | 162 | 189 | 189 | 176 | not measured |
| Final `38f884e`, steps a second | 97 | 295 | 344 | 346 | 331 | 351 |
| Final user time (s) | 175 | 186 | 220 | 232 | 262 | 630 |
| Final kernel time (s) | 0.5 | 5 | 49 | 77 | 153 | 17 |
| Final context switches (millions) | 0.07 | 1.4 | 3.9 | 6.2 | 11.2 | 1.5 |

The baseline at 10 threads had 414 s of user time and 143 s of kernel time; at
15 threads, 470 s and 302 s. Four threads alone now reach speed 2 (295).
Results of `final-2562-1`, `final-2562-t1` and `final-2562-spin` are
identical, to the last byte of every output, to `auto-2562-1` (the run of
2026-11-17 after 15.6).

Wall time by phase, ms a step (rows as in the baseline's table):

| Phase | Baseline, 1 thread | Final, 1 thread | Baseline, 8 threads | Final, 10 threads |
| --- | --- | --- | --- | --- |
| Physics tendency: moisture | 5.02 | 2.16 | 1.03 | 0.45 |
| Physics tendency: column tendencies | 0.57 | 0.13 | 0.40 | 0.17 |
| Dynamics tendency | 1.08 | 1.01 | 1.08 | 0.66 |
| Hyperdiffusion | 1.09 | 0.53 | 0.39 | 0.46 |
| Implicit right-hand side | 0.57 | 0.34 | 0.35 | 0.19 |
| Helmholtz solves (with the interface ratios) | 2.03 | 0.93 | 0.72 | 0.29 |
| Back-substitution | 0.19 | 0.23 | 0.14 | 0.15 |
| Humidity transport | 1.26 | 0.92 | 0.79 | 0.52 |
| Time filter and fixers | 0.10 | 0.02 | 0.13 | 0.03 |
| Surface fluxes | 1.99 | 1.62 | 0.39 | 0.26 |
| Radiation (every 5th step) | 4.32 | 1.90 | 0.74 | 0.25 |
| Ocean, sea ice, land | 0.16 | 0.17 | 0.18 | 0.19 |
| Health check, sampling, state copy | 0.20 | 0.13 | 0.23 | 0.13 |
| **A step** | **18.87** | **10.32** | **5.29** | **2.86** |
| **Steps a second** | **53** | **97** | **189** | **350** |

The 10-thread column is the first of the three runs (350 steps a second). On
threads the physics, the dynamics tendency and the hyperdiffusion run side by
side, so the tendencies take 0.82 ms, not their sum. The mass fluxes moved
from the transport into the back-substitution's region, and the filter's layer
work into the transport's.

Profile on 10 threads (`final-profile-2562`): 330 s of CPU time sampled, 62% of
it in the kernel (the idle pool: yielding 30%, sleeping and waking 29%, plus a
few percent of signalling and locks), against 72% of about 800 s on 15 threads
at the baseline. In the model's own code the largest are the convective parcel
lift (3.6%), `exp` (2.5%), `pow` (2.3%) and the longwave transfer (2.2%).

**20,252 cells**, 1.1 years from rest, 49,818 steps (the baseline's run).

| | Steps a second | ms a step | Share of speed 1 (124) | User time (s) | Kernel time (s) | Context switches (millions) |
| --- | --- | --- | --- | --- | --- | --- |
| Baseline `22b0240`, 15 threads | 36.6 | 27.34 | 0.30 | 9,965 | 5,286 | 323 |
| Final, the run's choice (15 threads, 14 spinning) | 71.0 and 71.7 (two runs) | 14.09 | 0.57 | 9,657 | 424 | 25 |
| Final, `IDLE=sleep` (15 threads sleeping) | 59.8 | 16.72 | 0.48 | 7,279 | 2,838 | 142 |

The second run of the run's choice (`final-20252-2`) took 694.8 s: 71.7 steps a
second, user time 9,751 s, kernel time 411 s, 20 million context switches. The
table's other columns are the first run's. Both give results identical to
`spin-20252-cold` (the run of 2026-11-17 after 15.6), so every change after
15.6 is bit-identical at this grid too. The run is 1.94 times faster than the
baseline for 34% less CPU time in all (10,081 s against 15,251). A default
nine-year run at this grid (407,610 steps) takes about 1.6 hours instead of
3.1. Spinning is worth 59.8 to 71.0 steps a second over a year (+19%).

Phases, ms a step:

| Phase | Baseline | Final (spinning) | Final (sleeping) |
| --- | --- | --- | --- |
| Tendencies (physics, dynamics, hyperdiffusion side by side) | 8.10 | 4.80 | 5.12 |
| Implicit right-hand side | 1.70 | 0.70 | 0.70 |
| Helmholtz solves | 6.41 | 1.99 | 3.65 |
| Back-substitution, mass fluxes | 0.96 | 0.51 | 0.51 |
| Flux-corrected transport, time filter | 4.03 | 2.01 | 2.24 |
| Surface fluxes | 1.66 | 1.29 | 1.28 |
| Radiation (every 15th step) | 1.23 | 0.53 | 0.50 |
| Ocean transport (every 15th step) | 1.03 | 1.25 | 1.49 |
| Ocean surface, sea ice, land, budgets, humidity fill | 1.30 | 0.57 | 0.81 |
| Health check, sampling, state copy | 0.91 | 0.37 | 0.41 |
| **A step** | **27.34** | **14.09** | **16.72** |

On one thread, the first 3,000 steps from rest (`final-20252-t1`) take 78.0 ms
a step (12.8 steps a second). The same 3,000 steps with the run's choice of
threads (`final-20252-3000`) take 13.2 ms (76 steps a second), so 15 threads are
5.9 times one. Per phase on one thread, in ms: moisture 16.7, column tendencies
1.3, dynamics tendency 9.8, hyperdiffusion 6.2, implicit right-hand side 4.1,
Helmholtz solves 7.4, back-substitution 2.6, flux-corrected transport 8.4,
surface fluxes 11.8, radiation 5.0, ocean transport 1.1.

**The target at 20,252 cells.** Speed 1 (a model day a second, 124 steps a
second, 8.06 ms a step) is not in reach on this machine with this design: one
thread needs 78 ms a step, so 15 cores would have to be worth 9.7 threads, and
they are worth 5.9 (5 fast cores and 10 slower; the dynamics' phases gain 3 to
5 times, the column physics 10). The target is set at half of speed 1, a model
day in two seconds (62 steps a second), and is met at 71. What is left to gain
without changing the model is small: the rounding-level solver changes listed
above (2 to 5%).

**Speed 3 at 2,562 cells** (a model month a second, about 1,260 steps a second,
0.79 ms a step) is out of reach: one thread needs 10.3 ms a step, so the cores
would have to be worth 13 threads, and the run's 10 threads are worth 3.6 at
this grid, where the dynamics has four layers to share out (O-55).

No accuracy was traded anywhere in the pass: every change is bit-identical
except the Helmholtz stencil (rounding level, same tolerance, climate equal
within year-to-year noise).

Runs kept in `output/m2.15`: `base-2562-1`, `base-20252-cold`,
`profile-base-2562`, `auto-2562-1`, `spin-20252-cold`, `lg-ref`,
`final-2562-1`, `-2`, `-3`, `final-2562-t1`, `-t4`, `-t8`, `-t15`,
`final-2562-spin`, `final-profile-2562`, `final-20252`, `final-20252-2`,
`final-20252-sleep`, `final-20252-t1`, `final-20252-3000`, `restart/`,
`RUNS.txt` and `results.tsv`.

### Thread priority on macOS (15.10, 2026-11-19): measured, not adopted

Apple Silicon has no call that pins a thread to a core. A thread can only
declare a quality-of-service class, which the scheduler weighs when it
places threads on the 5 Super and the 10 Performance cores. The experiment:
the main thread, which runs the time loop, becomes the pool's first worker
(so a step's serial stretches always run on it) and takes a higher class than
the other workers. Conditions as at the close-out, the same afternoon;
results identical to the close-out's.

2,562 cells, one model year, 10 threads that sleep when idle; steps a second
in two alternated rounds:

| Layout | Round 1 | Round 2 |
| --- | --- | --- |
| As shipped: the loop on the main thread, outside the pool | 348 | 336 |
| The main thread as the pool's first worker | 340 | 338 |
| The same, main thread user-interactive, workers user-initiated | 342 | 347 |
| The same, main thread user-interactive, workers utility | 206 | 203 |
| The same, main thread user-initiated, workers utility | 251 | 219 |

20,252 cells, the first 10,000 steps from rest, 15 threads with 14 spinning;
ms a step, and the ocean transport's share of it (a serial stretch: 1.11 ms
on one thread):

| Layout | Round 1 | Round 2 | Ocean transport |
| --- | --- | --- | --- |
| As shipped | 13.03 | 12.79 | 1.16, 1.16 |
| The main thread as the pool's first worker | 13.17 | 14.60 | 1.16, 1.39 |
| The same, main thread user-interactive, workers user-initiated | 12.57 | 12.90 | 1.11, 1.14 |

- The classes do steer the scheduler here: with the higher class the serial
  stretches run at one-thread speed, and workers of the utility class make
  the run 30 to 40% slower.
- The gain is 1.4% of a step at 20,252 cells, less than the 2% between
  repeats, and nothing at 2,562 cells. The shipped layout was losing less
  to this than the 10 to 25% on single phases had suggested.
- Without a class, moving the main thread into the pool is worse: in one run
  of two it sat on a slow core throughout (14.60 ms).
- It needs the first `unsafe` block in the workspace (a call into
  `libpthread` through the `libc` crate). Not worth it for 1%.

### The yardstick for a change to the model (15.11, 2026-11-19)

A trade of accuracy for speed changes the model's answers. The question for
each trade is whether its change is larger than the difference between two
runs of the unchanged model that differ only by chance. The yardstick
measures that difference, so that a trade is set against it.

The members are default Earth runs (`fms-climate run`, nine years from rest,
ETOPO heightmap) that differ only in CO₂: member n has 420 + n × 0.0001 ppm
(member 0 is the model as it is). The change in forcing is about a millionth
of a watt per square metre, enough to send the weather down another path.
Every diagnostic is of the run's last year. There are ten members at 2,562
cells (`y2562-0` to `y2562-9`) and eight at 10,242 cells (`y10242-0` to
`y10242-7`), all under `output/m2.15/yardstick/`, each command in `RUNS.txt`
there. One control, `control-co2x2`, is 2,562 cells with CO₂ doubled
(`--co2 840`), a change that should stand out. The runs were made on
2026-11-19, 15:42 to 21:58 IST: 19 runs, one at a time, about six hours in
all, on the machine and build of the close-out. The machine was in ordinary
use and warm, so no timing here is a benchmark. The climate outputs do not
depend on the machine's state (results are bit-identical on any number of
threads). The runs take 356 MB and are kept until 15.17.

```sh
scripts/yardstick.sh member <cells> <n>
scripts/yardstick.sh trial <cells> <label> [n] [-- options...]
scripts/yardstick.sh compare <label>... [-- options...]
python3 scripts/compare_runs.py TRIAL_DIR... --against MEMBER_DIR...
```

`member` runs member n. `trial` runs the default run with other options, as
member n (default 0). `compare` compares runs with the members on their grid
(a member under comparison is left out of the members). `compare_runs.py`
does the comparison, with the Python standard library only: `--all` prints
every quantity, `--top N` sets the lines per list, `--self-test` checks it on
synthetic runs.

#### How a run is compared

- 42 scalars: the rows of `circulation.csv` that are not counts, global
  annual means from `monthly_zonal.csv`, ice cover by hemisphere with its
  monthly maximum and minimum, and the ocean heat transport's maximum,
  minimum and value at the equator. z = (trial − members' mean) / (members'
  standard deviation × √(1/trials + 1/members)). A scalar stands out when
  |z| > 3 and the trial is outside the members' range.
- 91 patterns: every column of `zonal_mean.csv`, `annual_cells.csv`,
  `monthly_zonal.csv`, `ocean_heat_transport.csv` and `overturning.csv`. The
  trial's RMS distance from the members' mean is set against the members' own
  (each member's RMS distance from the mean of the others). A pattern stands
  out when the ratio is above 2 and the distance is above the largest
  member's.
- 11 counts and months: numbers of cells, jets and westerly belts, the months
  of the rain belt's extremes, latitudes that snap to a grid band. They are
  listed beside the members' values and starred when the trial takes a value
  no member has. No z.
- The report ends with how many scalars and patterns stand out, beside the
  same count for each member against the other members (this needs at least
  four members). Twenty headline scalars and five headline patterns are
  always printed.

#### 2,562 cells: ten members

Each run took 397 to 401 s (345 to 348 steps/s) with the machine in ordinary
use. A member against the other nine: 0 to 2 of 42 scalars stand out (mean
0.5), 0 to 2 of 91 patterns (mean 0.3), no count or month with a value no
other member has. With five members the same check gave 2 to 10 scalars (mean
5.8): five are too few. A standard deviation from four runs is itself
uncertain by about 40%.

Members' mean ± standard deviation, and range, of the run's last year. The
10,242-cell columns are for the eight members there (below).

| Quantity | 2,562: mean ± s.d. | 2,562: range | 10,242: mean ± s.d. | 10,242: range |
| --- | --- | --- | --- | --- |
| Global surface temperature (K) | 288.05 ± 0.077 | 287.93 to 288.17 | 287.75 ± 0.10 | 287.63 to 287.96 |
| Global precipitation (mm/day) | 3.438 ± 0.008 | 3.426 to 3.449 | 3.370 ± 0.008 | 3.358 to 3.384 |
| Outgoing longwave (W/m²) | 228.17 ± 0.22 | 227.75 to 228.58 | 226.76 ± 0.27 | 226.42 to 227.32 |
| Absorbed shortwave (W/m²) | 228.41 ± 0.21 | 228.05 to 228.70 | 227.20 ± 0.25 | 226.97 to 227.70 |
| Cloud cover | 0.6214 ± 0.0016 | 0.6192 to 0.6238 | 0.6346 ± 0.0012 | 0.6330 to 0.6368 |
| Sea-ice cover, north | 0.0414 ± 0.0009 | 0.0403 to 0.0430 | 0.0451 ± 0.0012 | 0.0434 to 0.0468 |
| Sea-ice cover, south | 0.0051 ± 0.0005 | 0.0044 to 0.0059 | 0.0072 ± 0.0008 | 0.0058 to 0.0083 |
| Hadley cell strength, north (10¹⁰ kg/s) | 4.60 ± 0.35 | 4.08 to 5.29 | 6.91 ± 0.46 | 6.24 to 7.41 |
| Hadley cell strength, south (10¹⁰ kg/s) | −5.38 ± 0.47 | −6.02 to −4.65 | −5.36 ± 0.34 | −5.67 to −4.77 |
| Hadley cell edge, north (°) | 26.2 ± 0.5 | 25.4 to 27.1 | 26.3 ± 0.4 | 25.7 to 26.8 |
| Hadley cell edge, south (°) | −24.4 ± 0.4 | −25.1 to −23.5 | −24.2 ± 0.3 | −24.6 to −23.7 |
| Jet speed, north (m/s) | 25.9 ± 0.6 | 25.3 to 26.9 | 27.6 ± 0.7 | 26.6 to 28.5 |
| Jet speed, south (m/s) | 29.3 ± 0.7 | 27.9 to 29.8 | 32.3 ± 1.0 | 31.1 to 33.7 |
| Jet latitude, north (°) | 55.5 ± 12.6 | 31.2 to 63.2 | 54.6 ± 13.6 | 32.2 to 63.3 |
| Jet latitude, south (°) | −34.7 ± 0.7 | −35.9 to −34.0 | −37.1 ± 0.7 | −37.9 to −35.8 |
| Equator-to-pole contrast (K) | 44.2 ± 0.2 | 43.9 to 44.5 | 45.1 ± 0.3 | 44.7 to 45.6 |
| Rain belt's annual swing (°) | 7.5 ± 0.6 | 6.4 to 8.4 | 6.8 ± 0.5 | 5.8 to 7.3 |
| Ocean heat transport, northward maximum (PW) | 0.630 ± 0.029 | 0.585 to 0.668 | 0.624 ± 0.035 | 0.584 to 0.678 |

Things the members disagree on by chance, so a trade is not judged on them:

- The northern jet's latitude has two values: near 31° in some members and
  near 62° in the others (the run reports the stronger of a subtropical and a
  polar jet, which are close in strength). Five members have one northern jet,
  five have two.
- The northern Hadley cell's latitude is 16.9° in six members and 11.25° in
  four (it snaps to a band).
- The month of the rain belt's northern extreme is May in seven and June in
  three; of the southern, November in six and December in four.
- Hadley cell strength varies by 8% (one standard deviation) between members.

Pattern noise (a member's RMS distance from the mean of the others):
zonal-mean surface temperature 0.22 K, per-cell surface temperature 0.62 K,
per-cell precipitation 0.54 mm/day, per-cell cloud cover 0.034, zonal-mean
upper wind 0.72 m/s, zonal-mean lower wind 0.19 m/s.

#### The control: CO₂ doubled, 2,562 cells

21 of 42 scalars and 65 of 91 patterns stand out; the northern hemisphere has
2 circulation cells where every member has 4.

- Global surface temperature +2.91 K (z = 36), ocean mixed layer +2.14 K,
  precipitation +0.118 mm/day (+3.4%, z = 15), cloud cover +0.040 (z = 24).
- Sea-ice cover: north 0.0414 to 0.0233, south 0.0051 to 0.0013; ice-free in
  both hemispheres in the month of least ice.
- Equator-to-pole contrast −3.7 K (z = −16); southern jet +5.7 m/s (z = 8).
- Not standing out, rightly: outgoing longwave (+0.17 W/m², z = 0.7) and
  absorbed shortwave (+0.03, z = 0.1), since the run is near balance again
  after nine years; the ocean heat transport's maximum (z = 0.0); the rain
  belt's mean latitude and swing.
- Largest pattern ratios: zonal-mean water vapour 27 times the members'
  noise, clear-sky surface longwave 24, ocean mixed-layer temperature 22;
  zonal-mean surface temperature 15 (largest change +11.8 K at 87° N);
  per-cell surface temperature 5.5.
- Per-cell precipitation (ratio 1.19) and per-cell cloud cover (1.94) do not
  stand out: at single cells one year's weather noise is as large as the
  change.

#### 10,242 cells: eight members

Each run took 2,200 to 2,288 s (125 to 130 steps/s, about 1.45 model days a
second) with the machine in ordinary use and warm after hours of runs. This
is a guide to the speed there, not a benchmark (the one earlier figure at
this grid was 114 steps/s on 2026-11-17, before the large-grid loops of
15.8).

A member against the other seven: 0 to 6 of 42 scalars stand out (mean 1.1;
the eight counts are 6, 0, 0, 0, 0, 0, 2, 1), 0 to 2 of 91 patterns (mean
0.2).

- The 6 are one event: member 0 is 0.23 K warmer than the other seven
  (z = 3.3), and global surface, air, mixed-layer and deep-ocean temperature,
  outgoing longwave and absorbed shortwave move together. Count such a group
  once.
- With four members the same check gave 11, 2, 3 and 0 scalars: four are too
  few. (The first three members after member 0 agreed on absorbed shortwave
  to 0.02 W/m² by chance, against 0.25 for all eight.)

The means, standard deviations and ranges of all eight are in the table
above. The spread is about the same size as at 2,562 cells. By chance here
too: one northern jet in five members and two in three (its latitude near 32°
or near 62°); one, two or three northern westerly belts; the rain belt's
northern extreme in May in seven members and April in one, its southern in
November in seven and December in one. The Hadley cell's latitude and the
number of cells are the same in all eight (14.1°; 3 south, 4 north).

Pattern noise: zonal-mean surface temperature 0.23 K, per-cell surface
temperature 0.62 K, per-cell precipitation 0.51 mm/day, per-cell cloud cover
0.030, zonal-mean upper wind 0.83 m/s, zonal-mean lower wind 0.25 m/s.

#### How a trade is judged

- Run the trade as a trial at 2,562 cells (about seven minutes) and compare.
- If the counts of scalars and patterns standing out are within the members'
  own (0 to 2 scalars and 0 to 2 patterns at 2,562 cells; at 10,242 cells 0
  to 2 scalars, or one group that moves together, and 0 to 2 patterns), the
  trade is not distinguishable from chance in a one-year diagnostic: it is
  accepted on accuracy.
- If more stand out, the size of each change is set against the model's error
  against observations (M2.16 measures that) and the size of known responses
  (the control): a change of a few standard deviations in a quantity whose
  standard deviation is 0.08 K is still small. The lead decides trade by
  trade, and records the changes.
- Where one trial is borderline, a second trial as another member
  (`trial <cells> <label> 1`) is compared together with the first: the tool
  takes the mean of the trials, whose chance spread is smaller.
- 15.15 (the physics' own step) changes nothing at 2,562 cells and is judged
  at 10,242.

### The trades (15.12 to 15.16, 2026-11-20)

Each trade of accuracy for speed on the branch `performance`, judged against
the yardstick above. All trials are nine-year default Earth runs made by
`scripts/yardstick.sh trial` and compared with `scripts/yardstick.sh compare`
against the 15.11 members. Folders are under `output/m2.15/yardstick/`, the
commands in `RUNS.txt` there.

Conditions: 2026-11-20, evening, the machine of the close-out. It was shared
and warm all evening: runs back to back for hours, other work on it, and
during 15.15 and 15.16 an implementer building, testing and profiling in a
second worktree at the same time. **The timings here are indicative only.**
The accuracy comparisons do not depend on timing. Proper timings wait for the
15.17 close-out, on a cool machine. The unchanged model, for reference: about
400 s at 2,562 cells (345 steps/s, 10.5 conjugate-gradient iterations a
solve) and 2,200 to 2,290 s at 10,242 cells (125 to 130 steps/s, 9.7
iterations). A member against the others: 2,562 cells 0 to 2 of 42 scalars
and 0 to 2 of 91 patterns; 10,242 cells 0 to 2 scalars (6 for one warm
member, one group moving together) and 0 to 2 patterns.

| Step | Trade | Grid judged | Scalars / patterns standing out | Saving (indicative) | Outcome |
| --- | --- | --- | --- | --- | --- |
| 15.12 | Step for 100 m/s | 2,562; 10,242 | 2 / 3 (two trials); blew up at 10,242 | 12% at 2,562 | Rejected |
| 15.13 | Gyres every 5 days | 2,562 | 2 / 0 (two trials) | 2.4% | Default |
| 15.14 | Solver tolerance 1e-6 | 2,562 | 2 / 0 (two trials) | 3.1% | Default |
| 15.15 | Physics every half hour | 10,242 (with 15.13, 15.14) | 0 / 1 | 12% at 10,242, 0 at 2,562 | Default |
| 15.16 | Exner, saturation and Planck tables | 2,562 | 0 / 0 (two trials) | 14% of a one-thread step at 2,562 | Kept (the code itself, not an option) |
| 15.16 | Parcel step 0.1 | column test | fails the 0.05 K rule (4.6 K) | none | Rejected |

The combined effect is not measured here; it is in the close-out of 15.17
(below). Together the kept trades are about 12% of a nine-year run at 2,562
cells on four threads (353 s against about 400 s).

#### 15.12: a time step for a design wind of 100 m/s (`--max-wind 100`)

The step comes from the design wind at Courant 0.6 (the default is 120 m/s).

2,562 cells:
- 100 m/s: the step is 2,469 s (35 a day) against 2,057 s (42). Two trials
  (`w100-2562`, `w100-2562-b`) took 352.0 s and 352.1 s against about 400 s:
  12% less (327 steps/s). Each solve takes 12.6 iterations against 10.5, the
  longer step making it harder; the hyperdiffusion coefficient is 1.46e16
  against 1.75e16.
- The first trial alone: 0 scalars, 3 patterns. The two together: 2 scalars
  (precipitation +0.0244 mm/day = +0.7%, z = 4.1; the latitude of the southern
  westerlies +3.9°) and 3 patterns (the zonal mean of upper relative humidity;
  upper temperature, RMS 0.28 K with 1.1 K at 87° N; the surface residual of
  the overturning). One of the two trials has 2 cells in the northern
  hemisphere's overturning where every member has 3. Just beyond the members'
  own on patterns (3 against 0 to 2).
- 90 m/s (`w90-2562`): 327.6 s, 0 scalars, 10 patterns (changes of 2 to 4
  W/m² in the zonal-mean shortwave and cloud fields). Clearly beyond.

10,242 cells, 100 m/s (`w100-10242`): the step is 1,200 s (72 a day) against
993 s (87). The run blew up on day 2138.57 (year 6): layer 3's potential
temperature went to −78.6 K at cell 1589 (56.81° N, 91.93° W). The last healthy
state had a largest wind of 111.3 m/s, in the lower layer near that cell,
against the run's own wind limit of 166.7 m/s at that step (`--max-wind` /
0.6), so the wind's Courant number was not the cause.

Rejected, and the default stays 120 m/s. The result at 2,562 cells is
borderline and at 10,242 cells the longer step is not stable. Repeated on
2026-11-21 with a trace of every step around the cell
(`output/m2.15/w100-blowup/`): the cause is the semi-implicit split's
stability condition, tripped by a jump of 77 K in potential temperature
between the two lowest layers. The unchanged model reaches the same jumps
(78.6 K at most in nine years, `output/m2.15/jump-probe-120/`) with no such
growth, so the limit on the step for these columns lies between 993 s and
1,200 s (O-56).

#### 15.13: the gyres solved every five days (`--ocean-gyre-interval 5`)

Trials `gyre5-2562` and `gyre5-2562-b`, run with `--ocean-gyre-interval 5`:
1 scalar and 0 patterns, and 1 and 0, alone; together 2 scalars (the latitude
of the northern westerlies, a noisy quantity; the northern edge of the trades
+1.7°) and 0 patterns. Within the members' own.

The ocean transport phase went from 18.5 s to 9.2 s of a run of about 386 s,
about 2.4% of it (the second trial took 387.0 s; the first, 474.1 s, shared the
machine and is not a timing).

Adopted as the default of `fms-climate run` (`--ocean-gyre-interval 1` solves
daily again). The library's `GyreParams::default()` stays at one day.

#### 15.14: the Helmholtz solver stops at 1e-6 (`--solver-tolerance`)

Trials `tol6-2562` and `tol6-2562-b`, run with `--solver-tolerance 1e-6`:
2 scalars and 0 patterns, and 0 and 0, alone; together 2 scalars (cloud cover
−0.004, z = −3.3; the speed of the northern westerlies +0.6 m/s) and 0
patterns. Within the members' own.

Iterations a solve fell from 10.5 to 7.0 and the Helmholtz phase from 40.8 s
to 28.9 s of a run of about 386 s, about 3.1%. The runs took 386.7 s and
386.2 s against about 400 s.

Adopted as the default of the CLI's runs, which take the dynamics options
(`run`, `baroclinic`, `held-suarez`). The library's
`LayeredSemiImplicitOptions::default()` stays at 1e-8 (O-13).

#### 15.15: the column physics on its own step (`--physics-interval`)

The moist physics and the surface fluxes run every m steps, m = round(1800 s /
step), at least 1 and at most the radiation's number of steps; the radiation's
steps are rounded down to a multiple of m. m is 1 at 2,562 cells (step 2,057 s:
nothing changes, bit for bit), 2 at 10,242 (993 s) and 3 at 20,252 (697 s). In
between their rates are held, stored per unit area so the budgets close
exactly. Tests: energy and water close with m = 2 (energy residual −0.122 W/m²
against −0.081 at m = 1, limit 0.15; water 1.6e-14); a restart from a held
step is bit for bit.

Judged at 10,242 cells, where m = 2. The trial `trades-10242` is the run's new
defaults, that is 15.13, 15.14 and 15.15 together (commit `8bfb836`): 0 of 42
scalars and 1 of 91 patterns (land snow, ratio 2.04 against the threshold of
2, the largest difference at 63.61° N, 42.46° W, in southern Greenland), and
no count or month with a value no member has. Within the members' own (0 to 2
patterns), so all three hold at 10,242 cells too and needed no separate
trials. Solves take 6.0 iterations (9.7 before).

Timing: short runs at 10,242 cells, 4 threads, 3000 steps, busy machine: 14.37
to 12.68 ms a step (12%); the moist physics 3.80 to 1.98 ms, the surface
fluxes 1.85 to 0.97 ms. The nine-year trial's wall time (4,014 s, 71 steps/s)
is not a timing: the 15.16 implementer was building, testing and profiling on
the same machine throughout. No effect at 2,562 cells (m = 1).

Adopted as the default (30 minutes; 0 for every step).

#### 15.16: tables and powers

Commits `ecf53e2`, `aa2d409` and `8df8636`. Profile and timings: one thread,
2,562 cells, 4,000 steps, ms a step, on the busy machine. Before, the profile
showed libm `exp` at 9.4% of the loop (layer saturation 3.0%, longwave
transmission 2.0, the surface exchange's saturation 1.0, radiation set-up 0.9,
parcel lift 0.7, Planck tail 0.7, interface humidity 0.5) and libm `pow` at
9.1% (Exner functions 5.9, boundary layer top 1.6, radiation set-up 0.8,
surface-flux mean pressure 0.6).

1. Exner functions with one `pow` a column (`ecf53e2`): Π(σ p_s) = σ^κ Π(p_s)
   with σ^κ memoized per κ; the surface layer's mean height and the boundary
   layer top's profile factor from the layers' fixed mean levels, with no
   `pow` or `ln` a column. A rounding-level change. The loop 15.56 to 14.50
   and 15.49 to 13.99 ms; surface fluxes 2.43 to 1.82; moisture 3.19 to 3.03;
   dynamics 1.58 to 1.43.
2. Saturation vapour pressure from the Hermite table (`aa2d409`) for the layer
   saturation, the interface humidity ratios of the humidity transport, the
   radiation's water, the surface exchange and the moist physics' surface air;
   diagnostics, set-up and tests keep the formula. Largest relative error
   against the formula 2.8e-9 (asserted below 1e-8). The loop 14.24 to 13.83
   and 14.27 to 13.95 ms.
3. Planck emission from a table (`8df8636`): the Planck tail tabulated in x =
   c₂ν/T (0 to 32 in steps of 1/16, Hermite; the formula beyond 32), not in T,
   because the CO₂ band's edges move with each column's band width. Each band's
   fraction is within 1.8e-9 of the formula's for 150 to 350 K and CO₂ widths 0
   to 400 cm⁻¹ (asserted below 1e-8). Radiation 2.80 to 2.32 ms a step; the
   loop 13.93 to 13.34 and 13.92 to 13.42 ms.

Together, base and final run back to back twice: 15.566 and 15.284 to 13.303
and 13.314 ms a step at one thread, about 14%. The golden hash of
`crates/atmos/tests/climate.rs` went from 0x3977b48fad366a89 to
0x86869ffc515b37af (through 0x238102b9836e4a86 and 0x31898a3e064ce161).

Yardstick, 2,562 cells, trials `tables-2562` and `tables-2562-b` at `8df8636`
(so they also carry the 15.13 and 15.14 defaults; 15.15 does nothing at this
grid): alone 1 scalar and 0 patterns, and 0 and 0; together 0 of 42 scalars
and 0 of 91 patterns, and no count or month with a value no member has. The
runs took 353.0 s and 352.9 s (391 steps/s, 7.0 iterations a solve) against
about 400 s (345 steps/s) for the unchanged model and about 386 s with 15.13
and 15.14 alone. Within the members' own: the three table changes are kept.
All the kept trades together are about 12% of a nine-year run at 2,562 cells
on four threads (indicative).

Coarser steps for the convective parcel (0.1 instead of 0.05 in ln p):
rejected, nothing committed. The rule was a largest temperature difference of
a lifted parcel of at most 0.05 K; the measurement was 4.64 K against a fine
reference (step 0.005) and 8.32 K against step 0.05. It also found a
first-order error in the parcel lift at the lifting condensation level, parked
as O-57. Largest error of parcels from 1000 hPa, 250 to 310 K, lifted to 900
to 200 hPa, against a reference of step 0.0005, by starting relative humidity:

| Relative humidity | Step 0.1 | 0.05 (the model's) | 0.005 | 0.001 |
| --- | --- | --- | --- | --- |
| 0.3 | 1.61 K | 1.05 K | 0.19 K | 0.039 K |
| 0.6 | 4.99 K | 3.21 K | 0.35 K | 0.075 K |
| 0.9 | 4.22 K | 4.11 K | 0.28 K | 0.093 K |
| 1.0 | 0.103 K | 0.055 K | 0.040 K | 0.039 K |

Left on the table (measured in the profile after these; shares of a
one-thread step at 2,562 cells), not done:
- exp(−τ) in the longwave, 2.2%: the four k-terms of a water interval share τ
  with scales 10, 1, 0.1 and 0.01, so one `exp` and integer powers would do
  (relative error about 1e-13).
- The one `pow` a column left in the Exner functions, 1.2%: the dynamics,
  moist physics, surface fluxes and radiation each compute it every step;
  it could be shared (bit-identical).
- `pow` in the radiation's set-up, 1.1%: the cloud sheets sit at fixed σ, so
  the factors are constants (bit-identical).
- `exp` and `ln` in the parcel lift's set-up, 1.1%: the spans are the same in
  every column.
- The saturation table's own look-up is now 3.5% of the loop.

### Close-out of the trades (15.17, 2026-11-22)

The kept trades together, on the branch `performance`, against the model of
15.9. Timings from `scripts/perf.sh`, climate from `scripts/yardstick.sh
compare`. Folders are under `output/m2.15/`.

Conditions: 2026-11-22, 08:27 to about 13:00 IST. Apple M5 Pro, 15 cores, 24
GB; macOS 26.6.2 (25G83); rustc 1.99.1. AC power, power mode 2, battery 90 to
95%. The machine had been shut down overnight and was booted at 08:23; nobody
was using it. CPU idle 96 to 99% before every run. One configuration at a
time, nothing else building or testing. In the first 20 minutes after boot,
macOS's own post-boot jobs (XProtect, duetexpertd, signpost_reporter) each
held one core for a few minutes. They overlapped only the two one-thread runs
at 2,562 cells; the 20,252-cell runs waited until the machine had been quiet
for a minute.

Compared: the model of 15.9 (`29ed32b`, the branch `dev`, built in a separate
worktree) and the final model on `performance` (`5ccc3c7`; its code is that of
`8df8636`, only documents changed since). Both built and run the same day, by
turns ("old" and "new" in the run labels). The timed runs are short (under 11
minutes each). The nine-year runs came after two hours of continuous load, so
their wall times are a guide, not a benchmark.

#### Timings

2,562 cells: one model year from the restart file, 15,340 steps, the run's
own threads (10, idle ones sleep). 10,242 and 20,252 cells: 1.1 years from
rest without ocean jumps (`COLD=1 YEARS=1.1`), 34,953 and 49,818 steps, the
run's own threads (15, 14 spinning). 20,252 is the run of the 15.9 close-out.

| Grid | 15.9 model, steps/s | Final, steps/s | Gain | ms a step | CG iterations a solve |
| --- | --- | --- | --- | --- | --- |
| 2,562 | 349.5, 350.6, 350.7 (median 350.6) | 395.0, 396.8, 394.4 (median 395.0) | +12.7% | 2.852 to 2.531 | 10.5 to 6.9 |
| 10,242 | 132.0, 131.7 | 175.2, 181.0 (mean 178.1) | +35% | 7.58 to 5.62 | 9.7 to 5.9 |
| 20,252 | 77.4 (one run) | 105.7, 109.7, 109.3 (median 109.3) | +41% | 12.92 to 9.15 | 9.5 to 5.7 |

Labels: `old-2562-1..3`, `new-2562-1..3`, `old-10242-1,2`, `new-10242-1,2`,
`old-20252-1`, `new-20252-1..3`; one thread: `old-2562-t1`, `new-2562-t1`,
`old-10242-t1`, `new-10242-t1`, `new-20252-t1`.

The 15.9 model today against the 15.9 close-out of 2026-11-19: 350.6 against
346 steps/s at 2,562 cells; 77.4 against 71.0 and 71.7 at 20,252 cells (8%
faster today; `old-20252-1` gives results identical to `final-20252`, and
`old-2562-1` to `final-2562-1`). So today's machine is the faster of the two
days, and the gains above are from runs of the same day.

At 20,252 cells 109.3 steps/s is 0.88 of speed 1 (124 steps/s, a model day a
second); the 15.9 close-out had 0.57 (71) and today's 15.9 run 0.62 (77.4). A
default nine-year run there (407,610 steps) takes about 62 minutes at 109.3
steps/s, against 88 at 77.4 (1.6 hours at the 71 of 2026-11-19).

CPU time of the whole process, user and kernel seconds, 15.9 then final:
2,562 cells 231 and 76, then 201 and 72; 10,242 cells 3,700 and 176, then
2,720 to 2,777 and 140 to 153; 20,252 cells 8,965 and 402, then 6,311 to
6,475 and 327 to 348 (28% less CPU time in all).

One thread: 2,562 cells, the full year: 10.479 to 8.955 ms a step (95.4 to
111.7 steps/s, +17%). 10,242 cells, first 3,000 steps from rest: 39.92 to
28.74 ms (25.1 to 34.8 steps/s, +39%). 20,252 cells, first 3,000 steps from
rest: 78.01 ms (`final-20252-t1`, 2026-11-19) to 51.28 ms (12.8 to 19.5
steps/s, +52%).

Phases, ms a step, the run's own threads (`old-2562-2` / `new-2562-2`,
`old-10242-2` / `new-10242-2`, `old-20252-1` / `new-20252-2`):

| Phase | 2,562: 15.9 | 2,562: final | 10,242: 15.9 | 10,242: final | 20,252: 15.9 | 20,252: final |
| --- | --- | --- | --- | --- | --- | --- |
| Tendencies (physics, dynamics, hyperdiffusion side by side) | 0.816 | 0.773 | 2.536 | 1.934 | 4.643 | 3.359 |
| of which moisture | 0.454 | 0.433 | 1.465 | 0.698 | 2.615 | 0.821 |
| Implicit right-hand side | 0.187 | 0.184 | 0.358 | 0.340 | 0.623 | 0.624 |
| Helmholtz solves | 0.287 | 0.206 | 1.202 | 0.763 | 1.729 | 1.138 |
| Back-substitution | 0.148 | 0.143 | 0.250 | 0.235 | 0.421 | 0.426 |
| Humidity transport | 0.524 | 0.515 | 1.051 | 1.024 | 1.791 | 1.791 |
| Surface fluxes | 0.258 | 0.202 | 0.637 | 0.224 | 1.231 | 0.298 |
| Radiation | 0.250 | 0.202 | 0.397 | 0.322 | 0.518 | 0.426 |
| Ocean transport | 0.129 | 0.066 | 0.582 | 0.162 | 1.163 | 0.277 |
| **A step (the loop)** | **2.852** | **2.520** | **7.590** | **5.526** | **12.917** | **9.113** |

- The dynamics tendency and the hyperdiffusion run beside the physics, so
  with the physics held on two steps of three (20,252) or one of two (10,242)
  their own wall time falls too (dynamics 4.35 to 3.22 ms and hyperdiffusion
  3.63 to 2.45 ms at 20,252 cells): more cores are free for them. On one
  thread they barely change (dynamics 9.75 to 8.80, hyperdiffusion 6.18 to
  6.05 ms at 20,252).
- One thread at 20,252 cells, ms a step, 15.9 (2026-11-19) to final:
  moisture 16.66 to 4.95; surface fluxes 11.85 to 2.82; radiation 5.03 to
  3.95; Helmholtz solves 7.39 to 5.05; ocean transport 1.11 to 0.33;
  flux-corrected transport 8.39 to 8.27; dynamics 9.75 to 8.80. The loop 78.0
  to 51.3.
- Where the gain comes from, by grid: at 2,562 cells the solver's tolerance,
  the tables and the gyres (the physics step does nothing there); at 10,242
  and 20,252 cells mostly the physics' half-hour step (moisture and surface
  fluxes), then the Helmholtz solves and the ocean transport.

#### The climate against the yardstick

**2,562 cells.** The pair `tables-2562`, `tables-2562-b` (2026-11-20, commit
`8df8636`) is the final model: only documents changed after it. Together 0 of
42 scalars and 0 of 91 patterns stand out; no count or month with a value no
member has. Within the members' own (0 to 2 and 0 to 2). Not rerun.

**10,242 cells.** Two new nine-year runs of the final model, `closeout-10242`
(member 0) and `closeout-10242-b` (member 1), commit `5ccc3c7`:
- Alone: `closeout-10242` 0 scalars, 2 patterns (the zonal mean of the land
  ice sheet, ratio 2.19; the overturning's streamfunction at σ = 0.85, ratio
  2.05). `closeout-10242-b` 1 scalar (the latitude of the southern westerlies,
  +8.4°, z = 6.6), 0 patterns. Each is within the members' own (0 to 2
  scalars, 0 to 2 patterns). In both, the rain belt's northern extreme falls
  in June; in the members it is May in seven and April in one.
- The two together: 3 of 42 scalars (latitude of the southern westerlies
  +5.2°, z = 5.5; global ice cover −0.0020, z = −3.4; northern ice cover
  −0.0028, z = −3.0) and 4 of 91 patterns (zonal-mean water vapour, ratio
  2.15; monthly zonal ice cover 2.10 and ice volume 2.08, largest at 85.8° N
  in July; the overturning at σ = 0.85, 2.05).
- All three runs of the final defaults together (with `trades-10242` of
  2026-11-20, which is the same model without the 15.16 tables): 4 scalars
  (southern westerlies' latitude +4.6°, z = 5.6; global ice cover −0.0018, z
  = −3.7; global ice volume −0.0027 m of 0.0357, z = −3.2; northern ice cover
  −0.0025 of 0.0451, −5.5%, z = −3.1) and 5 patterns (zonal-mean gyre
  streamfunction 2.20; monthly zonal ice volume 2.15 and ice cover 2.06;
  zonal-mean ice thickness 2.13; zonal-mean land ice sheet 2.08).
- So the three runs lean the same way, beyond the members' own when taken
  together. Global surface temperature +0.09, +0.23, +0.17 K (`trades-10242`,
  `closeout-10242`, `closeout-10242-b`), mean +0.16 K against the members'
  287.75 ± 0.10 (z = 2.4, not standing out by the rule); outgoing longwave
  +0.47 W/m² (z = 2.6); northern ice cover −0.0018, −0.0028, −0.0029; summer
  ice near 86° N thinner. The ratios of the patterns are all just over the
  threshold of 2 (2.06 to 2.20).
- Size: +0.16 K is 1.6 of the members' standard deviations and 5.5% of the
  response to doubled CO₂ (+2.91 K at 2,562 cells); the ice change is 5.5% of
  the northern cover.
- Nine-year wall times: 1,726.7 s (166 steps/s) and 1,605.5 s (178 steps/s),
  6.0 iterations a solve, against 2,200 to 2,288 s for the members (125 to 130
  steps/s, warm machine, 2026-11-19).

Which trade the lean belongs to: runs of the final model with the physics on
every step (`--physics-interval 0`, that is 15.13, 15.14 and 15.16 without
15.15):
- `closeout-10242-p0` (member 0): 0 scalars, 0 patterns; surface temperature
  +0.08 K (z = 0.7); northern ice cover +0.0009 (z = +0.7); rain belt's
  northern extreme in May. 1,759.5 s (163 steps/s).
- `closeout-10242-p0-b` (member 1): blew up in year 6 (below).
- `closeout-10242-p0-c` (member 2, run with the per-step probe): ran its nine
  years (1,813 s). Alone 0 scalars, 0 patterns; surface temperature +0.01 K;
  northern ice cover −0.0006 (z = −0.4); rain belt's northern extreme in May.
- The two that ran, together: 0 of 42 scalars, 0 of 91 patterns; surface
  temperature +0.04 K (z = 0.6); outgoing longwave +0.16 W/m²; northern ice
  cover +0.0001 (z = +0.2). Two counts take a value no member has, one in each
  run: 2 circulation cells in the northern hemisphere in `closeout-10242-p0`
  (4 in every member and in `-p0-c`), and the rain belt's southern extreme in
  October in `-p0-c` (November in seven members, December in one).
- So the lean of the final defaults belongs to 15.15, the physics' half-hour
  step: 15.13, 15.14 and 15.16 together leave the 10,242-cell climate within
  the members' own, as at 2,562 cells.

The same quantities at 2,562 cells, where the physics has always had a step of
2,057 s (34 minutes; at 10,242 cells the half-hour step is 2 × 993 = 1,986 s,
at 20,252 cells 3 × 697 = 2,091 s): the members' surface temperature is 288.05
K at 2,562 cells and 287.75 K at 10,242; northern ice cover 0.0414 and 0.0451.
With the half-hour step the 10,242-cell runs have 287.91 K and 0.0426:
between the two. This is an observation, not a traced cause (O-59).

What 15.15 is worth, same hour, 1.1 years from rest: 10,242 cells 165.5
steps/s with the physics on every step (`new-10242-p0`) against 181.2 with the
half-hour step (`new-10242-3`): +9.5%. 20,252 cells 95.4 steps/s
(`new-20252-p0`) against 109.3: +14.6%; 95.4 is 0.77 of speed 1. Without 15.15
the other trades give +25% at 10,242 cells (131.9 to 165.5) and +23% at 20,252
(77.4 to 95.4).

Nothing was judged at 20,252 cells: there are no members there.

#### The blow-up at the default step (O-56 again)

`closeout-10242-p0-b` (final code, 10,242 cells, the default 993 s step,
physics every step, solver tolerance 1e-6, gyres every 5 days, CO₂ 420.0001
ppm) blew up at step 185,472, day 2131.86 (early November of year 6): layer
3's potential temperature −3.1 K at cell 8637, 58.8° N 86.7° W (south-west
Hudson Bay). The 100 m/s run of 15.12 failed on day 2138.57 of year 6 at
56.81° N 91.93° W. The last healthy state had a largest wind of 127.5 m/s in
the lower layer at 59.77° N 86.48° W (limit 201.5).

Kept in `output/m2.15/default-step-blowup/`: `original/` (the failed run's
folder with its dump), `day2117.fmsrst` (the same run's state at step
184,300, day 2118.4, made by rerunning it with `--years 5.8 --ocean-jumps 1
--save-restart`), `variant.sh` (one continuation from that state),
`sawtooth.py`, and the continuations.

The continuation with the failed run's own settings (`v1-same`, and `p1-same`
with the probe) blows up at the same step, cell and value: the saved state
reproduces the failure exactly.

With the probe (the jump-probe of O-56, applied to the final code; never
committed), the last 70 steps at cell 8637 show the sawtooth of O-56: the
bottom layer's potential temperature swings step to step (and the surface
pressure with it), amplitude 0.18 K at step 185,402, 2.0 K at 185,432, 10 K
at 185,456, 96 K at the end: about 1.08 times a step. The jump between the two
lowest layers was 63 to 64 K when it began (the bottom layer near 228 K under
a layer at 292 K), the cell first passed 58 K 388 steps (4.5 days) before the
end, and its neighbours 8639, 8636, 8635 and 8638 went with it.

Nine continuations from the saved state, 4,000 steps each (46 days; the `v`
runs a full year), with the largest sawtooth found in the bottom layer of any
column whose lowest jump is over 58 K (|θ(n) − 2θ(n−1) + θ(n−2)| / 4):

| Continuation | Physics | Solver tolerance | Gyres | Outcome | Largest sawtooth |
| --- | --- | --- | --- | --- | --- |
| `p1-same` | every step | 1e-6 | 5 days | blows up at step 185,472 | runaway |
| `p8-tol6-gyre1` | every step | 1e-6 | daily | runs | 0.16 K |
| `p7-tol7` | every step | 1e-7 | 5 days | runs | 0.22 K |
| `p2-tol8` | every step | 1e-8 | 5 days | runs | 0.91 K (cell 8643, 53.65° N 84.49° W, day 2132.95) |
| `p9-tol9` | every step | 1e-9 | 5 days | runs | 0.14 K |
| `p4-159-settings` | every step | 1e-8 | daily | runs | 0.20 K |
| `p3-final-defaults` | half hour | 1e-6 | 5 days | runs | 2.03 K (cell 1584, 51.87° N 90.00° W, day 2132.82) |
| `p10-phys30-tol7` | half hour | 1e-7 | 5 days | runs | 0.13 K |
| `p6-phys30-tol8` | half hour | 1e-8 | 5 days | runs | 0.10 K |

`v2-tol8`, `v3-final-defaults`, `v4-159-settings` and `v6-phys30-tol8` are the
same settings as p2, p3, p4 and p6 run for a full year without the probe: all
ran to the end. The 15.9 binary cannot read the final code's restart file, so
the 15.9 model itself was not continued; `p4` is its settings on the final
code.

What it shows:
- Values of 0.1 to 0.25 K are what the measure gives in ordinary weather (the
  unchanged model's nine years had at most 0.25 K, O-56). Two survivors show a
  real sawtooth in the same Hudson Bay columns on the same days: 0.91 K
  (tolerance 1e-8, physics every step) and 2.03 K (the branch's own
  defaults). Both died away. The failed run passed 2.0 K 40 steps before its
  end.
- No setting explains the outcome: tolerance 1e-6 fails with gyres every 5
  days and shows nothing with daily gyres; 1e-8 shows 0.91 K and 1e-7 shows
  0.22 K; the half-hour physics shows 2.03 K at 1e-6 and nothing at 1e-7 or
  1e-8. Thirteen days of slightly different weather decide it. So the default
  step is at the edge of this instability in these columns, and whether a run
  trips it is chance.
- Count so far at 10,242 cells and the default step, nine-year runs: the 15.9
  model 8 of 8 ran (the yardstick members); the branch's code 5 of 6 ran
  (`trades-10242`, `closeout-10242`, `closeout-10242-b`, `closeout-10242-p0`,
  `closeout-10242-p0-c` ran; `closeout-10242-p0-b` failed).
  `closeout-10242-p0-c`, probed over its nine years, had a largest sawtooth of
  0.38 K (cell 8142, 71.45° N 17.24° W, day 1083.85, jump 64 K) and a largest
  jump of 75.2 K. One failure in so few runs does not show that the branch
  fails more often than the 15.9 model.
- This is the condition O-56 named for revisiting ("a run at the default step
  shows this sawtooth"). Decided the same day: see below.

#### The lead's judgement and the decisions

- 15.13 (gyres every 5 days), 15.14 (tolerance 1e-6) and 15.16 (tables):
  within the members' own at both grids, together. Kept.
- 15.15 (the physics' half-hour step): at 10,242 cells its three runs
  together are beyond the members' own, by a small amount: +0.16 K, 5.5% less
  northern sea ice, the rain belt's northern extreme a month later in two runs
  of three. The lead's recommendation is to keep it as the default: the change
  is 1.6 of the members' standard deviations, the physics step it gives is the
  one the 2,562-cell model has always had, it is worth 9.5% at 10,242 cells
  and 14.6% at 20,252, and the yardstick members are to be rerun after the
  tuning pass of M2.16 anyway (O-58). `--physics-interval 0` restores the
  physics on every step.
- The blow-up at the default step: O-56's condition for revisiting is met.
  It is not shown to belong to the branch (see the count above), so it bears
  on the default step and the cold columns of O-58 with or without the
  trades.

Decided by the user, 2026-11-22:
- The branch `performance` is merged into `dev` and deleted.
- The half-hour physics step stays the default (O-59). Until the 10,242-cell
  members are rerun after M2.16, a change at that grid is judged against the
  three runs of the final defaults (`trades-10242`, `closeout-10242`,
  `closeout-10242-b`), not against the 15.11 members alone.
- No change to the dynamics or the step for the instability (O-56). The
  bottom layer's cold under polar inversions (O-58) is the first item of
  M2.16. Until then a nine-year run at 10,242 cells can fail by chance.
- The solver tolerance of 1e-6 stays the default of `baroclinic` and
  `held-suarez` too, where it was not judged; their results at it are the
  reference from now on (O-13).

#### Runs kept

In `output/m2.15/`: `default-step-blowup/`, `w100-blowup/`, `jump-probe-120/`,
`parcel-lift/` and the benchmark's restart file (`restart/`); the timing runs
(`old-*`, `new-*`, `final-*`) were removed at the start of M2.16, their figures
being above and in `results.tsv`. In `output/m2.15/yardstick/`: `closeout-10242`,
`closeout-10242-b`, `closeout-10242-p0`, `closeout-10242-p0-b` (the failed
run), `closeout-10242-p0-c`, with the members and the earlier trials.

### The bound on the boundary layer's top (16.1, 2026-11-22)

What was judged: the bound on the potential temperature crossing the bottom layer's top
(O-58), in nine-year yardstick trials (`scripts/yardstick.sh trial ... --
--boundary-top-excess X`; folders under `output/m2.15/yardstick/`). The machine was in
ordinary use, so no timing here is a benchmark.

| Bound, grid | Scalars / patterns standing out | Global surface temperature | Largest jump | Cell-steps over 63 K |
| --- | --- | --- | --- | --- |
| Well mixed (rising air carries the bottom layer's own, sinking air the upper layer's base value), 2,562 | 27 / 86 | +6.4 K | 44 to 45 K | 0 |
| 0 (upwind), 2,562 | 33 / 91 | +12.9 K | 38 to 41 K | 0 |
| 8%, 2,562 | 3 / 0 | −0.07 K | 62.6 K | 0 |
| 6%, 2,562 | 2 / 0 | +0.11 K | 57.4 K | 0 |
| 6%, 10,242 | 0 / 0 | +0.04 K | 68.1 K | 125 |
| 4%, 2,562 (two runs) | 11 / 15 | +0.23 K | 52 to 58 K | 0 |
| 4%, 10,242 | 8 / 6 | +0.33 K | 54.9 K | 0 |
| 4%, 10,242, with a second member | 9 / 19 | +0.27 K | 60.6 K | 0 |
| 4%, 10,242, the physics on every step (the run that blew up as `closeout-10242-p0-b`) | not compared | not compared | 59.0 K | 0 |

The unbounded model has a largest jump of 75 to 79 K and 4,579 cell-steps over 63 K at
10,242 cells. The bound costs about 0.15 ms a step at 10,242 cells (about 3%), measured on a
busy machine. The 15.11 members are of the unbounded model, so later changes are judged
against the 4% runs (`excess04-10242`, `excess04-10242-b`, `excess04-2562`,
`excess04-2562-b`) until the members are rerun.

## Earlier benchmarks

Superseded by the performance pass; kept for comparison. Same machine (Apple
M5 Pro, 15 cores, 24 GB), quiet and on AC power in High Power mode unless
said otherwise.

**Building blocks** (criterion, 2026-11-07, `--quick`).
`cargo bench -p fms-grid --bench geo`, `-p fms-sched --bench sched` and
`-p fms-planet --bench planet`; `-- --save-baseline before` and
`-- --baseline before` compare a change. f45 is 20,252 cells, f160 256,002.

| Benchmark                                         | Time                      |
| ------------------------------------------------- | ------------------------- |
| `build/geodesic_f160`, `geometry_f160`            | 11.3 ms, 54.7 ms          |
| `build/centroidal_f45`, `hilbert_order_f160`      | 406 ms, 89.0 ms           |
| `two_level_f160_to_f45/build_map`                 | 3.96 ms                   |
| `two_level_f160_to_f45` restrict (mean, sum), prolong | 155 µs, 154 µs, 214 µs |
| `operators_f45/perot_reconstruction`              | 149 µs                    |
| `locate_f160` cells, triangles (10k points)       | 636 µs, 1.39 ms           |
| `planet/insolation_20k`, `daily_mean_20k`, `orbit_state` | 128 µs, 3.07 ms, 93 ns |
| `scheduler/step_20_systems`                       | 119 µs (O-8)              |

**Layers** (M2.9.5, 2026-11-08, `bench_layers` example, 2,562 cells, 15
threads, median of 3). Moist aquaplanet: 7.41 ms a step on two layers, 9.46
on three, 13.66 on five; dry Held–Suarez: 3.14, 4.33 and 6.85. The layered
core cost 12% over the two-layer one it replaced (O-29).

**Early performance pass** (M2.11.1.5, 2026-11-10, `bench_layers`, moist
aquaplanet on four layers, median of 3), in ms a step:

| Commit               | 2,562 cells, 8 threads | 15 threads | 1 thread | 642 cells, 4 threads | 1 thread |
| -------------------- | ---------------------- | ---------- | -------- | -------------------- | -------- |
| `775c84a` (baseline) | 11.19                  | 11.63      | 35.53    | 6.37                 | 10.85    |
| `90259f9`            | 4.30                   | 4.55       | 16.17    | 1.66                 | 5.02     |

**Everyday conditions** (M2.11.6, 2026-11-10; on battery, normal power mode,
the laptop in use at 52–55% idle). `bench_layers` as above took 4.52–4.93 ms
a step against 4.30 quiet. The full Earth run at 2,562 cells on 8 threads
(six accelerated years, 92,030 steps) ran at 145–155 steps/s. Whole-process
time was 8 s beyond the time loop in one run and 135 s in another, cause
unknown. Battery fell 55–60% an hour; `cargo t2` took 4 min 9 s.
