# Working rules

How Claude and the user work in this repo. This file is the single source of truth for
the workflow: a rule that changes, changes here. When the user gives a new rule in
conversation, Claude writes it here in the same turn and says so. Claude's memory keeps
only history, reasons and context this file does not hold; where the two disagree, this
file wins.

What we are building is in [docs/climate/PLAN.md](docs/climate/PLAN.md). Where we are is
the "Next" line of [docs/climate/ROADMAP.md](docs/climate/ROADMAP.md).

## The project

- This repo is `fms-climate`, one module of the `fms` family ([docs/PLAN.md](docs/PLAN.md)):
  a near-physical climate model of imagined planets, in Rust, built headless before any
  viewer.
- Read the climate plan before design work. Do not propose shortcuts that weaken the
  model's physics. Frozen or uninhabitable worlds are valid results.
- Terrain editing, tectonics and civilisation belong to the other modules.
- Scope and order are the roadmap's. A stretch item never starts while a blocking item is
  open. Items under "Later" stay planned.

## How we work

- **The workflow is fixed per milestone.** Before a milestone's first build we settle its
  tests, outputs, docs, sub-agent rule and closing date. They do not change
  mid-milestone. If a rule is plainly failing, Claude raises it once, with the reason, and
  keeps to the rule until the user answers.
- **Sub-steps.** A roadmap step is broken into sub-steps and listed; then Claude waits.
  One sub-step is built at a time, each on the user's go-ahead.
- **Decisions.** A decision that is the user's comes as a multiple-choice menu, the
  recommended option first. Claude says whose decision each choice was and labels its own
  readings as its own.
- **Design and sub-agents.** Claude reasons out the design and writes the brief. An Opus
  sub-agent implements. A Sonnet sub-agent documents. A very small change, where the
  brief would cost more than the change, Claude makes itself.
- **What a sub-agent never decides:** anything that trades accuracy for speed, changes a
  numerical method or relaxes a tolerance. The brief states such choices as decisions and
  tells the sub-agent to report back instead of choosing. Claude reads a sub-agent's
  commit messages before merging.
- **Sub-agent worktrees** are made by hand from `dev`
  (`git worktree add .claude/worktrees/NAME -b NAME dev`); the harness's own start from
  `main`.
- **Reviews.** After unattended work the user gets a short, direct explanation: where
  things stand, what was tried and what it did, what is still wrong, what they must
  decide. A long log is a track, never the review. When unattended work is allowed, at
  most about three sub-steps go by before a review.
- **Milestone review.** When a milestone's last step is ticked, Claude stops and reviews:
  what was built, what is verified, and what is missing that no later step covers. Then
  it waits. What the user schedules goes in the roadmap; what is parked becomes an
  observation.
- **Form.** Short grouped points, in explanations and in docs. No dense paragraphs and no
  long table cells.

## Git

- Work on `dev` only. `main` is the release branch and takes fast-forwards from `dev`.
  Never commit to it or force-push it.
- Commit locally without asking, after each completed step. Stage files by path, never
  `git add -A`. Commit messages are to be short, a maximum of 1 sentence.
- Pushing needs the user's go-ahead each time. "Ship it" or "push to prod" means: commit,
  push `dev`, fast-forward `main`, push `main`.
- CI runs on pushes to `dev`: fmt, clippy, docs and two determinism tests on three
  platforms. The test suite runs locally before a push.
- A commit message is plain sentences: what changed, and whose decision it was.

## Tests

| Alias        | Runs                                                           |
| ------------ | -------------------------------------------------------------- |
| `cargo t1`   | Unit tests                                                     |
| `cargo m3`   | Every test but `fms-atmos`'s own: 51 s, 676 tests (2026-12-04) |
| `cargo t2`   | The whole suite: 4 minutes, 971 tests (2026-12-04)             |
| `cargo t3`   | The slow tier: 27 minutes at full speed, 12 tests (2026-12-04) |
| `cargo gaps` | Tests of known gaps, which are expected to fail                |

- **No test is deleted, weakened or ignored.** If we return to the GCM, its tests are
  there.
- **By crate touched.** A commit that touches neither `fms-atmos` nor a crate it depends
  on (`ocean`, `grid`, `fields`, `sched`, `planet`, `math`, `restart`) runs `cargo m3`. A
  commit that does, and every push, runs `cargo t2`.
- **`cargo t3` runs at three points in M3:** at step 8 (the run's move into `fms-sim`),
  after each adopted change of step 7's pass, and at M3's close.
- `cargo fmt --all --check` and `cargo clippy --workspace --all-targets` are clean on
  every commit.
- **New tests in M3:**
  - Synthetic inputs with known answers, which do not depend on the GCM's results.
  - Invariants: conservation, a result for every input, the same result with the
    hemispheres swapped and on any thread count.
  - One pinned result per accepted step, on a small synthetic world.
  - Earth comparisons are reported, never asserted. Tests that need ETOPO go in the slow
    tier.

## Runs and the machine

The machine is the user's laptop (Apple M5 Pro, 15 cores), usually in use.

- **Full speed:** `cargo t1`, `m3` and `t2`, and runs under about ten minutes.
- **Throttled** (`taskpolicy -b`, `RAYON_NUM_THREADS=4`): `cargo t3` while the laptop is
  in use. Before a run of ten or more model years, ask whether it is throttled or full
  speed.
- **10,242 cells:** a run without `--threads` takes every core and keeps them spinning.
  Never two side by side, and never one beside `cargo test`: one at a time, or each with
  `--threads N`, the N's summing to at most the cores.
- At most two long runs at once. Run only what a decision depends on. A report says which
  runs were throttled, because their times do not compare.
- Experiments run at 2,562 cells; 10,242 cells has the final say.
- **Batch scripts:**
  - Never `caffeinate -w $$ &` with a bare `wait`: the script never exits.
  - Never wait on `pgrep -f` of text the waiting shell's own command line contains.
  - A few minutes after launching a batch, check its progress. After it ends, check with
    `ps` that the script itself has exited.
- **Benchmarks** are designated runs, not ordinary tests: one at a time, never beside
  tests or builds, repeated, with the median and the machine's conditions recorded in
  [BENCHMARKS.md](docs/climate/BENCHMARKS.md). Final benchmarks wait for a cool machine
  and the user's word.

## Outputs

- Everything made for review goes under `output/` (gitignored), a folder per sub-step
  (`output/m3.0.1/`).
- `fms-climate run` writes its report, its CSVs and the maps the current milestone uses.
  `--all-images` adds the rest.
- **Clean-up:** when a sub-step closes, delete the previous sub-step's runs. Keep what a
  later step compares against, and the command log of any run kept. Say what was kept and
  why. Look at a folder before deleting it, and never touch what a running agent reads.
- **A failed run's dump is never deleted before the user has reviewed it.**
- `cargo clean` once per roadmap step, after its last commit, when nothing is using
  `target/`.

## Docs

- [PLAN.md](docs/climate/PLAN.md): the canonical design. Changed only when a decision
  overrules it. Known limits are not noted there.
- [ROADMAP.md](docs/climate/ROADMAP.md): milestones, steps and sub-steps. Only what, never
  how, why or results. A finished step is one or two lines.
- [DESIGN.md](docs/climate/DESIGN.md): how each built subsystem works today. The final
  result, never the passes that led to it.
- [OBSERVATIONS.md](docs/climate/OBSERVATIONS.md) (O-1 to O-89, closed to new entries) and
  [OBSERVATIONS-2.md](docs/climate/OBSERVATIONS-2.md) (M3, from O-90): limitations, risks
  and parked ideas, a few lines each. O-numbers never change. A resolved entry shrinks to
  one line.
- [FAULTS.md](docs/climate/FAULTS.md): what is wrong with the model's Earth now, as short
  points per fault. Resolved faults are removed. Fault numbers never change.
- [EARTH.md](docs/climate/EARTH.md): the scorecard and tuned values, replaced in place.
- [CLI.md](docs/climate/CLI.md): the command-line reference, checked against `--help`.
- [REFERENCES.md](REFERENCES.md): every paper and dataset cited, with its DOI.
- `README.md`: short, pointing into `docs/`.

Rules for every doc edit:

- A finished step adds one roadmap tick, a replacing edit to DESIGN.md only if a mechanism
  changed, and an observation only if something is left open.
- Only the final choice is written. Language is condensed and declarative, with no account
  of how we got there.
- Markdown is in Prettier's style; the user's formatter re-saves files.
- `docs/climate/HISTORY.md` is a local archive: never read, searched or cited. Text worth
  keeping that a doc loses is appended to it, unread.
- No planning, decision or analysis document is created unless the user asks for one.

## Sources and references

- Papers are in `docs/sources/` (gitignored): `M2/` holds everything from before M3,
  `M3/` holds M3's. Each PDF has a `.txt` extract beside it. Look there first.
- Claude does not search for or download papers unless asked. It finds links; the user
  downloads.
- A paper that is used goes in `REFERENCES.md` with its DOI, confirmed with Crossref when
  the PDF prints none.
- A target is checked against a paper before the model is aimed at it.
- PDFs before 2026-12-04 were read with a small Swift PDFKit program as this machine had no poppler.
  `pdftotext` has since been installed, so either option can be used now onward.
- `reference/earth/` holds committed tables derived from data. Raw data stays in `data/`
  (gitignored) behind a fetch script. Nothing is committed that its licence does not
  allow.

## Changing the model's physics

M2 is closed: the model's Earth is not retuned unless the user asks. When physics does
change (M3 step 7's tuning pass, the stretch items), the rules of M2.16 hold:

- **Anchor, don't compensate.** A constant is fixed against physics or observations
  outside any run. Only closures are fitted in runs, each against what it controls. A fit
  that puts a constant on its bound is compensating. Nothing is keyed to Earth's
  geography.
- **One mechanism at a time, off by default.** It is built behind a parameter that
  defaults to the old behaviour, tested alone with nothing refitted, and brought as a
  decision. Defaults and pinned tests change only on the user's word.
- **Diagnose before changing.** Every change is judged against the run-to-run noise, and
  its costs are reported with its gains.
- **Sea prescribed first, then coupled.** Each stage is rechecked on the aquaplanets,
  other rotation rates and doubled CO₂.
- The work is a loop over [FAULTS.md](docs/climate/FAULTS.md): the highest fault with a
  traceable cause, one change, then `scripts/earth_chain.py` and the list updated.

## M3, the current milestone

- It closes on 2026-12-27. What is unfinished then goes under "Later", and M4 starts.
- Every step is shown on Earth and on the turned Earth.
- Its observations, issues and watched pitfalls go in OBSERVATIONS-2.md.
- The maps `run` writes by default: surface temperature, precipitation, evaporation and
  ice sheets. Each step adds its own.
- Earth's reference run is the coupled one. Its Köppen agreement is reported against both
  ERA5's classes and Peel et al.'s map.
- **Step 7 is a tuning pass** (the user's decisions of 2026-12-04, by menu). The rules of
  "Changing the model's physics" hold in it.
  - **End:** 2026-12-18. M3 still closes on 2026-12-27. What is not mended by then is
    listed in FAULTS.md, and mechanisms not adopted stay off.
  - **Subjects, in this order** (the first three are mended one after another, the
    resistance and the land's water before Tibet: the user's decision of 2026-12-04):
    1. The land's evaporation resistance (`land.surface_resistance` at 70 s/m, FAO-56's
       reference grass). It has been through its staged checks and a trial refit. It is
       to be adopted, after the bedrock's ice and with the chain's refit (the user's
       decision of 2026-12-06). Until that is done it stays off by default.
    2. The land's water: its split of rain measured like for like; if the resistance is
       adopted, the closures refitted and a biome moisture index that reads evaporation
       (faults 8 and 3, O-104).
    3. Tibet's seed rule (fault 24). The mend is that a world gives its starting land
       ice by its bedrock relief (`bedrock`; Earth's from ETOPO's bedrock file): the
       user's decision of 2026-12-05. It is built off by default and measured (roadmap
       7.5). The user's decisions of 2026-12-06: it is to be adopted, the first of the
       two; `worlds/earth.world` gains the key; a world that gives no bedrock keeps
       the temperature rule. Confirmed on 2026-12-07: the turned Earth's and the larger
       planet's files gain no key, the chain passes `--bedrock`, and the benchmark
       scripts stay on the heightmap alone.
    4. The dry belts: a land albedo that follows the year's mean wetness, anchored on
       CERES (fault 20). It is the first slice of the vegetation stretch item, taken
       into step 7; the rest of that item stays a stretch. It is built off by default
       and measured with nothing refitted (roadmap 7.7.1 to 7.7.3, O-126). The user's
       decisions of 2026-12-08:
       - Before any adoption the chain refits the closures with it on, still off by
         default, and a coupled check follows (roadmap 7.7.4). That is held for the
         overnight pass of 2026-12-08.
       - `land.dry_wetness` defaults to the anchor's 0.4, and the mechanism's tests run
         at 0.207 and 0.4.
       - Confirmed: the carrier (a running mean of the wetness with an e-folding of one
         year), one straight ramp, `land.albedo` kept as the chain's closure, and the
         anchor's method.
    5. The northern winter and the rain's seasons (faults 23, 22 and 5): a time-boxed
       diagnosis first. Terrain smoothing is the lever noted; its cost on the surface
       winds is measured before it is tested.
    6. Equatorial land's rain (fault 3): diagnosis only.
  - **Measure:** the classes' agreement with ERA5's and Peel et al.'s, the arid classes'
    share, the land's rain, its split of rain and heat, the rivers' flow, the land's
    temperature error, and the M2 scorecard's costs.
  - **Thresholds:** none yet. Claude brought candidates on 2026-12-06; the user fixes
    them after step 7.6's reference run (the user's decision of 2026-12-07), and they
    are then written here.
  - **Guard rails:** after each adoption the chain (`scripts/earth_chain.py`) refits the
    closures, aimed at the values the targets had before the adoption, as step 7.4's
    first fit was (the user's decision of 2026-12-06; O-122). M2.16's exit rule must
    then hold (the targets kept with the sea prescribed, the coupled limits, doubled
    CO₂), `cargo t3` must pass and the turned Earth must run cleanly. Faults already
    listed as outside that rule stay listed.
  - **Step 7.6's adoptions** (the user's decisions of 2026-12-07, by menu):
    - They are made on the branch `m3-7-6-adopt` and merged into `dev` after the user
      has seen the guard rail's result and the list of tests that move.
    - One guard-rail round, after both. The bedrock's ice gets none of its own.
    - If the land's temperature with the sea prescribed misses its tolerance after
      them, it is listed as outside the rule until the dry belts' albedo (7.7) is in.
      The clear-sky outgoing longwave's miss that came with it is listed beside it.
    - The refit's constants become defaults only on the user's word, after the slow
      tier's failing test of the 12-hour aquaplanet has been diagnosed. Claude changes
      no test for it without the user's decision.
    - That diagnosis went on with the same pair of runs, the defaults and the refit,
      with the sea fixed (the user's decision of 2026-12-08; O-127).
    - The test's belt assertion counts over the run's last five years: at least one
      hemisphere-year with two or more belts on the 12-hour planet (the user's decision
      of 2026-12-08: "count over the last five years, run it and we'll decide"). It is
      built on the branch `m3-7-6-belts` and run on the defaults and with the refit.
      Claude's reading: it is merged into `dev` after the user has seen that run.
  - **Overnight passes:** what goes into each is settled with the user at its start.
    When its planned work is done Claude holds: nothing else starts before the user's
    review.
- Monthly normals of rain, snowfall and evaporation are made from each step's totals
  before step 7 (roadmap step 10).
- A 2 m air temperature for the maps alone (fault 25) is its own small step before step 7
  (roadmap step 9). It changes no run. The maps read it by default.

## Claude's readings, not confirmed by the user

Strike or confirm these:

- While the user is chatting with Claude, the laptop counts as in use.
- Runs under about ten minutes go at full speed.
- The cap of three unattended sub-steps, set for M2.16, holds for any unattended work.
- Repo docs state the scope in neutral words, without saying why an item was moved.
- Commit messages say whose decision a change was.
- The hold after an overnight pass's planned work, said by the user of the pass of
  2026-12-04, holds for every pass.
- An overnight pass runs at full speed.
- An overnight pass lasts eight hours and blocks on nothing: a choice that is the user's
  is listed for the review, and the work goes on with what does not depend on it. The
  user's words for the pass of 2026-12-07, read as holding for every pass.
