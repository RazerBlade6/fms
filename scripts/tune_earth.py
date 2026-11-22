#!/usr/bin/env python3
"""Fit a climate model's constants together, in runs, against several targets at once.

Constants fitted one group at a time do not hold in a run: the atmosphere re-adjusts
(temperatures aloft, humidity, clouds). This harness fits them jointly with a bounded
Levenberg-Marquardt least-squares search whose every function evaluation is a model run.

Usage, from the repository root (numpy is the only package it needs):
    .venv/bin/python -I scripts/tune_earth.py CONFIG.json [--max-evaluations N] [--resume]
    .venv/bin/python -I scripts/tune_earth.py CONFIG.json --check   (resolve every name, run nothing)
    .venv/bin/python -I scripts/tune_earth.py --self-test

--max-evaluations overrides the config's "budget"; --resume reloads evaluations.csv in the
config's out_dir and continues without rerunning finished evaluations (the fit replays the
recorded results, so it reaches the same state, then goes on). Without --resume an out_dir
that already holds evaluations.csv is refused.

Config (JSON; relative paths are from the repository root; keys starting "_" are ignored):
  binary            the fms-climate binary
  python, scorecard the interpreter and scripts/scorecard.py (defaults: .venv/bin/python,
                    scripts/scorecard.py); run as `python -I scorecard.py DIR --csv DIR/scorecard.csv`
  reference_run     a finished run whose scorecard.csv and climate/global_means.csv every
                    measure name is checked against at start-up
  run_options       list of arguments after `run` (not --params, --out-dir or --threads)
  fixed             list of "name = value" applied to every run
  parameters        list of {name, start, lower, upper, log, prior_width}: name may address an
                    array element, "moisture.clouds.albedo[0]"; log fits ln(value); prior_width
                    is in fitted space (ln units if log), default a third of the bounded range
  targets           list of {source, target, tolerance, hinge, label}: source is
                    "scorecard:<heading>|<measure>" (the model column) or
                    "global_means:<field>:<global|land|sea>"; hinge "above" penalises only a
                    value above the target, "below" only one below; label defaults to the measure
  monitor           list of sources (or {source, label}): logged, no weight
  prior_weight      lambda, default 0.02
  jacobian_step     one-sided step, fraction of the bounded range in fitted space (0.15)
  rebuild_every     rebuild the Jacobian by perturbation every this many accepted steps (5)
  stop_below        stop when the cost falls below this (0: never)
  min_improvement   stop when an accepted step lowers the cost by less than this fraction (0.01)
  damping           {start 0.1, up 10, down 3, min 1e-6, max 1e6}: Marquardt's mu
  max_step          largest step of any parameter, fraction of its range in fitted space (0.4)
  fail_limit        failed trials in a row on a fresh Jacobian before giving up (4)
  parallel, threads runs at a time and --threads for each (2, 10)
  budget            evaluations in all, start and Jacobians included (80)
  timeout_seconds   a run taking longer is killed and recorded as failed (3600)
  command_prefix    list put before the binary, e.g. ["taskpolicy", "-b"] ([])
  keep_large_files  keep the GIF, PNG maps, diagnostics.csv and monthly_cells.csv (false)
  fail_evaluations  evaluation indices recorded as failed without running: a test hook
  out_dir           where everything goes

Cost = sum ((measure - target)/tolerance)^2 + lambda sum ((x - x_start)/prior_width)^2, x the
parameters in fitted space; a failed run (non-zero exit, a blow-up dump, missing outputs or a
target that is not a number) costs infinity and counts as a rejected step.

Procedure: evaluate the start; build the Jacobian by one-sided steps (away from the nearer
bound), in parallel; solve the damped step (Marquardt scaling: mu times the diagonal of the
normal matrix, prior rows included); a parameter at a bound the step pushes outward is held
and the step re-solved; a hinge target is in the linear model while violated or predicted to
be; the step is capped at max_step and projected onto the bounds. With `parallel` slots, one
batch tries that many damping levels (mu, mu*up, ...) at once; the lowest cost that beats the
current point is accepted (mu then becomes its damping / down, and the Jacobian gets Broyden's
rank-one update in range-scaled coordinates); if none beats it mu is raised past the last
tried. Two failed trials in a row rebuild a Broyden-updated Jacobian; on a fresh one the fit
stops after fail_limit failures in a row. A failed Jacobian run leaves that column zero (the
parameter is then held by its prior until the next rebuild).

Outputs in out_dir:
  eval-NNN/          each evaluation: params, run.log, run.err, the run's CSVs, scorecard.csv
  evaluations.csv    one row per evaluation: index, kind, status, every parameter, target and
                     monitored measure, the cost and its parts
  RUNS.txt           every command line, with the time it started
  fit.log            the fit's progress
  best.params        the best point as a --params file, its header the cost, targets, parameters
  report.txt         targets, parameters, the normalised Jacobian and its singular values
"""
import argparse
import csv
import difflib
import json
import math
import os
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REGIONS = ("global", "land", "sea")
LARGE_SUFFIXES = (".gif", ".png")
LARGE_NAMES = ("diagnostics.csv", "monthly_cells.csv")


def path_of(p):
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


def fmt_value(p):
    """A parameter's value as written to a params file and evaluations.csv."""
    return f"{p:.10g}"


def num(s):
    s = (s or "").strip()
    if not s or s == "—":
        return math.nan
    try:
        return float(s)
    except ValueError:
        return math.nan


# ---------------------------------------------------------------- problem description

class Param:
    def __init__(self, spec):
        self.name = spec["name"]
        if "[" in self.name:
            base, rest = self.name.split("[", 1)
            self.base, self.index = base, int(rest.rstrip("]"))
        else:
            self.base, self.index = self.name, None
        self.log = bool(spec.get("log", False))
        self.start, self.lower, self.upper = (float(spec[k]) for k in ("start", "lower", "upper"))
        if not self.lower < self.upper or not self.lower <= self.start <= self.upper:
            raise SystemExit(f"{self.name}: need lower < upper and the start within them")
        if self.log and self.lower <= 0:
            raise SystemExit(f"{self.name}: a log parameter needs a positive lower bound")
        self.lo, self.hi, self.x0 = self.fwd(self.lower), self.fwd(self.upper), self.fwd(self.start)
        self.range = self.hi - self.lo
        self.prior = float(spec.get("prior_width", self.range / 3))

    def fwd(self, p):
        return math.log(p) if self.log else p

    def natural(self, x):
        """The rounded natural value for fitted x, kept inside the bounds."""
        p = math.exp(x) if self.log else x
        return min(max(float(fmt_value(p)), self.lower), self.upper)


class Measure:
    def __init__(self, spec, weighted):
        if isinstance(spec, str):
            spec = {"source": spec}
        self.source = spec["source"]
        if self.source.startswith("scorecard:"):
            rest = self.source[len("scorecard:"):]
            if "|" not in rest:
                raise SystemExit(f"{self.source}: write scorecard:<heading>|<measure>")
            heading, measure = rest.split("|", 1)
            self.key = ("scorecard", heading.strip(), measure.strip())
            default_label = measure.strip()
        elif self.source.startswith("global_means:"):
            rest = self.source[len("global_means:"):]
            field, _, region = rest.rpartition(":")
            if region not in REGIONS or not field:
                raise SystemExit(f"{self.source}: write global_means:<field>:<global|land|sea>")
            self.key = ("global_means", field, region)
            default_label = f"{field}:{region}"
        else:
            raise SystemExit(f"{self.source}: source must start scorecard: or global_means:")
        self.label = spec.get("label", default_label)
        self.weighted = weighted
        if weighted:
            self.aim = float(spec["target"])
            self.tol = float(spec["tolerance"])
            self.hinge = spec.get("hinge")
            if self.hinge not in (None, "above", "below"):
                raise SystemExit(f"{self.label}: hinge must be above or below")


def read_scorecard(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            out[("scorecard", row["heading"], row["measure"])] = num(row["model"])
    return out


def read_global_means(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            for r in REGIONS:
                out[("global_means", row["field"], r)] = num(row[r])
    return out


def read_run(run_dir):
    """Every measure of a finished run: {key: value}."""
    values = read_scorecard(os.path.join(run_dir, "scorecard.csv"))
    gm = os.path.join(run_dir, "climate", "global_means.csv")
    values.update(read_global_means(gm))
    return values


def check_names(measures, reference_run, say):
    values = read_run(reference_run)
    bad = []
    for m in measures:
        if m.key not in values:
            names = [" ".join(k[1:]) for k in values if k[0] == m.key[0]]
            near = difflib.get_close_matches(" ".join(m.key[1:]), names, n=2)
            bad.append(f"  {m.source}" + (f"   (nearest: {'; '.join(near)})" if near else ""))
        elif not math.isfinite(values[m.key]):
            say(f"warning: {m.source} has no value in {reference_run}")
    if bad:
        raise SystemExit("measures that do not resolve in " + reference_run + ":\n" + "\n".join(bad))


class Problem:
    """The config, parsed and checked, without anything that runs the model."""

    def __init__(self, cfg):
        self.cfg = cfg
        self.params = [Param(s) for s in cfg["parameters"]]
        self.targets = [Measure(s, True) for s in cfg["targets"]]
        self.monitors = [Measure(s, False) for s in cfg.get("monitor", [])]
        labels = [p.name for p in self.params] + [m.label for m in self.targets + self.monitors]
        dup = sorted({x for x in labels if labels.count(x) > 1})
        if dup:
            raise SystemExit(f"names used twice (give a label): {dup}")
        self.lam = float(cfg.get("prior_weight", 0.02))
        self.step_frac = float(cfg.get("jacobian_step", 0.15))
        self.rebuild_every = int(cfg.get("rebuild_every", 5))
        self.stop_below = float(cfg.get("stop_below", 0.0))
        self.min_improvement = float(cfg.get("min_improvement", 0.01))
        d = cfg.get("damping", {})
        self.mu0, self.mu_up, self.mu_down = d.get("start", 0.1), d.get("up", 10.0), d.get("down", 3.0)
        self.mu_min, self.mu_max = d.get("min", 1e-6), d.get("max", 1e6)
        self.max_step = float(cfg.get("max_step", 0.4))
        self.fail_limit = int(cfg.get("fail_limit", 4))
        self.parallel = int(cfg.get("parallel", 2))
        self.budget = int(cfg.get("budget", 80))
        self.x0 = np.array([p.x0 for p in self.params])
        self.lo = np.array([p.lo for p in self.params])
        self.hi = np.array([p.hi for p in self.params])
        self.range = self.hi - self.lo
        self.prior = np.array([p.prior for p in self.params])
        self.aim = np.array([t.aim for t in self.targets])
        self.tol = np.array([t.tol for t in self.targets])
        self.above = np.array([t.hinge == "above" for t in self.targets])
        self.below = np.array([t.hinge == "below" for t in self.targets])

    def naturals(self, x):
        return [p.natural(v) for p, v in zip(self.params, x)]

    def raw_residuals(self, m):
        return (m - self.aim) / self.tol

    def residuals(self, m):
        r = self.raw_residuals(m)
        r = np.where(self.above, np.maximum(r, 0.0), r)
        return np.where(self.below, np.minimum(r, 0.0), r)

    def cost(self, m, x):
        """(total, targets part, prior part); infinite for a failed evaluation."""
        prior = self.lam * float(np.sum(((x - self.x0) / self.prior) ** 2))
        if m is None or not np.all(np.isfinite(m)):
            return math.inf, math.inf, prior
        t = float(np.sum(self.residuals(m) ** 2))
        return t + prior, t, prior


# ---------------------------------------------------------------- params files

def parse_assignment(line):
    name, _, value = line.partition("=")
    if not name.strip() or not value.strip():
        raise SystemExit(f"`{line}` is not name = value")
    return name.strip(), value.strip()


def assignments(problem, values, defaults):
    """{name: value text} for every fixed override and fitted parameter, arrays merged."""
    out = {}
    for line in problem.cfg.get("fixed", []):
        n, v = parse_assignment(line)
        out[n] = v
    arrays = {}
    for p, v in zip(problem.params, values):
        if p.index is None:
            out[p.name] = fmt_value(v)
            continue
        if p.base not in arrays:
            base = out.get(p.base, defaults.get(p.base))
            if base is None:
                raise SystemExit(f"{p.name}: no default for {p.base} to fill its siblings")
            arrays[p.base] = [s.strip() for s in base.split(",")]
        if p.index >= len(arrays[p.base]):
            raise SystemExit(f"{p.name}: {p.base} has {len(arrays[p.base])} elements")
        arrays[p.base][p.index] = fmt_value(v)
    for base, items in arrays.items():
        out[base] = ",".join(items)
    return out


def params_text(problem, values, defaults, header):
    lines = [f"# {h}" if h else "#" for h in header]
    lines += [f"{n} = {v}" for n, v in assignments(problem, values, defaults).items()]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- evaluations

class Eval:
    def __init__(self, index, kind, x, values, ok, measures, monitors, cost, seconds=0.0,
                 note="", damping=math.nan, predicted=math.nan):
        self.index, self.kind, self.x, self.values = index, kind, x, values
        self.ok, self.m, self.mon = ok, measures, monitors
        self.cost, self.cost_t, self.cost_p = cost
        self.seconds, self.note, self.damping, self.predicted = seconds, note, damping, predicted


class Store:
    """evaluations.csv, the cache --resume replays, and fit.log."""

    def __init__(self, problem, out_dir, resume):
        self.problem, self.out = problem, out_dir
        os.makedirs(out_dir, exist_ok=True)
        self.csv = os.path.join(out_dir, "evaluations.csv")
        pr = problem
        self.header = (["index", "kind", "status", "note", "damping", "predicted", "seconds"]
                       + [p.name for p in pr.params] + [t.label for t in pr.targets]
                       + [m.label for m in pr.monitors] + ["cost", "cost_targets", "cost_prior"])
        self.cache = {}
        if os.path.exists(self.csv):
            if not resume:
                raise SystemExit(f"{self.csv} exists: pass --resume, or move the folder away")
            with open(self.csv, newline="", encoding="utf-8") as f:
                rows = list(csv.reader(f))
            if not rows or rows[0] != self.header:
                raise SystemExit(f"{self.csv}: its columns do not match this config")
            for r in rows[1:]:
                self.cache[int(r[0])] = dict(zip(self.header, r))
        else:
            with open(self.csv, "w", newline="", encoding="utf-8") as f:
                csv.writer(f).writerow(self.header)
        self.lock = threading.Lock()

    def log(self, text):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {text}"
        print(line, flush=True)
        with open(os.path.join(self.out, "fit.log"), "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def append(self, e):
        pr = self.problem
        mon = e.mon if e.mon is not None else [math.nan] * len(pr.monitors)
        m = e.m if e.m is not None else [math.nan] * len(pr.targets)
        row = ([e.index, e.kind, "ok" if e.ok else "failed", e.note, repr(e.damping),
                repr(e.predicted), f"{e.seconds:.1f}"] + [fmt_value(v) for v in e.values]
               + [repr(float(v)) for v in m] + [repr(float(v)) for v in mon]
               + [repr(e.cost), repr(e.cost_t), repr(e.cost_p)])
        with self.lock, open(self.csv, "a", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(row)

    def cached(self, index, kind, x, values):
        r = self.cache.get(index)
        if r is None:
            return None
        pr = self.problem
        for p, v in zip(pr.params, values):
            if r["kind"] != kind or not math.isclose(num(r[p.name]), v, rel_tol=1e-8, abs_tol=1e-12):
                raise SystemExit(f"evaluations.csv row {index} ({r['kind']}, {p.name} = {r[p.name]}) "
                                 f"is not what the fit asks now ({kind}, {fmt_value(v)}): "
                                 "the config or the code changed since it was written")
        ok = r["status"] == "ok"
        m = np.array([num(r[t.label]) for t in pr.targets])
        mon = np.array([num(r[t.label]) for t in pr.monitors])
        return Eval(index, kind, x, values, ok, m if ok else None, mon, pr.cost(m if ok else None, x),
                    num(r["seconds"]), r["note"], num(r["damping"]), num(r["predicted"]))


class ModelEvaluator:
    """One evaluation = one model run in out_dir/eval-NNN, then the scorecard."""

    def __init__(self, problem, out_dir, say):
        cfg = problem.cfg
        self.problem, self.out, self.say = problem, out_dir, say
        self.binary = path_of(cfg["binary"])
        self.python = path_of(cfg.get("python", ".venv/bin/python"))
        self.scorecard = path_of(cfg.get("scorecard", "scripts/scorecard.py"))
        self.options = [str(o) for o in cfg["run_options"]]
        for o in ("--params", "--out-dir", "--threads", "--set"):
            if o in self.options:
                raise SystemExit(f"run_options must not hold {o}: the harness sets it")
        self.threads = int(cfg.get("threads", 10))
        self.timeout = float(cfg.get("timeout_seconds", 3600))
        self.prefix = [str(c) for c in cfg.get("command_prefix", [])]
        self.keep = bool(cfg.get("keep_large_files", False))
        self.fail_on = set(int(i) for i in cfg.get("fail_evaluations", []))
        self.lock = threading.Lock()
        self.children = set()
        for f in (self.binary, self.python, self.scorecard):
            if not os.path.exists(f):
                raise SystemExit(f"{f}: not found")
        out = subprocess.run([self.binary, "params"], capture_output=True, text=True, cwd=ROOT)
        if out.returncode != 0:
            raise SystemExit(f"{self.binary} params failed: {out.stderr.strip()}")
        self.defaults = dict(parse_assignment(l) for l in out.stdout.splitlines()
                             if "=" in l and not l.lstrip().startswith("#"))
        names = [parse_assignment(l)[0] for l in cfg.get("fixed", [])]
        names += [p.base for p in problem.params]
        unknown = [n for n in names if n not in self.defaults]
        if unknown:
            raise SystemExit(f"parameters fms-climate does not know: {unknown}")
        assignments(problem, problem.naturals(problem.x0), self.defaults)  # array indices exist
        measures = problem.targets + problem.monitors
        check_names(measures, path_of(cfg["reference_run"]), say)

    def run(self, index, kind, values):
        pr = self.problem
        d = os.path.join(self.out, f"eval-{index:03d}")
        if os.path.exists(d):        # an evaluation interrupted before it was recorded
            shutil.rmtree(d)
        os.makedirs(d)
        pfile = os.path.join(d, "params")
        header = [f"evaluation {index} ({kind}) of {os.path.basename(self.out)}"]
        with open(pfile, "w", encoding="utf-8") as f:
            f.write(params_text(pr, values, self.defaults, header))
        if index in self.fail_on:
            return False, {}, 0.0, "failed on purpose (fail_evaluations)"
        cmd = self.prefix + [self.binary, "run"] + self.options + [
            "--threads", str(self.threads), "--params", pfile, "--out-dir", d]
        with self.lock, open(os.path.join(self.out, "RUNS.txt"), "a", encoding="utf-8") as f:
            f.write(f"{time.strftime('%Y-%m-%d %H:%M')} eval-{index:03d} {kind}: "
                    f"{shlex.join(cmd)}\n")
        t0 = time.time()
        with open(os.path.join(d, "run.log"), "w") as so, open(os.path.join(d, "run.err"), "w") as se:
            proc = subprocess.Popen(cmd, stdout=so, stderr=se, cwd=ROOT)
            with self.lock:
                self.children.add(proc)
            try:
                rc = proc.wait(timeout=self.timeout)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
                rc = None
            finally:
                with self.lock:
                    self.children.discard(proc)
        seconds = time.time() - t0
        if rc is None:
            return False, {}, seconds, f"killed after {self.timeout:.0f} s"
        if os.path.isdir(os.path.join(d, "blowup")):
            return False, {}, seconds, "blew up (dump in blowup/)"
        if rc != 0:
            return False, {}, seconds, f"exit status {rc}"
        if not os.path.exists(os.path.join(d, "climate", "global_means.csv")):
            return False, {}, seconds, "no global_means.csv"
        sc = subprocess.run([self.python, "-I", self.scorecard, d, "--csv",
                             os.path.join(d, "scorecard.csv")], capture_output=True, text=True,
                            cwd=ROOT)
        if sc.returncode != 0:
            with open(os.path.join(d, "scorecard.err"), "w") as f:
                f.write(sc.stderr)
            last = (sc.stderr.strip().splitlines() or [""])[-1]
            return False, {}, seconds, f"scorecard failed: {last[-120:]}"
        values = read_run(d)
        out = {m.label: values.get(m.key, math.nan) for m in pr.targets + pr.monitors}
        missing = [t.label for t in pr.targets if not math.isfinite(out[t.label])]
        if missing:
            return False, out, seconds, f"no value for {missing[0]}"
        if not self.keep:
            clim = os.path.join(d, "climate")
            for name in os.listdir(clim):
                if name.endswith(LARGE_SUFFIXES) or name in LARGE_NAMES:
                    os.remove(os.path.join(clim, name))
        return True, out, seconds, ""

    def stop_children(self):
        with self.lock:
            for p in self.children:
                p.terminate()


# ---------------------------------------------------------------- the fit

class Fit:
    def __init__(self, problem, store, evaluator, defaults, budget, config_name):
        self.pr, self.store, self.ev = problem, store, evaluator
        self.defaults, self.budget, self.config_name = defaults, budget, config_name
        self.next = 0
        self.all = []
        self.J = None
        self.h = None
        self.J_note = ""
        self.stop = ""

    def remaining(self):
        return self.budget - self.next

    def batch(self, requests):
        """Evaluate [(kind, x, note, damping, predicted)]: cached rows first, the rest in parallel."""
        pr = self.pr
        out, todo = [], []
        for kind, x, note, damping, predicted in requests:
            index = self.next
            self.next += 1
            values = pr.naturals(x)
            e = self.store.cached(index, kind, x, values)
            if e is not None:
                out.append(e)
            else:
                todo.append((index, kind, x, values, note, damping, predicted))

        def one(job):
            index, kind, x, values, note, damping, predicted = job
            ok, got, seconds, why = self.ev.run(index, kind, values)
            m = np.array([got.get(t.label, math.nan) for t in pr.targets]) if ok else None
            mon = np.array([got.get(t.label, math.nan) for t in pr.monitors])
            e = Eval(index, kind, x, values, ok, m, mon, pr.cost(m, x), seconds,
                     "; ".join(s for s in (note, why) if s), damping, predicted)
            return e

        if todo:
            with ThreadPoolExecutor(max_workers=max(1, pr.parallel)) as pool:
                futures = [pool.submit(one, job) for job in todo]
                try:
                    done = as_completed(futures)
                    for f in done:
                        e = f.result()
                        self.record(e)
                        out.append(e)
                except KeyboardInterrupt:
                    for f in futures:
                        f.cancel()
                    getattr(self.ev, "stop_children", lambda: None)()
                    raise
        out.sort(key=lambda e: e.index)
        self.all += out
        return out

    def record(self, e):
        self.store.append(e)
        self.store.log(f"eval-{e.index:03d} {e.kind:8s} "
                       + (f"cost {e.cost:10.3f}" if e.ok else "FAILED          ")
                       + f"  {e.seconds:6.1f} s  {e.note}")

    def build_jacobian(self, cur):
        pr = self.pr
        h = pr.step_frac * pr.range
        h = np.where(cur.x - pr.lo > pr.hi - cur.x, -h, h)    # away from the nearer bound
        reqs = []
        for j, p in enumerate(pr.params):
            x = cur.x.copy()
            x[j] += h[j]
            reqs.append(("jacobian", x, f"d {p.name}", math.nan, math.nan))
        evs = self.batch(reqs)
        J = np.zeros((len(pr.targets), len(pr.params)))
        for j, e in enumerate(evs):
            if e.ok:
                J[:, j] = (e.m - cur.m) / h[j]
            else:
                self.store.log(f"Jacobian column {pr.params[j].name} left zero: its run failed")
        self.J, self.h = J, np.abs(h)
        self.J_note = f"built by perturbation about eval-{cur.index:03d}"

    def solve_step(self, cur, mu):
        """The damped, bounded Gauss-Newton step from cur: (x_new, predicted cost)."""
        pr, J = self.pr, self.J
        n = len(pr.params)
        r = pr.raw_residuals(cur.m)
        A_t = J / pr.tol[:, None]
        hinge = pr.above | pr.below
        violated = lambda v: (pr.above & (v > 0)) | (pr.below & (v < 0))
        active = ~hinge | violated(r)
        P = np.diag(math.sqrt(pr.lam) / pr.prior)
        r_p = math.sqrt(pr.lam) * (cur.x - pr.x0) / pr.prior
        eps = 1e-9 * pr.range
        held = np.zeros(n, bool)
        for _ in range(2 * n + 4):
            A = np.vstack([A_t[active], P])
            b = -np.concatenate([r[active], r_p])
            AtA, g = A.T @ A, A.T @ b
            D = np.diag(AtA).copy()
            free = ~held
            d = np.zeros(n)
            if free.any():
                M = AtA[np.ix_(free, free)] + mu * np.diag(D[free])
                d[free] = np.linalg.solve(M, g[free])
            push = ((cur.x <= pr.lo + eps) & (d < 0)) | ((cur.x >= pr.hi - eps) & (d > 0))
            new_active = active | violated(r + A_t @ d)
            if not (push & ~held).any() and (new_active == active).all():
                break
            held |= push
            active = new_active
        big = np.max(np.abs(d) / pr.range) if n else 0.0
        if big > pr.max_step:
            d *= pr.max_step / big
        x_new = np.clip(cur.x + d, pr.lo, pr.hi)
        m_lin = cur.m + J @ (x_new - cur.x)
        predicted = pr.cost(m_lin, x_new)[0]
        return x_new, predicted

    def broyden(self, a, b):
        pr = self.pr
        dz = (b.x - a.x) / pr.range
        if not dz @ dz > 0:
            return
        Jz = self.J * pr.range
        Jz += np.outer((b.m - a.m) - Jz @ dz, dz) / (dz @ dz)
        self.J = Jz / pr.range
        self.J_note += f", Broyden-updated to eval-{b.index:03d}"

    def run(self):
        pr, say = self.pr, self.store.log
        say(f"fit of {len(pr.params)} parameters to {len(pr.targets)} targets, "
            f"budget {self.budget} evaluations, {pr.parallel} at a time")
        cur = self.batch([("start", pr.x0.copy(), "", math.nan, math.nan)])[0]
        self.start = cur
        self.best = cur
        if not cur.ok:
            self.stop = "the start failed"
            return self.finish()
        mu = pr.mu0
        accepted, fails, fresh, rebuild = 0, 0, False, True
        while True:
            if cur.cost < pr.stop_below:
                self.stop = f"cost {cur.cost:.3f} below {pr.stop_below}"
                break
            if rebuild:
                # a resumed fit follows the record where a budget cut once skipped a rebuild
                skipped = self.store.cache.get(self.next, {}).get("kind", "jacobian") != "jacobian"
                if self.remaining() >= len(pr.params) and not skipped:
                    self.build_jacobian(cur)
                    fresh, fails, rebuild = True, 0, False
                    mu = min(mu, pr.mu0)        # a fresh Jacobian is trusted afresh
                elif self.J is None:
                    self.stop = "budget too small for a Jacobian"
                    break
                else:
                    rebuild = False
                    say("budget too small to rebuild the Jacobian: going on with Broyden's")
            if self.remaining() <= 0:
                self.stop = "evaluation budget spent"
                break
            reqs, m_try = [], mu
            for _ in range(4 * max(1, pr.parallel)):
                if len(reqs) >= min(pr.parallel, self.remaining()) or m_try > pr.mu_max:
                    break
                x, pred = self.solve_step(cur, m_try)
                same = np.max(np.abs(x - cur.x) / pr.range) < 1e-6 or any(
                    np.max(np.abs(x - q[1]) / pr.range) < 1e-6 for q in reqs)
                if not same:
                    reqs.append(("step", x, "", m_try, pred))
                m_try *= pr.mu_up
            if not reqs:
                self.stop = "no step leaves the current point (bounds and damping)"
                break
            evs = self.batch(reqs)
            better = [e for e in evs if e.cost < cur.cost]
            if better:
                e = min(better, key=lambda e: e.cost)
                gain = (cur.cost - e.cost) / cur.cost
                self.broyden(cur, e)
                cur, fresh, fails = e, False, 0
                accepted += 1
                mu = max(e.damping / pr.mu_down, pr.mu_min)
                self.best = cur
                say(f"accepted eval-{e.index:03d}: cost {e.cost:.3f} ({100 * gain:.1f}% lower), "
                    f"damping now {mu:.3g}")
                self.write_outputs()
                if gain < pr.min_improvement:
                    self.stop = f"the last accepted step lowered the cost by {100 * gain:.2f}% (< " \
                                f"{100 * pr.min_improvement:g}%)"
                    break
                if accepted % pr.rebuild_every == 0:
                    rebuild = True
            else:
                fails += len(evs)
                mu = reqs[-1][3] * pr.mu_up
                say(f"rejected {len(evs)} trial(s); damping now {mu:.3g}")
                if mu > pr.mu_max:
                    self.stop = "damping above its maximum without a lower cost"
                    break
                if fails >= 2 and not fresh:
                    rebuild = True
                elif fresh and fails >= pr.fail_limit:
                    self.stop = f"{fails} trials in a row on a fresh Jacobian found no lower cost"
                    break
        return self.finish()

    def finish(self):
        self.store.log(f"stopped: {self.stop}; best eval-{self.best.index:03d}, cost {self.best.cost:.3f}")
        self.write_outputs()
        return self.best

    # ---------------------------------------------------------- outputs

    def write_outputs(self):
        pr, b, s = self.pr, self.best, self.start
        out = self.store.out
        flags = []
        for p, x in zip(pr.params, b.x):
            eps = 1e-9 * p.range
            flags.append("AT LOWER BOUND" if x <= p.lo + eps else "AT UPPER BOUND" if x >= p.hi - eps else "")
        if b.ok:
            header = [f"Fitted by scripts/tune_earth.py ({self.config_name}), eval-{b.index:03d} ({b.kind}), "
                      f"{time.strftime('%Y-%m-%d %H:%M')}; {self.next} evaluations",
                      f"cost {b.cost:.3f} = targets {b.cost_t:.3f} + prior {b.cost_p:.3f} "
                      f"(start {s.cost:.3f})", "", "targets: value (aim, tolerance, normalised miss)"]
            for t, v, r in zip(pr.targets, b.m, pr.residuals(b.m)):
                header.append(f"  {t.label}: {v:.4g} (aim {t.aim:g} ± {t.tol:g}"
                              + (f", hinge {t.hinge}" if t.hinge else "") + f", miss {r:+.2f})")
            header += ["", "parameters: value (start, bounds)"]
            for p, v, fl in zip(pr.params, b.values, flags):
                header.append(f"  {p.name} = {fmt_value(v)} (start {p.start:g}, bounds "
                              f"{p.lower:g}–{p.upper:g})" + (f"  {fl}" if fl else ""))
            header.append("")
            with open(os.path.join(out, "best.params"), "w", encoding="utf-8") as f:
                f.write(params_text(pr, b.values, self.defaults, header))
        lines = self.report(flags)
        with open(os.path.join(out, "report.txt"), "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")

    def report(self, flags):
        pr, b, s = self.pr, self.best, self.start
        kinds = {k: sum(e.kind == k for e in self.all) for k in ("start", "jacobian", "step")}
        failed = sum(not e.ok for e in self.all)
        L = [f"Fit report: {self.config_name}, {time.strftime('%Y-%m-%d %H:%M')}",
             f"Evaluations: {self.next} of {self.budget} (start {kinds['start']}, Jacobian "
             f"{kinds['jacobian']}, steps {kinds['step']}; {failed} failed)",
             f"Stopped: {self.stop or 'still running'}",
             f"Cost: start {s.cost:.3f} (targets {s.cost_t:.3f}, prior {s.cost_p:.3f}) -> best "
             f"{b.cost:.3f} (targets {b.cost_t:.3f}, prior {b.cost_p:.3f}) at eval-{b.index:03d}"]
        low = min(self.all, key=lambda e: e.cost)
        if low is not b:
            L.append(f"Lowest cost of any evaluation: {low.cost:.3f} at eval-{low.index:03d} ({low.kind})")
        if not s.ok:
            return L
        w = max(len(t.label) for t in pr.targets + pr.monitors) + 2
        L += ["", "Targets (miss = (best - aim)/tolerance, after any hinge)",
              f"  {'':{w}}{'start':>10}{'best':>10}{'aim':>10}{'tol':>8}{'miss':>8}"]
        for t, a, v, r in zip(pr.targets, s.m, b.m, pr.residuals(b.m)):
            L.append(f"  {t.label:{w}}{a:10.4g}{v:10.4g}{t.aim:10.4g}{t.tol:8.3g}{r:+8.2f}"
                     + (f"  hinge {t.hinge}" if t.hinge else ""))
        if pr.monitors:
            L += ["", "Monitored", f"  {'':{w}}{'start':>10}{'best':>10}"]
            for t, a, v in zip(pr.monitors, s.mon, b.mon):
                L.append(f"  {t.label:{w}}{a:10.4g}{v:10.4g}")
        wp = max(len(p.name) for p in pr.params) + 2
        L += ["", "Parameters (pull = (best - start)/prior width, in fitted space)",
              f"  {'':{wp}}{'start':>10}{'best':>11}{'lower':>9}{'upper':>9}{'log':>5}{'prior':>8}{'pull':>7}"]
        for p, v, x, fl in zip(pr.params, b.values, b.x, flags):
            L.append(f"  {p.name:{wp}}{p.start:10.4g}{v:11.5g}{p.lower:9.4g}{p.upper:9.4g}"
                     f"{'yes' if p.log else 'no':>5}{p.prior:8.3g}{(x - p.x0) / p.prior:+7.2f}  {fl}")
        if self.J is None:
            return L
        Jn = self.J * self.h[None, :] / pr.tol[:, None]
        L += ["", "Jacobian, normalised: the change of each target, in its tolerances, for one Jacobian "
              f"step of each parameter ({pr.step_frac:g} of its range in fitted space, sign as +); "
              + self.J_note]
        cols = "".join(f"{f'P{j + 1}':>7}" for j in range(len(pr.params)))
        L.append(f"  {'':{w}}{cols}")
        for t, row in zip(pr.targets, Jn):
            L.append(f"  {t.label:{w}}" + "".join(f"{v:7.2f}" for v in row))
        L.append("  " + "  ".join(f"P{j + 1} {p.name}" for j, p in enumerate(pr.params)))
        U, S, Vt = np.linalg.svd(Jn, full_matrices=False)
        L += ["", "Singular values of the normalised Jacobian (small: directions the targets "
              "cannot tell apart)", "  " + "  ".join(f"{v:.3g}" for v in S)]
        L.append("Weakest directions (parameter steps, largest loadings):")
        for k in range(len(S) - 1, max(len(S) - 4, -1), -1):
            v = Vt[k]
            top = np.argsort(-np.abs(v))[:4]
            L.append(f"  {S[k]:8.3g}: " + ", ".join(f"{v[j]:+.2f} {pr.params[j].name}" for j in top))
        return L


# ---------------------------------------------------------------- self-test

class Synthetic:
    """A nonlinear stand-in for the model: noise of known size, chosen failures."""

    def __init__(self, fail_on, noise):
        self.fail_on, self.noise, self.calls = set(fail_on), noise, 0

    @staticmethod
    def f(a, b, c, d):
        return {"m1": math.log(a) + b * b, "m2": a * b, "m3": c, "m4": a / (1 + b),
                "m5": b + 0.1 * a * a, "m6": 0.1 * a + 0.002 * d, "m7": 2 * b, "mon": a + b + c + d}

    def run(self, index, kind, values):
        self.calls += 1
        a, b, c, d = values
        if index in self.fail_on or a > 8:
            return False, {}, 0.0, "synthetic failure"
        rng = np.random.default_rng(1000 + index)
        out = {k: v + self.noise * rng.standard_normal() for k, v in self.f(a, b, c, d).items()}
        return True, out, 0.0, ""


def self_test():
    """Seven targets of four parameters: one parameter's aim lies past its bound, one is hardly
    constrained, one target is a hinge, two evaluations fail (a Jacobian one and a step), and
    any run with a > 8 fails. Noise 0.005 = 0.1 tolerance per target, as in the model's runs."""
    truth = Synthetic.f(2.5, 0.3, 0.7, 3.0)
    cfg = {"parameters": [
        {"name": "a", "start": 1.0, "lower": 0.1, "upper": 10, "log": True},
        {"name": "b", "start": 0.5, "lower": 0.0, "upper": 1.0},
        {"name": "c", "start": 0.2, "lower": 0.0, "upper": 0.5},      # its aim, 0.7, is past the bound
        {"name": "d", "start": 2.0, "lower": 1.0, "upper": 4.0}],     # hardly constrained
        "targets": [{"source": f"global_means:{k}:global", "label": k, "target": truth[k],
                     "tolerance": 0.05} for k in ("m1", "m2", "m3", "m4", "m5", "m6")]
        + [{"source": "global_means:m7:global", "label": "m7", "target": 0.8, "tolerance": 0.05,
            "hinge": "above"}],
        "monitor": [{"source": "global_means:mon:global", "label": "mon"}],
        "parallel": 2, "budget": 60, "rebuild_every": 3}
    pr = Problem(cfg)
    tmp = tempfile.mkdtemp(prefix="tune_self_test_")
    try:
        def fit(name, budget, resume, noise=0.005, quiet=True):
            store = Store(pr, os.path.join(tmp, name), resume)
            if quiet:
                def log(text):
                    with open(os.path.join(store.out, "fit.log"), "a") as fl:
                        fl.write(text + "\n")
                store.log = log
            ev = Synthetic({2, 6}, noise)
            f = Fit(pr, store, ev, {}, budget, "self-test")
            return f, f.run(), ev

        def rows_of(name):
            with open(os.path.join(tmp, name, "evaluations.csv")) as fr:   # rows land as runs finish
                rows = [{k: v for k, v in r.items() if k != "seconds"} for r in csv.DictReader(fr)]
            return sorted(rows, key=lambda r: int(r["index"]))

        f, best, _ = fit("full", 60, False, quiet=False)
        a, b, c, d = best.values
        rows = rows_of("full")
        checks = {
            "every evaluation within the bounds": all(
                p.lower <= float(r[p.name]) <= p.upper for r in rows for p in pr.params),
            "the failures were recorded and the fit went on": sum(r["status"] == "failed" for r in rows) >= 2,
            "c held at its upper bound": abs(c - 0.5) < 1e-9,
            "a within 3% of 2.5": abs(a / 2.5 - 1) < 0.03,
            "b within 0.02 of 0.3": abs(b - 0.3) < 0.02,
            "the hinge satisfied (m7 <= 0.8 + 3 noise)": best.m[6] <= 0.8 + 3 * 0.005,
            "the cost down to the bound's miss plus noise":
                best.cost_t - ((0.5 - 0.7) / 0.05) ** 2 < 1.0 and f.start.cost > 10 * best.cost_t,
        }
        # --resume: fits cut short and resumed to 60 keep their record, rerun nothing and go on;
        # where the cut did not fall on a skipped Jacobian rebuild they match the uninterrupted fit
        for cut, same in ((15, True), (23, False), (30, False)):
            fit(f"cut{cut}", cut, False)
            before = rows_of(f"cut{cut}")
            _, best2, ev2 = fit(f"cut{cut}", 60, True)
            rows2 = rows_of(f"cut{cut}")
            checks[f"--resume after {cut}: nothing rerun, the record kept"
                   + (", ends as the full fit" if same else "")] = (
                ev2.calls == len(rows2) - cut and rows2[:cut] == before and len(rows2) > cut
                and (not same or (rows2 == rows and best2.index == best.index)))
        # without noise the prior holds the hardly constrained d near its start
        g, best3, _ = fit("clean", 60, False, noise=0.0)
        a3, b3, c3, d3 = best3.values
        checks["noise-free: a, b within 0.5%, d within 0.1 of its start"] = (
            abs(a3 / 2.5 - 1) < 0.005 and abs(b3 / 0.3 - 1) < 0.005 and abs(d3 - 2.0) < 0.1)
        print(f"\nnoisy: stop: {f.stop}; {f.next} evaluations; best eval-{best.index:03d}: a {a:.4g}, "
              f"b {b:.4g}, c {c:.4g}, d {d:.4g}; cost {f.start.cost:.2f} -> {best.cost:.3f}")
        print(f"noise-free: stop: {g.stop}; {g.next} evaluations; a {a3:.4g}, b {b3:.4g}, c {c3:.4g}, "
              f"d {d3:.4g}; cost {g.start.cost:.2f} -> {best3.cost:.3f}")
        print(f"(noisy d moved {(d - 2.0) / pr.params[3].prior:+.2f} prior widths: with lambda "
              f"{pr.lam:g} the prior costs {pr.lam:g} per width, less than the noise it is chasing)")
        for k, ok in checks.items():
            print(f"  {'ok  ' if ok else 'FAIL'} {k}")
        with open(os.path.join(tmp, "full", "report.txt")) as fr:
            print("\nreport of the noisy fit:\n" + fr.read())
        return 0 if all(checks.values()) else 1
    finally:
        shutil.rmtree(tmp)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("config", nargs="?")
    ap.add_argument("--max-evaluations", type=int)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--check", action="store_true", help="check the config's names and stop")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not a.config:
        ap.error("give a CONFIG.json, or --self-test")
    with open(a.config, encoding="utf-8") as f:
        cfg = {k: v for k, v in json.load(f).items() if not k.startswith("_")}
    pr = Problem(cfg)
    out = path_of(cfg["out_dir"])
    ev = ModelEvaluator(pr, out, print)      # checks every name before anything is written
    if a.check:
        print(f"{a.config}: {len(pr.params)} parameters, {len(pr.targets)} targets and "
              f"{len(pr.monitors)} monitored measures resolve; the start's params file:\n")
        print(params_text(pr, pr.naturals(pr.x0), ev.defaults, ["start"]))
        return
    store = Store(pr, out, a.resume)
    ev.say = store.log
    budget = a.max_evaluations if a.max_evaluations is not None else pr.budget
    fit = Fit(pr, store, ev, ev.defaults, budget, os.path.relpath(os.path.abspath(a.config), ROOT))
    if a.resume:
        store.log(f"resuming: {len(store.cache)} evaluations recorded")
    def on_term(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, on_term)
    try:
        fit.run()
    except KeyboardInterrupt:
        ev.stop_children()
        store.log("interrupted: continue with --resume")
        sys.exit(130)


if __name__ == "__main__":
    main()
