#!/usr/bin/env python3
"""Refit the closures fitted in runs after a change to the model, then check the result: the
sequence run by hand in M2.16.5 (output/m2.16.5/runs/*.sh, tune/fms3.sh), as one command.

Usage, from the repository root (numpy is the only package it needs):
    .venv/bin/python -I scripts/earth_chain.py run --params FILE --out DIR [options]
    .venv/bin/python -I scripts/earth_chain.py report --out FILE [--baseline DIR]... [--members DIR...]
                                               [--fine DIR] [--coupled DIR...] [--params FILE]
    .venv/bin/python -I scripts/earth_chain.py --self-test

run: the steps, in this order (--steps picks a subset; --from starts at one):
  thresholds  settle 2 years from --restart (3 from a cold start) with --params, saving a restart;
              fit moisture.condensation_humidity with scripts/tune_earth.py, its config built
              from reference/earth/tune/thresholds.json (one year from the settled restart, the
              settled run as reference_run, every other line of the params file fixed, the
              file's values as the starts); round to 2 decimals and write
              DIR/after-thresholds.params
  closures    settle 2 years again (from the latest settled restart) with that file; fit the
              eight closure constants from reference/earth/tune/closures.json the same way;
              round to 4 significant figures and write DIR/after-closures.params
  members     with the latest params file: settle 2 years, then three members a year apart
              (member-a from the settled restart; a control year; member-b; another; member-c).
              A member is the trio of tune/fms3.sh: the control for 1 year, doubled CO2 (x2/)
              and the sea 4 K warmer (p4/) for 1.25 years, side by side; forcing and feedback
              are added to the control's climate/global_means.csv as tune.forcing_2xco2 and
              tune.cess_feedback
  fine        at --fine-frequency: 3 years from a cold start saving a restart, then one trio
  coupled     the ocean coupled (no --prescribed-sea, the default twelve-year preset): at
              --climate-frequency the present and --co2 840 side by side, then at
              --fine-frequency with --monthly-cells
  then        DIR/report.txt (the report below over every finished run in DIR), printed

  A fitted value within 2% of its range (natural units, the bound included) of either bound
  stops the chain with status 3: the fit is written to DIR/report.txt and needs a decision.
  A failed run stops it with status 1 and its folder is kept. --out holding results of a step
  it is asked to run is refused (status 2); --from STEP resumes after the steps before STEP.

  options: --binary (target/release/fms-climate)  --levels (0.125,0.25,0.4,0.6,0.85)
           --restart FILE (a settled restart at --climate-frequency; without it settling starts
           cold)  --steps LIST  --from STEP  --threads N for each run launched side by side
           (5; the coupled pair, only two runs, takes N + 2)  --solo-threads N for each run
           launched alone (default: no --threads, the binary uses all cores)  --parallel N runs
           at a time in the fits (3; each fit run takes --threads N)  --climate-frequency (16: 2,562 cells)  --fine-frequency (32:
           10,242 cells)  --baseline DIR (repeatable; finished runs shown beside the new ones)
           --dry-run (print every command and its files; run and write nothing)

  Threads: alone (no --threads unless --solo-threads): the settling runs (settle-thresholds,
  settle-closures, members-spin, fine-spin), the control years members-y3 and members-y4, and the
  coupled run at the fine grid. Side by side (--threads N): the three runs of every trio; the
  coupled pair at --climate-frequency takes N + 2 (7 by default, as coupled.sh used).

  In DIR: one folder per run (run.log, run.err inside), its restart beside it as LABEL.fmsrst,
  the fits' configs (fit-STEP.json) and folders (fit-STEP/), the params files the fit steps
  write, RUNS.txt (one line per command launched) and report.txt.

report: a plain-text report over finished run folders (each with scorecard.csv and climate/):
  a. the params file (if given) and the runs; b. members: forcing, feedback and their parts,
  per member, mean and standard error; c. the comparison table of output/m2.16.5/runs/cmp.py;
  d. humidity of layers 2 to 6 over NCEP's by band, relative humidity in brackets; e. what must
  be kept on target (the table ON_TARGET below), OK or OUT. NCEP's top-layer temperature and
  humidity by band come from reference/earth/zonal_ncep_layers.csv, interpolated to the model's
  latitudes and averaged over its rows in each band (as cmp.py and bands.py; NCEP_BANDS below);
  where a run's layers are not the file's
  (reference/earth/circulation_ncep.csv), those values print "—".
"""
import argparse
import contextlib
import csv
import io
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

sys.dont_write_bytecode = True   # the self-test imports scripts/tune_earth.py

# ---------------------------------------------------------------- aims and fixed choices
# NCEP's top layer (σ 0 to 0.125 on the thin-top layers, interior interfaces 0.125, 0.25, 0.4, 0.6,
# 0.85), the global annual means of reference/earth/zonal_ncep_layers.csv as scripts/build_reference.py
# builds it and scripts/scorecard.py averages it: temperature_mass_mean_k (the top layer's temperature
# aim) and specific_humidity_g_kg (the top layer's humidity bound; the humidity above 300 hPa extended,
# O-75). Rebuilding the reference on other layers changes both.
NCEP_TOP_MASS_T = 212.63    # K
NCEP_TOP_Q = 0.00698        # g/kg
# What must stay on target after a chain: (label, scorecard measure or global_means field,
# aim, tolerance, decimals). The value is the members' mean where there are members.
ON_TARGET = [
    ("net at the top (W/m2)", "global net at the top", 1.0, 1.5, 2),
    ("clear-sky outgoing longwave (W/m2)", "global clear-sky outgoing longwave", 266.0, 1.0, 1),
    ("absorbed sunlight (W/m2)", "global absorbed sunlight", 241.4, 1.5, 1),
    ("longwave cloud effect (W/m2)", "global longwave cloud effect", 25.5, 1.5, 1),
    ("shortwave cloud effect (W/m2)", "global shortwave cloud effect", -45.7, 1.0, 1),
    ("downward longwave (W/m2)", "global downward longwave", 341.5, 2.0, 1),
    ("cloud cover", "global cloud cover", 0.674, 0.08, 3),
    ("top layer temperature (K)", "layer 1 global temperature", NCEP_TOP_MASS_T, 0.5, 2),
    ("land surface temperature (K)", "land surface temperature", 282.41, 0.5, 2),
    ("precipitable water (kg/m2)", "global precipitable water (NCEP)", 24.16, 1.0, 2),
    ("forcing of doubled CO2 (W/m2)", "tune.forcing_2xco2", 3.9, 0.15, 2),
]
# A coupled run at the fine grid: (label, (scorecard heading, measure), aim, tolerance, decimals).
COUPLED_ON_TARGET = [
    ("tropical ocean (K)", ("Temperature by region (ERA5 skin)", "Tropical ocean"), 300.19, 1.0, 2),
    ("Arctic Ocean (K)", ("Temperature by region (ERA5 skin)", "Arctic Ocean"), 261.95, 2.0, 2),
    ("land (K)", ("Temperature (ERA5)", "land surface temperature"), 282.41, 1.0, 2),
    ("Southern Ocean (K)", ("Temperature by region (ERA5 skin)", "Southern Ocean"), 274.90, 2.0, 2),
    ("global (K)", ("Temperature (ERA5)", "global surface temperature"), 288.28, 0.5, 2),
]
BOUND_SHARE = 0.02          # a fitted value this share of its range from a bound is "on" it
# How the report sets the model against NCEP by latitude band (top-layer temperature, humidity):
# NCEP's annual profile (the mean over the months by latitude) is interpolated to the model's
# latitudes and both are cos-weighted over the model's rows in the band, as
# output/m2.16.5/runs/cmp.py and bands.py did: both sides are then sampled at the same latitudes.
# ("band means", separate area-weighted band means of the reference rows and of the model rows,
# is kept in the code but not used: it mixes the two grids' sampling of steep gradients.)
NCEP_BANDS = "at model latitudes"

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STEPS = ("thresholds", "closures", "members", "fine", "coupled")
PYTHON = ".venv/bin/python"
TUNE = "scripts/tune_earth.py"
SCORECARD = "scripts/scorecard.py"
OFFSET = "scripts/offset_prescribed_sea.py"
HEIGHTMAP = "data/ETOPO_2022_v1_60s_N90W180_surface.tif"
SEA = "data/reference/prescribed_sea.bin"
SEA_PLUS4 = "data/reference/prescribed_sea_plus4.bin"
TERRAIN_FREQUENCY = 160
CO2_DOUBLED = 840
WARMING = 4.0               # kelvin of the warmer sea
SIDE_YEARS = 1.25           # the doubled-CO2 and warmer-sea runs (their final year skips 3 months)
TEMPLATES = {"thresholds": "reference/earth/tune/thresholds.json",
             "closures": "reference/earth/tune/closures.json"}
ROUNDING = {"thresholds": "2 decimals", "closures": "4 significant figures"}
NCEP_LAYERS = "reference/earth/zonal_ncep_layers.csv"
NCEP_CIRCULATION = "reference/earth/circulation_ncep.csv"
SIGMA_TOLERANCE = 1e-6
NAN = float("nan")


class Stop(Exception):
    """End the chain: a message and an exit status."""

    def __init__(self, message, status=1):
        super().__init__(message)
        self.status = status


def ab(p):
    """A path as the file system needs it (relative paths are from the repository root)."""
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


def shown(p):
    """A user's path (relative to the working directory) as written in commands: relative to
    the repository root where it lies inside it, else absolute."""
    a = os.path.abspath(p)
    r = os.path.relpath(a, ROOT)
    return a if r.startswith("..") else r


def cells_of(frequency):
    return 10 * frequency * frequency + 2


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return NAN


# ---------------------------------------------------------------- params files

def parse_params(text):
    """Ordered {name: value} of a params file's `name = value` lines."""
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        name, eq, value = s.partition("=")
        if not eq or not name.strip() or not value.strip():
            raise Stop(f"params line {n}: `{line}` is not name = value")
        out[name.strip()] = value.strip()
    return out


def replace_params(text, values, note):
    """The params file with each `name = value` line of `values` replaced (a name it lacks is
    added at the end), its comment header kept and `# note` added at the end of the header."""
    lines = text.splitlines()
    head = 0
    while head < len(lines) and (not lines[head].strip() or lines[head].lstrip().startswith("#")):
        head += 1
    while head > 0 and not lines[head - 1].strip():      # the note goes after the last comment
        head -= 1
    out = lines[:head] + [f"# {note}"]
    left = dict(values)
    for line in lines[head:]:
        s = line.strip()
        name = s.partition("=")[0].strip() if s and not s.startswith("#") else None
        if name in left:
            out.append(f"{name} = {left.pop(name)}")
        else:
            out.append(line)
    out += [f"{n} = {v}" for n, v in left.items()]
    return "\n".join(out) + "\n"


def split_name(name):
    """'a.b[1]' -> ('a.b', 1); 'a.b' -> ('a.b', None)."""
    if "[" in name:
        base, rest = name.split("[", 1)
        return base, int(rest.rstrip("]"))
    return name, None


def round_value(v, step):
    if step == "thresholds":
        return f"{float(f'{v:.2f}'):g}"
    s = f"{v:.4g}"
    return repr(float(s)) if "e" in s else s


def merged_values(candidate, fitted):
    """{base: value text} for the fitted {name or name[i]: value text}, array siblings from the
    candidate params."""
    out = {}
    for name, v in fitted.items():
        base, i = split_name(name)
        if i is None:
            out[base] = v
            continue
        if base not in out:
            if base not in candidate:
                raise Stop(f"{name}: the params file has no line for {base}")
            out[base] = [x.strip() for x in candidate[base].split(",")]
        if i >= len(out[base]):
            raise Stop(f"{name}: {base} has {len(out[base])} elements")
        out[base][i] = v
    return {b: (",".join(v) if isinstance(v, list) else v) for b, v in out.items()}


# ---------------------------------------------------------------- the fits

def load_template(step):
    with open(ab(TEMPLATES[step]), encoding="utf-8") as f:
        return json.load(f)


def fitted_bases(template):
    return sorted({split_name(p["name"])[0] for p in template["parameters"]})


def build_fit_config(template, candidate, binary, run_options, reference_run, out_dir,
                     parallel, threads):
    """A scripts/tune_earth.py config: the template completed with the run's fields, every
    candidate line not fitted as `fixed`, and the candidate's values as the starts."""
    bases = fitted_bases(template)
    cfg = json.loads(json.dumps(template))
    for p in cfg["parameters"]:
        base, i = split_name(p["name"])
        if base not in candidate:
            raise Stop(f"{p['name']}: the params file has no line for {base}; the fit needs its start")
        items = [x.strip() for x in candidate[base].split(",")]
        if (i or 0) >= len(items):
            raise Stop(f"{p['name']}: {base} = {candidate[base]} has {len(items)} element(s)")
        start = num(items[i or 0])
        if not p["lower"] <= start <= p["upper"]:
            raise Stop(f"{p['name']}: the params file's value {items[i or 0]} lies outside the "
                       f"template's bounds {p['lower']}–{p['upper']}")
        p["start"] = start
    cfg.update({
        "binary": binary, "python": PYTHON, "scorecard": SCORECARD,
        "reference_run": reference_run, "run_options": [str(o) for o in run_options],
        "fixed": [f"{n} = {v}" for n, v in candidate.items() if n not in bases],
        "parallel": parallel, "threads": threads, "command_prefix": [], "out_dir": out_dir})
    return cfg


def on_bound(value, lower, upper, share=BOUND_SHARE):
    """Within `share` of the range of either bound, the bound itself included."""
    edge = share * (upper - lower) * (1 + 1e-9)
    return value - lower <= edge or upper - value <= edge


def read_best(fit_dir):
    """(eval index, cost, {fitted name: value}) from tune_earth's best.params header."""
    path = os.path.join(ab(fit_dir), "best.params")
    if not os.path.exists(path):
        raise Stop(f"{fit_dir}: no best.params (the fit's start failed?): see {fit_dir}/fit.log")
    index, cost, values, in_params = None, NAN, {}, False
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("#"):
                break
            s = line[1:].strip()
            m = re.search(r"eval-(\d+)", s)
            if index is None and m:
                index = int(m.group(1))
            m = re.match(r"cost ([0-9.eE+-]+|inf)", s)
            if m:
                cost = num(m.group(1))
            if s.startswith("parameters:"):
                in_params = True
                continue
            if in_params and "=" in s:
                name, _, rest = s.partition("=")
                values[name.strip()] = float(rest.split()[0])
    if not values:
        raise Stop(f"{path}: no fitted values in its header")
    return index, cost, values


def target_label(spec):
    if "label" in spec:
        return spec["label"]
    s = spec["source"]
    if s.startswith("scorecard:"):
        return s.split("|", 1)[1].strip()
    return s[len("global_means:"):]


def evaluations_table(fit_dir, template):
    """Every evaluation's constants, targets and cost, from evaluations.csv."""
    path = os.path.join(ab(fit_dir), "evaluations.csv")
    if not os.path.exists(path):
        return [f"({fit_dir}/evaluations.csv not found)"]
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    params = [p["name"] for p in template["parameters"]]
    targets = [target_label(t) for t in template["targets"]]
    L = ["constants:"] + [f"  P{j + 1} {n}" for j, n in enumerate(params)]
    L += ["targets (aim ± tolerance):"] + [f"  T{j + 1} {n} ({t['target']:g} ± {t['tolerance']:g})"
                                           for j, (n, t) in enumerate(zip(targets, template["targets"]))]
    L.append(f"{'eval':>4} {'kind':8} {'status':6}" + "".join(f"{f'P{j + 1}':>9}" for j in range(len(params)))
             + "".join(f"{f'T{j + 1}':>9}" for j in range(len(targets))) + f"{'cost':>10}")
    for r in sorted(rows, key=lambda r: int(r["index"])):
        L.append(f"{r['index']:>4} {r['kind']:8} {r['status']:6}"
                 + "".join(f"{num(r.get(n)):9.4g}" for n in params)
                 + "".join(f"{num(r.get(n)):9.4g}" for n in targets) + f"{num(r.get('cost')):10.3f}")
    return L


# ---------------------------------------------------------------- forcing and feedback

def read_global_means(path):
    """{field: global value} of a climate/global_means.csv."""
    with open(path, newline="", encoding="utf-8") as f:
        return {r["field"]: float(r["global"]) for r in csv.DictReader(f) if r["global"]}


def net_of(g):
    return g["rad.absorbed_shortwave"] - g["rad.outgoing_longwave"]


def forcing_feedback(control, doubled, warmer):
    """(forcing of doubled CO2, feedback per K of the warmer sea) from three {field: value}."""
    n0 = net_of(control)
    return net_of(doubled) - n0, -(net_of(warmer) - n0) / WARMING


def mean_se(values):
    """Mean and standard error (sample standard deviation over √n); the error NaN for one value."""
    v = np.asarray(values, float)
    n = len(v)
    m = float(v.mean())
    return m, (float(np.sqrt(np.sum((v - m) ** 2) / (n - 1) / n)) if n > 1 else NAN)


# ---------------------------------------------------------------- the report

# The comparison table of output/m2.16.5/runs/cmp.py: (label, key, aim, decimals); a key of None
# is a heading; an aim of None takes the first run's observed value.
BANDS_T1 = [("90S-60S", -90, -60), ("60S-30S", -60, -30), ("30S-30N", -30, 30), ("30N-60N", 30, 60),
            ("60N-90N", 60, 90)]
BANDS_Q = [("60S-30S", -60, -30), ("30S-10S", -30, -10), ("10S-10N", -10, 10), ("10N-30N", 10, 30),
           ("30N-60N", 30, 60), ("global", -90, 90)]
CMP_ROWS = [("TOP LAYER", None, None, 0),
            ("temperature, global (K)", "layer 1 global temperature", f"{NCEP_TOP_MASS_T:.2f} mass", 2),
            ("  minus NCEP mass mean, global", "dT1 global", "0", 2)] + \
           [(f"  minus NCEP mass mean, {n}", f"dT1 {n}", "0", 2) for n, _, _ in BANDS_T1] + \
           [("humidity (g/kg)", "layer 1 global specific humidity", f"<={NCEP_TOP_Q:g}", 4),
            ("sunlight absorbed (W/m2)", "top shortwave", "~17 above 250 hPa", 1), ("longwave (W/m2)", "top longwave", "", 1),
            ("convection (W/m2)", "top convection", "", 1), ("dynamics, the remainder (W/m2)", "top dyn", "", 1),
            ("RADIATION", None, None, 0),
            ("clear-sky outgoing longwave", "global clear-sky outgoing longwave", "266.0", 1),
            ("clear-sky absorbed sunlight", "global clear-sky absorbed sunlight", None, 1),
            ("outgoing longwave", "global outgoing longwave", None, 1), ("absorbed sunlight", "global absorbed sunlight", None, 1),
            ("net at the top", "global net at the top", None, 2),
            ("longwave cloud effect", "global longwave cloud effect", None, 1), ("shortwave cloud effect", "global shortwave cloud effect", None, 1),
            ("clear-sky downward longwave", "global clear-sky downward longwave", None, 1), ("downward longwave", "global downward longwave", "341.5", 1),
            ("forcing of doubled CO2", "tune.forcing_2xco2", "3.9", 2), ("feedback (W/m2 per K)", "tune.cess_feedback", "1.7", 2),
            ("STATE", None, None, 0)] + \
           [(f"layer {k} temperature (K)", f"layer {k} global temperature", None, 2) for k in range(2, 7)] + \
           [(f"layer {k} humidity (g/kg)", f"layer {k} global specific humidity", None, 3) for k in range(2, 7)] + \
           [("precipitable water (kg/m2)", "global precipitable water (NCEP)", None, 2), ("land temperature (K)", "land surface temperature", None, 2),
            ("rain (mm/day)", "global precipitation", None, 2), ("convective share of rain", "convective share of rain", "", 3),
            ("sensible heat (W/m2)", "global sensible heat", "20.7", 1), ("latent heat (W/m2)", "global latent heat", "82.0", 1),
            ("cloud cover", "global cloud cover", None, 3),
            ("CIRCULATION", None, None, 0),
            ("south Hadley strength", "south Hadley strength (NCEP)", None, 1), ("north Hadley strength", "north Hadley strength (NCEP)", None, 1),
            ("south Hadley edge", "south Hadley edge (NCEP)", None, 1), ("north Hadley edge", "north Hadley edge (NCEP)", None, 1),
            ("south upper jet speed", "south upper jet speed (NCEP 250 hPa)", None, 1), ("north upper jet speed", "north upper jet speed (NCEP 250 hPa)", None, 1),
            ("south upper jet latitude", "south upper jet latitude (NCEP 250 hPa)", None, 1), ("north upper jet latitude", "north upper jet latitude (NCEP 250 hPa)", None, 1),
            ("south surface westerlies (m/s)", "south surface westerlies speed (ERA5 10 m)", None, 2),
            ("rain map correlation", "map correlation precipitation", "", 3), ("rain at 20-30 deg", "rain at 20–30°", None, 2),
            ("largest jump, lowest interface (K)", "largest jump across the lowest interface", "", 1)]


def in_band(lat, lo, hi):
    lat = np.asarray(lat)
    return (lat >= lo) & ((lat < hi) | ((hi >= 90) & (lat <= hi)))


class NcepLayers:
    """NCEP's layer table (reference/earth/zonal_ncep_layers.csv): annual means by latitude,
    area-weighted over bands; and the layer set it was built on."""

    def __init__(self, path=NCEP_LAYERS, circulation=NCEP_CIRCULATION):
        cols = {}
        with open(ab(path), newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                for k, v in r.items():
                    cols.setdefault(k, []).append(num(v))
        self.t = {k: np.array(v) for k, v in cols.items()}
        self.sigma = None
        if os.path.exists(ab(circulation)):
            meas = {}
            with open(ab(circulation), newline="", encoding="utf-8") as f:
                for r in csv.DictReader(f):
                    meas[r["measure"]] = num(r["value"])
            s = []
            while f"sigma_interface_{len(s) + 1}" in meas:
                s.append(meas[f"sigma_interface_{len(s) + 1}"])
            self.sigma = tuple(s) if s and all(map(math.isfinite, s)) else None

    def profile(self, column, layer):
        """(latitudes, annual mean over the months, area share) of a column on one layer."""
        t = self.t
        sel = (t["layer"] == layer) & np.isfinite(t[column])
        lats = np.unique(t["latitude_deg"][sel])
        v = np.array([t[column][sel & (t["latitude_deg"] == lat)].mean() for lat in lats])
        w = np.array([t["area_share"][sel & (t["latitude_deg"] == lat)].mean() for lat in lats])
        return lats, v, w

    def band_mean(self, column, layer, lo, hi):
        """The annual mean (over the months) of a column on one layer, area-weighted over the
        latitudes lo <= latitude < hi (90 included in a band ending at 90)."""
        lats, v, w = self.profile(column, layer)
        m = in_band(lats, lo, hi)
        return float(np.sum(v[m] * w[m]) / np.sum(w[m])) if np.sum(w[m]) > 0 else NAN

    def at(self, column, layer, lat):
        """The annual profile interpolated to the given latitudes."""
        lats, v, _ = self.profile(column, layer)
        return np.interp(lat, lats, v)


def run_interfaces(summary_path):
    """The interior σ interfaces on line 1 of a run's summary.txt, or None."""
    if not os.path.exists(summary_path):
        return None
    with open(summary_path, encoding="utf-8") as f:
        first = f.readline()
    m = re.search(r"interfaces σ = \[([^\]]*)\]", first)
    try:
        return tuple(float(x) for x in m.group(1).split(",") if x.strip()) if m else None
    except ValueError:
        return None


def same_layers(a, b):
    return (a is not None and b is not None and len(a) == len(b)
            and all(abs(x - y) <= SIGMA_TOLERANCE for x, y in zip(a, b)))


class Run:
    """A finished run folder, read as output/m2.16.5/runs/cmp.py reads it, plus what the other
    tables need."""

    def __init__(self, path, ref):
        self.path = path
        self.name = os.path.basename(os.path.normpath(path))
        p = ab(path)
        for need in ("scorecard.csv", "climate/global_means.csv", "climate/zonal_mean.csv"):
            if not os.path.exists(os.path.join(p, need)):
                raise Stop(f"{path}: no {need} (not a finished run with a scorecard)")
        with open(os.path.join(p, "scorecard.csv"), newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        s = {r["measure"]: r for r in rows}
        self.d, self.obs = {}, {}
        for k, r in s.items():
            for col, into in (("model", self.d), ("observed", self.obs)):
                try:
                    into[k] = float(r[col])
                except ValueError:
                    pass
        self.sc = {(r["heading"], r["measure"]): num(r["model"]) for r in rows}
        self.gm = read_global_means(os.path.join(p, "climate", "global_means.csv"))
        self.d.update(self.gm)
        if "tune.forcing_2xco2" not in self.d and self.has_trio():
            f, b = forcing_feedback(self.gm, read_global_means(os.path.join(p, "x2", "climate", "global_means.csv")),
                                    read_global_means(os.path.join(p, "p4", "climate", "global_means.csv")))
            self.d["tune.forcing_2xco2"], self.d["tune.cess_feedback"] = f, b
        hz = os.path.join(p, "climate", "heating_zonal.csv")
        if os.path.exists(hz):
            with open(hz, newline="", encoding="utf-8") as f:
                rows = [r for r in csv.DictReader(f) if r["layer"] == "1"]
            lat = np.array([float(r["latitude_deg"]) for r in rows])
            w = np.cos(np.radians(lat))
            w /= w.sum()
            # K/day to W/m2: 29.2 for a quarter of the column's mass, scaled to the top layer's own
            # thickness (twice its mid-level's sigma, since it starts at sigma 0).
            watts = 29.2 * 2.0 * float(rows[0]["sigma_mid"]) / 0.25
            for c in ("shortwave", "longwave", "convection", "physics_total"):
                self.d["top " + c] = watts * float(np.sum(w * np.array([float(r[c]) for r in rows])))
        if "top physics_total" in self.d:
            self.d["top dyn"] = -self.d["top physics_total"]
        with open(os.path.join(p, "climate", "zonal_mean.csv"), newline="", encoding="utf-8") as f:
            z = list(csv.DictReader(f))
        self.lat = np.array([float(r["latitude_deg"]) for r in z])
        self.w = np.cos(np.radians(self.lat))
        self.t1 = np.array([float(r["dyn.temperature_l1"]) for r in z])
        self.q = np.array([[float(r[f"atm.specific_humidity_l{k}"]) for k in range(1, 7)] for r in z])
        self.rh = np.array([[float(r[f"atm.relative_humidity_l{k}"]) for k in range(1, 7)] for r in z])
        summary = os.path.join(p, "climate", "summary.txt")
        self.sigma = run_interfaces(summary)
        self.cells = None
        if os.path.exists(summary):
            with open(summary, encoding="utf-8") as f:
                m = re.search(r"(\d+) cells", f.readline())
            self.cells = int(m.group(1)) if m else None
        self.ncep_ok = same_layers(self.sigma, ref.sigma)
        self.ref = ref
        if self.ncep_ok:
            for name, lo, hi in [("global", -90, 90)] + BANDS_T1:
                self.d["dT1 " + name] = self.band(self.t1, lo, hi) - self.ncep_band("temperature_mass_mean_k", 1, lo, hi)

    def band(self, v, lo, hi):
        m = in_band(self.lat, lo, hi)
        return float(np.sum(self.w[m] * v[m]) / self.w[m].sum())

    def ncep_band(self, column, layer, lo, hi):
        """NCEP's band mean as NCEP_BANDS says."""
        if NCEP_BANDS == "at model latitudes":
            return self.band(self.ref.at(column, layer, self.lat), lo, hi)
        if NCEP_BANDS != "band means":
            raise Stop(f"NCEP_BANDS = {NCEP_BANDS!r}: write 'band means' or 'at model latitudes'")
        return self.ref.band_mean(column, layer, lo, hi)

    def has_trio(self):
        p = ab(self.path)
        return all(os.path.exists(os.path.join(p, s, "climate", "global_means.csv")) for s in ("x2", "p4"))


def members_table(members):
    """output/m2.16.5/runs/members.py's table."""
    L = [f"{'member':10} {'forcing':>8} {'clr OLR':>8} {'dASR':>7} {'dLWCRE':>7} {'dT1':>6} | {'feedback':>8} "
         f"{'clr LW/K':>9} {'dLWCRE/K':>9} {'dSWCRE/K':>9} {'dT1':>6} | {'net':>6} {'T1':>7}"]
    rows = []

    def line(lab, v):
        return (f"{lab:10} {v[0]:8.2f} {v[1]:8.2f} {v[2]:7.2f} {v[3]:7.2f} {v[4]:6.2f} | {v[5]:8.2f} {v[6]:9.2f} "
                f"{v[7]:9.2f} {v[8]:9.2f} {v[9]:6.2f} | {v[10]:6.2f} {v[11]:7.2f}")

    for r in members:
        p = ab(r.path)
        if not r.has_trio():
            raise Stop(f"{r.path}: a member needs x2/ and p4/ inside it, each with climate/global_means.csv")
        c = r.gm
        x = read_global_means(os.path.join(p, "x2", "climate", "global_means.csv"))
        q = read_global_means(os.path.join(p, "p4", "climate", "global_means.csv"))
        d = lambda o, k: o[k] - c[k]
        f, b = forcing_feedback(c, x, q)
        row = [f, -d(x, "rad.clear_outgoing_longwave"), d(x, "rad.absorbed_shortwave"),
               d(x, "rad.longwave_cloud_effect"), d(x, "dyn.temperature_l1"),
               b, d(q, "rad.clear_outgoing_longwave") / WARMING, d(q, "rad.longwave_cloud_effect") / WARMING,
               d(q, "rad.shortwave_cloud_effect") / WARMING, d(q, "dyn.temperature_l1"),
               net_of(c), c["dyn.temperature_l1"]]
        rows.append(row)
        L.append(line(r.name, row))
    if len(rows) > 1:
        stats = [mean_se([r[i] for r in rows]) for i in range(len(rows[0]))]
        L.append(line("mean", [s[0] for s in stats]))
        L.append(line("std error", [s[1] for s in stats]))
    return L


def fmt(v, dec, width):
    return f"{'—':>{width}}" if v is None or not math.isfinite(v) else f"{v:{width}.{dec}f}"


def cmp_table(runs):
    obs = runs[0].obs
    width = max([10] + [len(r.name) + 2 for r in runs])
    L = [f"{'':38}{'aim':>12}" + "".join(f"{r.name:>{width}}" for r in runs)]
    for label, key, aim, dec in CMP_ROWS:
        if key is None:
            L.append(label)
            continue
        a = aim if aim is not None else (f"{obs[key]:.{dec}f}" if key in obs else "")
        L.append(f"{label:38}{a:>12}" + "".join(fmt(r.d.get(key, NAN), dec, width) for r in runs))
    return L


def humidity_bands(run, ref):
    L = [f"{run.name}: q over NCEP's (RH), layers 2..6"
         + ("" if run.ncep_ok else "  (the run's layers are not the reference's: no NCEP values)")]
    for name, lo, hi in BANDS_Q:
        cells = []
        for k in range(2, 7):
            rh = run.band(run.rh[:, k - 1], lo, hi)
            if run.ncep_ok:
                share = run.band(run.q[:, k - 1], lo, hi) / (run.ncep_band("specific_humidity_g_kg", k, lo, hi) / 1000)
                cells.append(f"  {share:4.2f} ({rh:4.2f})")
            else:
                cells.append(f"  {'—':>4} ({rh:4.2f})")
        L.append(f"  {name:9}" + "".join(cells))
    return L


def verdict(v, aim, tol):
    if v is None or not math.isfinite(v):
        return "—"
    return "OK" if abs(v - aim) <= tol * (1 + 1e-9) else "OUT"


def on_target_tables(runs, members, fine, coupled, fine_cells):
    L = []
    if members:
        main_label, main = "members' mean", lambda key: mean_se([m.d.get(key, NAN) for m in members])[0]
    elif runs:
        main_label, main = runs[0].name, lambda key: runs[0].d.get(key, NAN)
    else:
        return L
    head = f"{'':36}{'aim':>9}{'tol':>7}   {main_label:>16}"
    if fine is not None:
        head += f"   {fine.name:>16}"
    L.append(head)
    for label, key, aim, tol, dec in ON_TARGET:
        v = main(key)
        s = f"{label:36}{aim:9.{dec}f}{tol:7.{dec}f}   {fmt(v, dec, 11)} {verdict(v, aim, tol):>4}"
        if fine is not None:
            fv = fine.d.get(key, NAN)
            s += f"   {fmt(fv, dec, 11)} {verdict(fv, aim, tol):>4}"
        L.append(s)
    at_fine = [r for r in coupled if r.cells == fine_cells]
    if at_fine:
        L += ["", "Coupled, at the fine grid:", f"{'':36}{'aim':>9}{'tol':>7}"
              + "".join(f"   {r.name:>16}" for r in at_fine)]
        for label, key, aim, tol, dec in COUPLED_ON_TARGET:
            L.append(f"{label:36}{aim:9.{dec}f}{tol:7.{dec}f}"
                     + "".join(f"   {fmt(r.sc.get(key, NAN), dec, 11)} {verdict(r.sc.get(key, NAN), aim, tol):>4}"
                               for r in at_fine))
    return L


def build_report(params=None, baselines=(), members=(), fine=None, coupled=(), fine_cells=None,
                 notes=()):
    """The report over finished run folders (paths), as text."""
    ref = NcepLayers()
    B = [Run(p, ref) for p in baselines]
    M = [Run(p, ref) for p in members]
    F = Run(fine, ref) if fine else None
    C = [Run(p, ref) for p in coupled]
    if fine_cells is None:
        fine_cells = F.cells if F is not None and F.cells else cells_of(32)
    every = B + M + ([F] if F else []) + C
    L = [f"Earth chain report, {time.strftime('%Y-%m-%d %H:%M')}", "",
         "a. Params and runs", f"  params: {params if params else '(not given)'}"]
    L += [f"  {n}" for n in notes]
    for role, rs in (("baseline", B), ("member", M), ("fine", [F] if F else []), ("coupled", C)):
        for r in rs:
            L.append(f"  {role:9}{r.path}" + (f"  ({r.cells} cells)" if r.cells else ""))
    if not every:
        L.append("  (no finished runs)")
        return "\n".join(L) + "\n"
    L += ["", "b. Members: doubled CO2 (forcing and its parts) and the sea 4 K warmer (feedback and its "
          "parts, per K); the control's net and top-layer temperature"]
    L += ["  " + s for s in members_table(M)] if M else ["  (no members)"]
    L += ["", f"c. Side by side (the top layer's NCEP mass mean from {NCEP_LAYERS}, {NCEP_BANDS})"]
    L += ["  " + s for s in cmp_table(every)]
    L += ["", f"d. Humidity of layers 2 to 6 over NCEP's ({NCEP_LAYERS}, {NCEP_BANDS}), by band; the "
          "model's relative humidity in brackets"]
    for r in every:
        L += ["  " + s for s in humidity_bands(r, ref)]
    L += ["", "e. Kept on target (OK when |value - aim| <= tolerance)"]
    L += ["  " + s if s else "" for s in on_target_tables(every, M, F, C, fine_cells)]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- the chain

class Chain:
    def __init__(self, a):
        self.a = a
        self.dry = a.dry_run
        self.out = shown(a.out)
        self.binary = shown(a.binary)
        self.params0 = shown(a.params)
        self.restart0 = shown(a.restart) if a.restart else None
        self.baselines = [shown(b) for b in (a.baseline or [])]
        self.planned = []          # (label, argv) of every command, in order
        self.made = set()          # files this invocation's steps will have written (dry run)
        self.children = []
        self.notes = []

    # paths and the record
    def p(self, *parts):
        return os.path.join(self.out, *parts)

    def exists(self, path):
        return path in self.made or os.path.exists(ab(path))

    def say(self, text):
        print(text if not self.dry else f"       · {text}", flush=True)

    def record(self, label, cmd, files=""):
        self.planned.append((label, list(cmd)))
        if self.dry:
            print(f"[{len(self.planned):2}] {label}: {shlex.join(cmd)}", flush=True)
            if files:
                print(f"       files: {files}", flush=True)
            return
        os.makedirs(ab(self.out), exist_ok=True)
        with open(ab(self.p("RUNS.txt")), "a", encoding="utf-8") as f:
            f.write(f"{time.strftime('%Y-%m-%d %H:%M')} {label}: {shlex.join(cmd)}\n")
        print(f"{time.strftime('%Y-%m-%d %H:%M')} {label}" + (f"  ({files})" if files else ""), flush=True)

    # what each step leaves in --out
    def step_outputs(self, step):
        a = self.a
        if step in ("thresholds", "closures"):
            names = [f"settle-{step}", f"settle-{step}.fmsrst", f"fit-{step}", f"fit-{step}.json",
                     f"after-{step}.params"]
        elif step == "members":
            names = ["members-spin", "members-spin.fmsrst", "member-a", "members-y3", "members-y3.fmsrst",
                     "member-b", "members-y4", "members-y4.fmsrst", "member-c"]
        elif step == "fine":
            names = ["fine-spin", "fine-spin.fmsrst", "fine"]
        else:
            c, f = cells_of(a.climate_frequency), cells_of(a.fine_frequency)
            names = [f"coupled-{c}", f"coupled-{c}-2xco2", f"coupled-{f}"]
        return [self.p(n) for n in names]

    def latest_params(self, step):
        for s in reversed(STEPS[:STEPS.index(step)]):
            if s in TEMPLATES and self.exists(self.p(f"after-{s}.params")):
                return self.p(f"after-{s}.params")
        return self.params0

    def latest_restart(self, step):
        for s in reversed(STEPS[:STEPS.index(step)]):
            if s in TEMPLATES and self.exists(self.p(f"settle-{s}.fmsrst")):
                return self.p(f"settle-{s}.fmsrst")
        return self.restart0

    # model runs
    def options(self, frequency, params, sea=SEA, threads=None):
        """The common run options; `threads` None: a run alone (--solo-threads, else none)."""
        o = ["--terrain-frequency", str(TERRAIN_FREQUENCY), "--climate-frequency", str(frequency),
             "--heightmap", HEIGHTMAP]
        if sea:
            o += ["--prescribed-sea", sea]
        o += ["--levels", self.a.levels, "--params", params]
        threads = threads if threads is not None else self.a.solo_threads
        return o + (["--threads", str(threads)] if threads is not None else [])

    def launch(self, label, args, out_dir):
        """Start `binary run args --out-dir out_dir` (logs in out_dir); None in a dry run."""
        cmd = [self.binary, "run"] + args + ["--out-dir", out_dir]
        it = dict(zip(args[::1], args[1::1]))
        files = "; ".join(f"{k} {it[o]}" for o, k in (("--params", "params"), ("--restart", "restart in"),
                                                       ("--save-restart", "restart out"),
                                                       ("--prescribed-sea", "sea")) if o in it)
        files += f"; output {out_dir}/ (run.log, run.err)"
        self.record(label, cmd, files)
        if "--save-restart" in it:
            self.made.add(it["--save-restart"])
        self.made.add(out_dir)
        if self.dry:
            return None
        d = ab(out_dir)
        os.makedirs(d, exist_ok=True)
        so = open(os.path.join(d, "run.log"), "w")
        se = open(os.path.join(d, "run.err"), "w")
        proc = subprocess.Popen(cmd, stdout=so, stderr=se, cwd=ROOT)
        so.close()
        se.close()
        self.children.append(proc)
        return proc

    def wait(self, jobs):
        """Wait for [(label, proc, out_dir)]; stop the chain if any failed."""
        if self.dry:
            return
        failed = []
        for label, proc, out_dir in jobs:
            rc = proc.wait()
            self.children.remove(proc)
            d = ab(out_dir)
            why = (f"exit status {rc}" if rc != 0 else
                   "blew up (dump in blowup/)" if os.path.isdir(os.path.join(d, "blowup")) else
                   "no climate/global_means.csv" if not os.path.exists(os.path.join(d, "climate", "global_means.csv"))
                   else None)
            if why:
                failed.append(f"{label} FAILED ({why}): see {out_dir}/run.err; its folder is kept")
        if failed:
            raise Stop("\n".join(failed))

    def run_one(self, label, args, out_dir):
        self.wait([(label, self.launch(label, args, out_dir), out_dir)])

    def scorecard(self, run_dir):
        cmd = [PYTHON, "-I", SCORECARD, run_dir, "--csv", f"{run_dir}/scorecard.csv"]
        self.record(f"scorecard {os.path.basename(run_dir)}", cmd, f"writes {run_dir}/scorecard.csv, scorecard.txt")
        if self.dry:
            return
        with open(ab(f"{run_dir}/scorecard.txt"), "w") as f:
            rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT).returncode
        if rc != 0:
            raise Stop(f"scorecard of {run_dir} failed (exit status {rc}): see {run_dir}/scorecard.txt")

    def settle(self, label, params, restart, frequency, score):
        """Two years from `restart` (three from a cold start), saving LABEL.fmsrst."""
        saved = self.p(f"{label}.fmsrst")
        years = ["--restart", restart, "--years", "2"] if restart else ["--years", "3"]
        self.run_one(label, self.options(frequency, params) + years + ["--save-restart", saved], self.p(label))
        if score:
            self.scorecard(self.p(label))
        return saved

    def trio(self, label, params, restart, frequency):
        """The control for 1 year, doubled CO2 and the sea 4 K warmer for 1.25, side by side
        (output/m2.16.5/tune/fms3.sh); forcing and feedback added to the control's
        global_means.csv; the side runs keep global_means.csv, summary.txt and run.err."""
        d = self.p(label)
        if not self.exists(SEA_PLUS4):
            cmd = [PYTHON, "-I", OFFSET, SEA, SEA_PLUS4, f"{WARMING:g}"]
            self.record("warmer sea", cmd, f"writes {SEA_PLUS4}")
            self.made.add(SEA_PLUS4)
            if not self.dry and subprocess.run(cmd, cwd=ROOT).returncode != 0:
                raise Stop(f"{OFFSET} failed: {SEA_PLUS4} not written")
        base = ["--restart", restart]
        n = self.a.threads                      # three runs side by side
        jobs = []
        for sub, args in (
                ("", self.options(frequency, params, threads=n) + base + ["--years", "1"]),
                ("x2", self.options(frequency, params, threads=n) + base + ["--years", f"{SIDE_YEARS:g}", "--co2", str(CO2_DOUBLED)]),
                ("p4", self.options(frequency, params, SEA_PLUS4, threads=n) + base + ["--years", f"{SIDE_YEARS:g}"])):
            out = f"{d}/{sub}" if sub else d
            jobs.append((f"{label}/{sub}" if sub else label, self.launch(f"{label}/{sub}" if sub else label, args, out), out))
        self.wait(jobs)
        self.say(f"append tune.forcing_2xco2 and tune.cess_feedback to {d}/climate/global_means.csv; "
                 f"keep only global_means.csv, summary.txt and run.err of {d}/x2 and {d}/p4")
        if not self.dry:
            gm = lambda s: read_global_means(ab(os.path.join(d, s, "climate", "global_means.csv")))
            f, b = forcing_feedback(gm(""), gm("x2"), gm("p4"))
            with open(ab(f"{d}/climate/global_means.csv"), "a", encoding="utf-8") as fh:
                fh.write(f"tune.forcing_2xco2,W/m2,{f:.6g},,\n")
                fh.write(f"tune.cess_feedback,W/m2/K,{b:.6g},,\n")
            self.say(f"{label}: forcing {f:.2f} W/m2, feedback {b:.2f} W/m2 per K")
            for s in ("x2", "p4"):
                for dirpath, _, files in os.walk(ab(f"{d}/{s}")):
                    for name in files:
                        if name not in ("global_means.csv", "summary.txt", "run.err"):
                            os.remove(os.path.join(dirpath, name))
        self.scorecard(d)

    # the steps
    def fit_step(self, step):
        a = self.a
        params = self.latest_params(step)
        restart = self.latest_restart(step)
        self.say(f"{step}: params {params}; settling from {restart or 'a cold start'}")
        settled = self.settle(f"settle-{step}", params, restart, a.climate_frequency, score=True)
        template = load_template(step)
        cfg_path, fit_dir, after = self.p(f"fit-{step}.json"), self.p(f"fit-{step}"), self.p(f"after-{step}.params")
        stand_in = self.dry and not os.path.exists(ab(params))
        src = self.params0 if stand_in else params
        with open(ab(src), encoding="utf-8") as f:
            candidate = parse_params(f.read())
        run_options = ["--terrain-frequency", str(TERRAIN_FREQUENCY), "--climate-frequency", str(a.climate_frequency),
                       "--heightmap", HEIGHTMAP, "--prescribed-sea", SEA, "--restart", settled, "--years", "1",
                       "--levels", a.levels]
        cfg = build_fit_config(template, candidate, self.binary, run_options, self.p(f"settle-{step}"),
                               fit_dir, a.parallel, a.threads)
        starts = ", ".join(f"{p['name']} {p['start']:g}" for p in cfg["parameters"])
        self.say(f"write {cfg_path} from {TEMPLATES[step]}: {len(cfg['fixed'])} fixed lines; starts "
                 + (f"(shown from {src}; the run takes them from {params}) " if stand_in else "") + starts)
        if not self.dry:
            os.makedirs(ab(self.out), exist_ok=True)
            with open(ab(cfg_path), "w", encoding="utf-8") as f:
                json.dump(cfg, f, indent=1, ensure_ascii=False)
                f.write("\n")
        self.made.add(cfg_path)
        cmd = [PYTHON, "-I", TUNE, cfg_path]
        self.record(f"fit-{step}", cmd, f"config {cfg_path}; output {fit_dir}/ (fit.log, evaluations.csv, "
                                         f"best.params, report.txt); {a.parallel} runs at a time, "
                                         f"{a.threads} threads each")
        self.made.add(fit_dir)
        if self.dry:
            self.say(f"read {fit_dir}/best.params; stop with status 3 if a value is within "
                     f"{100 * BOUND_SHARE:g}% of its range of a bound; else round to {ROUNDING[step]} and write {after}")
            self.made.add(after)
            return
        rc = subprocess.run(cmd, cwd=ROOT).returncode
        if rc != 0:
            raise Stop(f"fit-{step}: {TUNE} exit status {rc}: see {fit_dir}/fit.log")
        index, cost, best = read_best(fit_dir)
        bounds = {p["name"]: (p["lower"], p["upper"]) for p in template["parameters"]}
        lines = [f"{step}: best eval-{index:03d} of {fit_dir}, cost {cost:.3f}"]
        hit = []
        for name, v in best.items():
            lo, hi = bounds[name]
            share = min(v - lo, hi - v) / (hi - lo)
            flag = on_bound(v, lo, hi)
            hit += [name] if flag else []
            lines.append(f"  {name} = {v:.10g}  (bounds {lo:g}–{hi:g}, {100 * share:.1f}% of the range from "
                         f"the nearer)" + ("  ON A BOUND" if flag else ""))
        if hit:
            msg = f"{step}: a fitted value is on a bound; needs a decision"
            text = "\n".join([msg, ""] + lines + ["", f"Every evaluation ({fit_dir}/evaluations.csv):"]
                             + evaluations_table(fit_dir, template)) + "\n"
            with open(ab(self.p("report.txt")), "w", encoding="utf-8") as f:
                f.write(text)
            print(text)
            raise Stop(msg, 3)
        rounded = {n: round_value(v, step) for n, v in best.items()}
        with open(ab(params), encoding="utf-8") as f:
            text = f.read()
        merged = merged_values(parse_params(text), rounded)
        note = (f"{', '.join(f'{b} = {v}' for b, v in merged.items())}: fitted by scripts/earth_chain.py's {step} "
                f"step ({cfg_path}, best eval-{index:03d}, cost {cost:.3f}), rounded to {ROUNDING[step]}; "
                f"{time.strftime('%Y-%m-%d %H:%M')}")
        with open(ab(after), "w", encoding="utf-8") as f:
            f.write(replace_params(text, merged, note))
        self.notes.append(f"{after}: {note}")
        print("\n".join(lines) + f"\nwrote {after}", flush=True)

    def members_step(self):
        a = self.a
        params, restart = self.latest_params("members"), self.latest_restart("members")
        self.say(f"members: params {params}; settling from {restart or 'a cold start'}")
        r = self.settle("members-spin", params, restart, a.climate_frequency, score=False)
        self.trio("member-a", params, r, a.climate_frequency)
        for year, member in (("members-y3", "member-b"), ("members-y4", "member-c")):
            saved = self.p(f"{year}.fmsrst")
            self.run_one(year, self.options(a.climate_frequency, params)
                         + ["--restart", r, "--years", "1", "--save-restart", saved], self.p(year))
            r = saved
            self.trio(member, params, r, a.climate_frequency)

    def fine_step(self):
        a = self.a
        params = self.latest_params("fine")
        self.say(f"fine: params {params}; {cells_of(a.fine_frequency)} cells from a cold start")
        r = self.settle("fine-spin", params, None, a.fine_frequency, score=True)
        self.trio("fine", params, r, a.fine_frequency)

    def coupled_step(self):
        a = self.a
        params = self.latest_params("coupled")
        c, f = cells_of(a.climate_frequency), cells_of(a.fine_frequency)
        self.say(f"coupled: params {params}; the twelve-year preset, no prescribed sea")
        pair = [(f"coupled-{c}", []), (f"coupled-{c}-2xco2", ["--co2", str(CO2_DOUBLED)])]
        jobs = [(lab, self.launch(lab, self.options(a.climate_frequency, params, None, a.threads + 2) + extra,
                                  self.p(lab)),
                 self.p(lab)) for lab, extra in pair]
        self.wait(jobs)
        for lab, _ in pair:
            self.scorecard(self.p(lab))
        lab = f"coupled-{f}"
        self.run_one(lab, self.options(a.fine_frequency, params, None) + ["--monthly-cells"], self.p(lab))
        self.scorecard(self.p(lab))

    def finished(self, name):
        return os.path.exists(ab(self.p(name, "scorecard.csv")))

    def report(self, last_params):
        a = self.a
        c, f = cells_of(a.climate_frequency), cells_of(a.fine_frequency)
        members = [self.p(m) for m in ("member-a", "member-b", "member-c") if self.finished(m)]
        coupled = [self.p(n) for n in (f"coupled-{c}", f"coupled-{c}-2xco2", f"coupled-{f}") if self.finished(n)]
        fine = self.p("fine") if self.finished("fine") else None
        notes = list(self.notes)
        for s in TEMPLATES:
            after = self.p(f"after-{s}.params")
            if os.path.exists(ab(after)) and not any(n.startswith(after) for n in notes):
                with open(ab(after), encoding="utf-8") as fh:
                    note = [l[2:].strip() for l in fh if l.startswith("# ") and "earth_chain.py" in l]
                notes += [f"{after}: {note[-1]}"] if note else []
        text = build_report(last_params, self.baselines, members, fine, coupled, f, notes)
        with open(ab(self.p("report.txt")), "w", encoding="utf-8") as fh:
            fh.write(text)
        print(text)

    def run(self, steps):
        a = self.a
        for f in ([self.params0] + ([self.restart0] if self.restart0 else []) + list(TEMPLATES.values())
                  + self.baselines):
            if not os.path.exists(ab(f)):
                raise Stop(f"{f}: not found", 2)
        if not self.dry:
            for f in (self.binary, PYTHON, HEIGHTMAP, SEA):
                if not os.path.exists(ab(f)):
                    raise Stop(f"{f}: not found", 2)
        held = [p for s in steps for p in self.step_outputs(s) if os.path.exists(ab(p))]
        if held:
            later = [s for s in STEPS if STEPS.index(s) > STEPS.index(steps[0])]
            raise Stop(f"{self.out} already holds results of the steps asked for ({', '.join(steps)}):\n  "
                       + "\n  ".join(held) + "\nmove them away, choose another --out"
                       + (f", or pass --from with a later step ({', '.join(later)}) to resume after them"
                          if later else ""), 2)
        if self.dry:
            print(f"dry run: {', '.join(steps)} into {self.out}; nothing is run or written\n")
        try:
            for s in steps:
                if s in TEMPLATES:
                    self.fit_step(s)
                elif s == "members":
                    self.members_step()
                elif s == "fine":
                    self.fine_step()
                else:
                    self.coupled_step()
        except KeyboardInterrupt:
            for proc in self.children:
                proc.terminate()
            raise Stop("interrupted; the folders written so far are kept", 130)
        last = self.latest_params(STEPS[-1])
        if self.dry:
            print(f"\nthen write {self.p('report.txt')} over the finished runs in {self.out}"
                  + (f" and {', '.join(self.baselines)}" if self.baselines else "") + f" (params {last}), and print it")
            return
        self.report(last)


def steps_to_run(steps_arg, from_arg):
    steps = list(STEPS)
    if steps_arg:
        asked = [s.strip() for s in steps_arg.split(",") if s.strip()]
        bad = [s for s in asked if s not in STEPS]
        if bad:
            raise Stop(f"--steps: unknown {bad}; the steps are {','.join(STEPS)}", 2)
        steps = [s for s in STEPS if s in asked]
    if from_arg:
        if from_arg not in STEPS:
            raise Stop(f"--from: unknown {from_arg}; the steps are {','.join(STEPS)}", 2)
        steps = [s for s in steps if STEPS.index(s) >= STEPS.index(from_arg)]
    if not steps:
        raise Stop("no step left to run (--steps and --from)", 2)
    return steps


# ---------------------------------------------------------------- self-test

def self_test():
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import tune_earth                                    # noqa: E402  (its Problem checks a config)
    checks = {}
    tmp = tempfile.mkdtemp(prefix="earth_chain_self_test_")
    try:
        # params files
        text = ("# header one\n#\n# header three\n\nmoisture.stratosphere_factor = 0.946\n"
                "moisture.condensation_humidity = 0.73,0.9,0.92\n# a comment between\n"
                "moisture.clouds.critical_humidity = 0.6074,0.4946\nmoisture.clouds.albedo = 0.4936,0.2978\n"
                "moisture.clouds.convective = 0.1212\nland.albedo = 0.2366\nradiation.rayleigh = 0.08028\n"
                "radiation.water_absorption = 0.1125\nradiation.co2_wing = 17.5098\n")
        cand = parse_params(text)
        checks["params parsed: 9 lines, in order, values kept"] = (
            len(cand) == 9 and list(cand)[0] == "moisture.stratosphere_factor"
            and cand["moisture.condensation_humidity"] == "0.73,0.9,0.92")
        new = replace_params(text, {"moisture.condensation_humidity": "0.64,0.76,0.92"}, "from the fit")
        nl = new.splitlines()
        checks["replace: header kept, note after it, one line changed, the rest as it was"] = (
            nl[:4] == ["# header one", "#", "# header three", "# from the fit"] and nl[4] == ""
            and "moisture.condensation_humidity = 0.64,0.76,0.92" in nl
            and "# a comment between" in nl and len(nl) == len(text.splitlines()) + 1
            and parse_params(new) == {**cand, "moisture.condensation_humidity": "0.64,0.76,0.92"})
        checks["merged values fill array siblings from the candidate"] = merged_values(
            cand, {"moisture.clouds.albedo[1]": "0.31", "land.albedo": "0.24"}) == {
            "moisture.clouds.albedo": "0.4936,0.31", "land.albedo": "0.24"}

        # fit configs from the templates
        names_ok, bases_seen = True, {}
        for step in TEMPLATES:
            tpl = load_template(step)
            cfg = build_fit_config(tpl, cand, "target/release/fms-climate",
                                   ["--restart", "x.fmsrst", "--years", "1"], "out/settle", "out/fit", 3, 5)
            need = ["binary", "python", "scorecard", "reference_run", "run_options", "fixed", "parameters",
                    "targets", "monitor", "out_dir", "parallel", "threads", "budget", "timeout_seconds",
                    "prior_weight", "jacobian_step", "rebuild_every", "stop_below", "min_improvement",
                    "damping", "max_step", "fail_limit", "command_prefix"]
            fixed = {tune_earth.parse_assignment(l)[0] for l in cfg["fixed"]}
            bases = set(fitted_bases(tpl))
            bases_seen[step] = bases
            pr = tune_earth.Problem({k: v for k, v in cfg.items() if not k.startswith("_")})
            merged = tune_earth.assignments(pr, pr.naturals(pr.x0), cand)   # cand stands in for the defaults
            names_ok &= (all(k in cfg for k in need) and not (fixed & bases)
                         and fixed | bases == set(cand) and all("start" in p for p in cfg["parameters"])
                         and not any(o in cfg["run_options"] for o in ("--params", "--out-dir", "--threads", "--set"))
                         and all(merged[b] == cand[b] for b in bases))
        # The templates in reference/earth/tune are the source: they are not compared with the scratch
        # configs they were first taken from (output/, not in git), which they have since left behind.
        checks["both configs complete, accepted by tune_earth.Problem, fixed and fitted apart, starts = "
               "the candidate's"] = names_ok
        checks["fitted names are the brief's"] = (
            bases_seen["thresholds"] == {"moisture.condensation_humidity"}
            and bases_seen["closures"] == {"moisture.clouds.critical_humidity", "moisture.clouds.albedo",
                                           "moisture.clouds.convective", "land.albedo", "radiation.rayleigh",
                                           "radiation.water_absorption"})
        bad_start = dict(cand, **{"land.albedo": "0.5"})
        try:
            build_fit_config(load_template("closures"), bad_start, "b", [], "r", "o", 1, 1)
            checks["a start outside the bounds is refused"] = False
        except Stop:
            checks["a start outside the bounds is refused"] = True

        # the bound rule and the roundings
        checks["bound rule: on, just inside, at 2% exactly"] = (
            on_bound(0.45, 0.45, 0.95) and on_bound(0.95, 0.45, 0.95)
            and on_bound(0.46, 0.45, 0.95) and on_bound(0.94, 0.45, 0.95)         # 2% of 0.5 = 0.01
            and not on_bound(0.4601, 0.45, 0.95) and not on_bound(0.9399, 0.45, 0.95)
            and not on_bound(0.7, 0.45, 0.95))
        checks["roundings: 2 decimals, 4 significant figures"] = (
            [round_value(v, "thresholds") for v in (0.6378924208, 0.759731266, 0.9182874049, 0.899)]
            == ["0.64", "0.76", "0.92", "0.9"]
            and [round_value(v, "closures") for v in (0.60737, 0.080284, 0.11249, 0.121249, 17.50981)]
            == ["0.6074", "0.08028", "0.1125", "0.1212", "17.51"])

        # best.params and evaluations.csv as tune_earth writes them
        fd = os.path.join(tmp, "fit")
        os.makedirs(fd)
        with open(os.path.join(fd, "best.params"), "w") as f:
            f.write("# Fitted by scripts/tune_earth.py (x.json), eval-004 (step), 2026-11-23 20:48; 19 evaluations\n"
                    "# cost 31.477 = targets 31.446 + prior 0.031 (start 84.476)\n#\n# parameters: value (start, bounds)\n"
                    "#   moisture.condensation_humidity[0] = 0.6378924208 (start 0.73, bounds 0.45–0.95)\n"
                    "#   moisture.condensation_humidity[1] = 0.759731266 (start 0.9, bounds 0.6–0.98)\n"
                    "#   moisture.condensation_humidity[2] = 0.99 (start 0.92, bounds 0.8–0.99)  AT UPPER BOUND\n#\n"
                    "moisture.condensation_humidity = 0.6378924208,0.759731266,0.99\n")
        index, cost, best = read_best(fd)
        checks["best.params read: eval, cost, three values"] = (
            index == 4 and abs(cost - 31.477) < 1e-9 and best == {"moisture.condensation_humidity[0]": 0.6378924208,
                                                                 "moisture.condensation_humidity[1]": 0.759731266,
                                                                 "moisture.condensation_humidity[2]": 0.99})
        tpl = load_template("thresholds")
        hdr = (["index", "kind", "status"] + [p["name"] for p in tpl["parameters"]]
               + [target_label(t) for t in tpl["targets"]] + ["cost"])
        with open(os.path.join(fd, "evaluations.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(hdr)
            w.writerow([0, "start", "ok", 0.73, 0.9, 0.92, 0.3, 1.0, 2.3, 5.0, 8.1, 84.476])
        table = evaluations_table(fd, tpl)
        checks["evaluations table: legend and one row"] = (
            any(l.startswith("  T1 layer 2 global specific humidity") for l in table)
            and table[-1].split()[:3] == ["0", "start", "ok"] and table[-1].split()[-1] == "84.476")

        # forcing and feedback
        def gm(path, asr, olr, extra=""):
            os.makedirs(os.path.join(path, "climate"), exist_ok=True)
            with open(os.path.join(path, "climate", "global_means.csv"), "w") as f:
                f.write(f"field,units,global,land,sea\nrad.absorbed_shortwave,W m-2,{asr},1,2\n"
                        f"rad.outgoing_longwave,W m-2,{olr},1,2\natm.empty,x,,1,2\n{extra}")
            return read_global_means(os.path.join(path, "climate", "global_means.csv"))
        c0 = gm(os.path.join(tmp, "m"), 241.5, 241.1)
        c2 = gm(os.path.join(tmp, "m", "x2"), 241.0, 236.7)
        c4 = gm(os.path.join(tmp, "m", "p4"), 242.0, 251.0)
        f2, fb = forcing_feedback(c0, c2, c4)
        checks["forcing and feedback from global_means.csv"] = (
            abs(f2 - 3.9) < 1e-9 and abs(fb - (-(242.0 - 251.0 - 0.4) / 4)) < 1e-9 and "atm.empty" not in c0)

        # mean and standard error
        m, se = mean_se([3.96, 3.70, 3.81])
        checks["mean and standard error"] = (
            abs(m - 3.8233333) < 1e-6 and abs(se - math.sqrt(((0.1366667 ** 2) + (0.1233333 ** 2) + (0.0133333 ** 2))
                                                              / 2 / 3)) < 1e-6
            and math.isnan(mean_se([1.0])[1]))

        # band means from a tiny reference table
        rp = os.path.join(tmp, "ncep.csv")
        with open(rp, "w") as f:
            f.write("month,latitude_deg,area_share,layer,temperature_k,wind_east_m_s,wind_north_m_s,"
                    "specific_humidity_g_kg,relative_humidity,temperature_mass_mean_k\n")
            for month, dt in ((1, -1.0), (2, 1.0)):
                for lat, share, t in ((-75.0, 0.1, 230.0), (-45.0, 0.3, 220.0), (0.0, 0.4, 210.0),
                                      (45.0, 0.3, 220.0), (90.0, 0.05, 240.0)):
                    f.write(f"{month},{lat},{share},1,0,0,0,{t / 100},0,{t + dt}\n")
                    f.write(f"{month},{lat},{share},2,0,0,0,9,0,999\n")
        cp = os.path.join(tmp, "circ.csv")
        with open(cp, "w") as f:
            f.write("measure,value\nsigma_interface_1,0.25\nsigma_interface_2,0.4\nhadley_sigma,0.4\n")
        ref = NcepLayers(rp, cp)
        checks["band means: annual, area-weighted, 90 in the last band, layers apart"] = (
            abs(ref.band_mean("temperature_mass_mean_k", 1, -90, -60) - 230.0) < 1e-9
            and abs(ref.band_mean("temperature_mass_mean_k", 1, -60, 30) - (0.3 * 220 + 0.4 * 210) / 0.7) < 1e-9
            and abs(ref.band_mean("temperature_mass_mean_k", 1, 60, 90) - 240.0) < 1e-9
            and abs(ref.band_mean("specific_humidity_g_kg", 1, 30, 60) - 2.2) < 1e-9
            and abs(ref.band_mean("temperature_mass_mean_k", 2, -90, 90) - 999) < 1e-9
            and abs(float(ref.at("temperature_mass_mean_k", 1, np.array([-60.0]))[0]) - 225.0) < 1e-9
            and ref.sigma == (0.25, 0.4) and same_layers((0.25, 0.4), ref.sigma)
            and not same_layers((0.25, 0.5), ref.sigma) and not same_layers(None, ref.sigma))
        checks["layer set read from line 1 of summary.txt"] = run_interfaces_text(
            "fms-climate run: 2562 cells, 6 layers (interfaces σ = [0.25, 0.4, 0.55, 0.7, 0.85]), dt\nx\n") == (
            0.25, 0.4, 0.55, 0.7, 0.85)

        # the whole chain, dry
        pf = os.path.join(tmp, "candidate.params")
        with open(pf, "w") as f:
            f.write(text)
        out = os.path.join(tmp, "chain")
        cmds, printed = dry_chain(["run", "--params", pf, "--out", out, "--dry-run"])
        labels = [l for l, _ in cmds]
        expect = (["settle-thresholds", "scorecard settle-thresholds", "fit-thresholds",
                   "settle-closures", "scorecard settle-closures", "fit-closures", "members-spin"]
                  + (["warmer sea"] if not os.path.exists(ab(SEA_PLUS4)) else [])
                  + ["member-a", "member-a/x2", "member-a/p4", "scorecard member-a",
                     "members-y3", "member-b", "member-b/x2", "member-b/p4", "scorecard member-b",
                     "members-y4", "member-c", "member-c/x2", "member-c/p4", "scorecard member-c",
                     "fine-spin", "scorecard fine-spin", "fine", "fine/x2", "fine/p4", "scorecard fine",
                     "coupled-2562", "coupled-2562-2xco2", "scorecard coupled-2562", "scorecard coupled-2562-2xco2",
                     "coupled-10242", "scorecard coupled-10242"])
        c = dict(cmds)
        o = lambda lab, flag: c[lab][c[lab].index(flag) + 1] if flag in c[lab] else None
        sp = lambda n: os.path.join(shown(out), n)
        checks["dry run: every command, in order"] = labels == expect
        checks["dry run: the first settle is cold, 3 years, saving its restart"] = (
            "--restart" not in c["settle-thresholds"] and o("settle-thresholds", "--years") == "3"
            and o("settle-thresholds", "--save-restart") == sp("settle-thresholds.fmsrst")
            and o("settle-thresholds", "--params") == shown(pf))
        checks["dry run: the fits run tune_earth on their configs"] = (
            c["fit-thresholds"][2:] == [TUNE, sp("fit-thresholds.json")]
            and c["fit-closures"][2:] == [TUNE, sp("fit-closures.json")])
        checks["dry run: closures settle 2 years from the first settled restart with after-thresholds"] = (
            o("settle-closures", "--restart") == sp("settle-thresholds.fmsrst") and o("settle-closures", "--years") == "2"
            and o("settle-closures", "--params") == sp("after-thresholds.params"))
        checks["dry run: members with after-closures from the latest restart; trio years, CO2, seas"] = (
            o("members-spin", "--params") == sp("after-closures.params")
            and o("members-spin", "--restart") == sp("settle-closures.fmsrst")
            and o("member-a", "--restart") == sp("members-spin.fmsrst") and o("member-a", "--years") == "1"
            and o("member-a/x2", "--years") == "1.25" and o("member-a/x2", "--co2") == "840"
            and o("member-a/x2", "--prescribed-sea") == SEA and o("member-a/p4", "--prescribed-sea") == SEA_PLUS4
            and o("member-a/p4", "--years") == "1.25" and "--co2" not in c["member-a/p4"]
            and o("member-a/x2", "--out-dir") == sp("member-a") + "/x2"
            and o("members-y3", "--restart") == sp("members-spin.fmsrst")
            and o("member-b", "--restart") == sp("members-y3.fmsrst")
            and o("members-y4", "--restart") == sp("members-y3.fmsrst")
            and o("member-c", "--restart") == sp("members-y4.fmsrst"))
        checks["dry run: fine runs at --climate-frequency 32, cold 3 years, then its trio"] = (
            all(o(l, "--climate-frequency") == "32" for l in ("fine-spin", "fine", "fine/x2", "fine/p4", "coupled-10242"))
            and "--restart" not in c["fine-spin"] and o("fine-spin", "--years") == "3"
            and o("fine", "--restart") == sp("fine-spin.fmsrst")
            and all(o(l, "--climate-frequency") == "16" for l in ("member-a", "settle-closures", "coupled-2562")))
        checks["dry run: coupled runs lack --prescribed-sea and --years; the pair and --monthly-cells"] = (
            all("--prescribed-sea" not in c[l] and "--years" not in c[l] and "--restart" not in c[l]
                for l in ("coupled-2562", "coupled-2562-2xco2", "coupled-10242"))
            and o("coupled-2562-2xco2", "--co2") == "840" and "--co2" not in c["coupled-2562"]
            and "--monthly-cells" in c["coupled-10242"] and "--monthly-cells" not in c["coupled-2562"]
            and all(o(l, "--params") == sp("after-closures.params") for l in ("coupled-2562", "fine-spin")))
        checks["dry run: every model run has the common options"] = all(
            cmd[1] == "run" and o(l, "--terrain-frequency") == "160" and o(l, "--heightmap") == HEIGHTMAP
            and o(l, "--levels") == "0.125,0.25,0.4,0.6,0.85" and cmd[-2] == "--out-dir"
            for l, cmd in cmds if cmd[0].endswith("fms-climate"))
        alone = ["settle-thresholds", "settle-closures", "members-spin", "members-y3", "members-y4", "fine-spin",
                 "coupled-10242"]
        trios = [f"{m}{s}" for m in ("member-a", "member-b", "member-c", "fine") for s in ("", "/x2", "/p4")]
        runs = [l for l, cmd in cmds if cmd[0].endswith("fms-climate")]
        checks["dry run: threads: none alone, 5 in the trios, 7 in the coupled pair"] = (
            sorted(runs) == sorted(alone + trios + ["coupled-2562", "coupled-2562-2xco2"])
            and all("--threads" not in c[l] for l in alone) and all(o(l, "--threads") == "5" for l in trios)
            and o("coupled-2562", "--threads") == "7" and o("coupled-2562-2xco2", "--threads") == "7")
        checks["dry run: nothing written"] = not os.path.exists(out)

        cmds2, _ = dry_chain(["run", "--params", pf, "--out", out, "--dry-run", "--restart", pf,
                              "--steps", "members,coupled", "--threads", "6", "--solo-threads", "10",
                              "--fine-frequency", "24"])
        c2 = dict(cmds2)
        checks["dry run with --restart, --steps and threads: 2 years from it, the steps asked, --params kept, "
               "--solo-threads alone, --threads in trios, + 2 in the pair"] = (
            [l for l, _ in cmds2][0] == "members-spin" and c2["members-spin"][c2["members-spin"].index("--restart") + 1] == shown(pf)
            and c2["members-spin"][c2["members-spin"].index("--years") + 1] == "2"
            and c2["members-spin"][c2["members-spin"].index("--params") + 1] == shown(pf)
            and "coupled-5762" in c2 and "fine-spin" not in c2 and "settle-thresholds" not in c2
            and c2["coupled-5762"][c2["coupled-5762"].index("--threads") + 1] == "10"
            and c2["coupled-2562"][c2["coupled-2562"].index("--threads") + 1] == "8"
            and c2["member-a/x2"][c2["member-a/x2"].index("--threads") + 1] == "6"
            and c2["members-spin"][c2["members-spin"].index("--threads") + 1] == "10")
        # refusal and --from
        os.makedirs(os.path.join(out, "settle-thresholds"))
        with open(os.path.join(out, "after-thresholds.params"), "w") as f:
            f.write(new)
        try:
            dry_chain(["run", "--params", pf, "--out", out, "--dry-run"])
            refused = False
        except Stop as e:
            refused = e.status == 2 and "settle-thresholds" in str(e)
        cmds3, _ = dry_chain(["run", "--params", pf, "--out", out, "--dry-run", "--from", "closures"])
        c3 = dict(cmds3)
        checks["results present are refused; --from resumes after them with their params"] = (
            refused and [l for l, _ in cmds3][0] == "settle-closures"
            and c3["settle-closures"][c3["settle-closures"].index("--params") + 1] == sp("after-thresholds.params")
            and "--restart" not in c3["settle-closures"])      # no settled restart there: a cold start
        try:
            steps_to_run("members,bogus", None)
            checks["unknown steps refused"] = False
        except Stop:
            checks["unknown steps refused"] = True
        checks["steps put in order, --from applied"] = (
            steps_to_run("coupled,members", None) == ["members", "coupled"]
            and steps_to_run(None, "fine") == ["fine", "coupled"])
        print(f"dry run of the whole chain on a fake params file: {len(cmds)} commands, "
              f"{len(printed.splitlines())} lines printed")
    finally:
        shutil.rmtree(tmp)
    for k, ok in checks.items():
        print(f"  {'ok  ' if ok else 'FAIL'} {k}")
    return 0 if all(checks.values()) else 1


def run_interfaces_text(text):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as f:
        f.write(text)
    try:
        return run_interfaces(f.name)
    finally:
        os.remove(f.name)


def dry_chain(argv):
    """The commands a dry run plans, and what it prints."""
    a = parser().parse_args(argv)
    ch = Chain(a)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ch.run(steps_to_run(a.steps, a.from_step))
    return ch.planned, buf.getvalue()


# ---------------------------------------------------------------- main

def parser():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--self-test", action="store_true")
    sub = ap.add_subparsers(dest="command")
    r = sub.add_parser("run", help="refit the closures and check the result")
    r.add_argument("--params", required=True, help="the candidate params file")
    r.add_argument("--out", required=True, help="where everything goes")
    r.add_argument("--binary", default="target/release/fms-climate")
    r.add_argument("--levels", default="0.125,0.25,0.4,0.6,0.85")
    r.add_argument("--restart", help="a settled restart at --climate-frequency to settle from")
    r.add_argument("--steps", help=f"comma-separated subset of {','.join(STEPS)}")
    r.add_argument("--from", dest="from_step", help="start at this step")
    r.add_argument("--threads", type=int, default=5, help="each run launched side by side")
    r.add_argument("--solo-threads", type=int, help="each run launched alone (default: none given)")
    r.add_argument("--parallel", type=int, default=3)
    r.add_argument("--climate-frequency", type=int, default=16)
    r.add_argument("--fine-frequency", type=int, default=32)
    r.add_argument("--baseline", action="append", help="a finished run to show beside the new ones")
    r.add_argument("--dry-run", action="store_true")
    p = sub.add_parser("report", help="the report over finished run folders")
    p.add_argument("--out", required=True, help="the report file")
    p.add_argument("--baseline", action="append", default=[])
    p.add_argument("--members", nargs="+", action="extend", default=[])
    p.add_argument("--fine")
    p.add_argument("--coupled", nargs="+", action="extend", default=[])
    p.add_argument("--params", help="the params file the runs used, to name in the report")
    return ap


def main():
    ap = parser()
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    try:
        if a.command == "run":
            Chain(a).run(steps_to_run(a.steps, a.from_step))
        elif a.command == "report":
            runs = [shown(x) for x in a.baseline + a.members + a.coupled + ([a.fine] if a.fine else [])]
            if not runs:
                raise Stop("report: give at least one run folder", 2)
            text = build_report(shown(a.params) if a.params else None, [shown(x) for x in a.baseline],
                                [shown(x) for x in a.members], shown(a.fine) if a.fine else None,
                                [shown(x) for x in a.coupled])
            with open(a.out, "w", encoding="utf-8") as f:
                f.write(text)
            print(text)
        else:
            ap.error("give run, report or --self-test")
    except Stop as e:
        print(f"earth_chain: {e}", file=sys.stderr)
        sys.exit(e.status)


if __name__ == "__main__":
    main()
