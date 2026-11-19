#!/usr/bin/env python3
"""Does a changed model differ from the unchanged one by more than its own noise?

From the repository root (plain Python 3, no packages needed):

    python3 scripts/compare_runs.py TRIAL_DIR [TRIAL_DIR…] --against MEMBER_DIR MEMBER_DIR [MEMBER_DIR…] [--all] [--top N]
    python3 scripts/compare_runs.py --self-test

Each DIR is the climate/ folder that `fms-climate run` writes (the run folder
holding it is accepted too). The MEMBERS are an ensemble of the unchanged
model: runs that differ only by a negligible perturbation, so their spread is
the model's internal year-to-year noise. The TRIAL is the model with some
change; several trial dirs are members of one changed model, and the trial is
their mean. scripts/yardstick.sh makes the runs and calls this script.

What is compared
  Scalars: every row of circulation.csv; global annual means of the fields of
  monthly_zonal.csv ("global <field>"); hemispheric annual means of ice cover
  and the largest and smallest monthly value ("ice_cover north", …); the
  largest, smallest and equatorial total ocean heat transport. (The annual
  means of rain_belt.csv are left out: circulation.csv already has them as
  tropical_rain_mm_day, subtropical_rain_mm_day and rain_belt_mean_deg.)
  Patterns: every field over the bands of zonal_mean.csv (weights cos
  latitude), over the cells of annual_cells.csv (equal weights: the cells have
  nearly equal areas), over the months × bands of monthly_zonal.csv (weights
  area_share: the seasonal cycle), and over the latitudes of
  ocean_heat_transport.csv and overturning.csv (weights cos latitude).
  Only what the trial and all members share is compared: a column absent in a
  run, a scalar missing in a run or a point missing (empty) in a run is left
  out. monthly_zonal.csv holds every year of a run started from rest: only
  the last year is used, like the annual files.

How to read the report
  Scalars. "trial" is the trial's value, "members" the members' mean ± sample
  standard deviation, "range" the members' [min, max], "Δ" trial − mean in
  the quantity's own units, and
      z = Δ / (sd · sqrt(1/n_trials + 1/n_members)),
  the difference in units of the noise expected of it. Latitudes of features
  (jets, westerlies) can jump between two features, so their z is coarse.
  Counts and months. A scalar that takes only whole values in every run
  (cell and jet counts, month numbers), or that is "banded" (the members
  take at most two distinct values and some coincide, like a latitude that
  sits on a grid band), has no useful z. It is listed apart as the trial's
  value against the members' values, marked * when the trial takes a value
  no member has, and is not counted among the scalars compared.
  Patterns. d_trial is the weighted RMS over points of (trial mean field −
  members' mean field). For each member, the RMS of (member − mean of the
  other members) is how far one run of the unchanged model sits from the
  rest; "noise" is the mean of these (scaled, for several trial runs, to what
  is expected of a mean of that many), "max/noise" how far the furthest
  member sits, and ratio = d_trial / noise. "largest Δ" is the largest
  point difference between the trial mean and the members' mean, "at" where.
  Baseline. With four members or more, each member in turn is compared, as a
  single trial, with the others by the same rules: the number of quantities
  that stand out then is what noise alone gives, and the summary line sets
  the trial's numbers beside that range.

Conventions (not statistics: with five members the test is coarse)
  A scalar stands out when |z| > Z_LIMIT and the trial lies outside the
  members' range. A pattern stands out when ratio > RATIO_LIMIT and d_trial
  exceeds the largest member's own distance (noise_max, scaled like the
  noise for several trial runs).

Exit status: 0 always for a report; 1 for missing files or runs on different
grids; 2 for usage errors.
"""
import argparse
import csv
import io
import math
import os
import random
import re
import statistics
import sys
import tempfile
from dataclasses import dataclass

# Conventions, not statistics: with a handful of members the test is coarse.
Z_LIMIT = 3.0  # a scalar stands out when |z| exceeds this…
# …and the trial lies outside the members' [min, max].
RATIO_LIMIT = 2.0  # a pattern stands out when d_trial / noise exceeds this…
# …and d_trial exceeds the largest member's own distance from the others.
BANDED_VALUES = 2  # a scalar whose members take at most this many distinct values is banded
BASELINE_MEMBERS = 4  # the fewest members for the members-among-themselves baseline
DEFAULT_TOP = 40

FILES = (
    "circulation.csv",
    "zonal_mean.csv",
    "annual_cells.csv",
    "monthly_zonal.csv",
    "ocean_heat_transport.csv",
    "overturning.csv",
)
CELL_COORDINATES = ("latitude_deg", "longitude_deg", "land_fraction", "surface_height_m")
MONTHLY_COORDINATES = ("year", "month", "latitude_deg", "area_share")

HEADLINE_SCALARS = (
    "global rad.surface_temperature",
    "global atm.precipitation",
    "global rad.outgoing_longwave",
    "global rad.absorbed_shortwave",
    "global atm.cloud_cover",
    "ice_cover north",
    "ice_cover south",
    "hadley_strength_kg_s_north",
    "hadley_strength_kg_s_south",
    "hadley_edge_deg_north",
    "hadley_edge_deg_south",
    "jet_speed_m_s_north",
    "jet_speed_m_s_south",
    "jet_latitude_deg_north",
    "jet_latitude_deg_south",
    "equator_pole_contrast_k",
    "rain_belt_mean_deg",
    "rain_belt_swing_deg",
    "ocean_heat_transport total_pw max",
    "ocean_heat_transport total_pw min",
)
HEADLINE_PATTERNS = (
    "annual_cells rad.surface_temperature",
    "annual_cells atm.precipitation",
    "annual_cells atm.cloud_cover",
    "zonal_mean wind_upper_m_s",
    "zonal_mean wind_lower_m_s",
)


class RunError(Exception):
    """A missing file, a malformed file or runs on different grids."""


# ---------------------------------------------------------------- reading


@dataclass
class Pattern:
    """A field over points: values (None where missing), weights, labels."""

    values: list
    weights: list
    labels: list


@dataclass
class Run:
    path: str
    scalars: dict  # name -> float or None
    patterns: dict  # name -> Pattern
    grid: dict  # file -> list of coordinate tuples, to check runs match


def number(text):
    """A finite float, or None for an empty or unreadable value."""
    try:
        x = float(text)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def read_table(path):
    """The header and the rows (dicts of floats or None) of a CSV file."""
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        header = [name.strip() for name in next(reader, [])]
        rows = []
        for raw in reader:
            if not any(cell.strip() for cell in raw):
                continue
            values = [number(cell) for cell in raw]
            values += [None] * (len(header) - len(values))
            rows.append(dict(zip(header, values)))
    if not header:
        raise RunError(f"{path} is empty")
    return header, rows


def final_year(rows):
    """The rows of the last year: a run from rest writes every year it ran."""
    years = [row.get("year") for row in rows if row.get("year") is not None]
    if not years:
        return rows
    last = max(years)
    return [row for row in rows if row.get("year") == last]


def coordinate(row, name, path):
    value = row.get(name)
    if value is None:
        raise RunError(f"{path}: a row has no {name}")
    return value


def climate_folder(path):
    """The folder holding the CSV files: DIR itself, or DIR/climate."""
    if not os.path.exists(os.path.join(path, FILES[0])):
        inner = os.path.join(path, "climate")
        if os.path.exists(os.path.join(inner, FILES[0])):
            return inner
    return path


def read_circulation(path):
    scalars = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            name = (row.get("measure") or "").strip()
            if name:
                scalars[name] = number(row.get("value"))
    return scalars


def latitude_patterns(path, prefix):
    """Every field over the rows of a per-latitude file, weights cos latitude."""
    header, rows = read_table(path)
    latitudes = [coordinate(row, "latitude_deg", path) for row in rows]
    weights = [max(0.0, math.cos(math.radians(lat))) for lat in latitudes]
    labels = [f"lat {lat:.2f}" for lat in latitudes]
    patterns = {
        f"{prefix} {name}": Pattern([row[name] for row in rows], weights, labels)
        for name in header
        if name != "latitude_deg"
    }
    return patterns, rows, [(lat,) for lat in latitudes]


def cell_patterns(path):
    """Every field over the cells of annual_cells.csv, equal weights."""
    header, rows = read_table(path)
    places = [
        (coordinate(row, "latitude_deg", path), coordinate(row, "longitude_deg", path))
        for row in rows
    ]
    weights = [1.0] * len(rows)
    labels = [f"lat {lat:.2f} lon {lon:.2f}" for lat, lon in places]
    patterns = {
        f"annual_cells {name}": Pattern([row[name] for row in rows], weights, labels)
        for name in header
        if name not in CELL_COORDINATES
    }
    return patterns, places


def weighted_mean(pairs):
    """Σ w·v / Σ w over (w, v) pairs; None if any v is missing or Σ w is 0."""
    pairs = list(pairs)
    total = math.fsum(w for w, _ in pairs)
    if total <= 0 or any(v is None for _, v in pairs):
        return None
    return math.fsum(w * v for w, v in pairs) / total


def monthly_scalars(header, rows):
    """Global annual means of each field and hemispheric ice cover."""
    months = sorted({row["month"] for row in rows})
    scalars = {}
    for name in header:
        if name in MONTHLY_COORDINATES:
            continue
        values = [row[name] for row in rows]
        if any(v is None for v in values):
            scalars[f"global {name}"] = None
        else:
            total = math.fsum(row["area_share"] * row[name] for row in rows)
            scalars[f"global {name}"] = total / len(months)
    if "ice_cover" in header:
        for hemisphere, inside in (("north", lambda lat: lat > 0), ("south", lambda lat: lat < 0)):
            monthly = [
                weighted_mean(
                    (row["area_share"], row["ice_cover"])
                    for row in rows
                    if row["month"] == month and inside(row["latitude_deg"])
                )
                for month in months
            ]
            whole = None not in monthly and bool(monthly)
            key = f"ice_cover {hemisphere}"
            scalars[key] = math.fsum(monthly) / len(monthly) if whole else None
            scalars[f"{key} monthly max"] = max(monthly) if whole else None
            scalars[f"{key} monthly min"] = min(monthly) if whole else None
    return scalars


def monthly_patterns(path):
    """Every field over months × bands (the seasonal cycle), weights area_share."""
    header, rows = read_table(path)
    rows = final_year(rows)
    places = [
        (coordinate(row, "month", path), coordinate(row, "latitude_deg", path))
        for row in rows
    ]
    for row in rows:
        coordinate(row, "area_share", path)
    weights = [row["area_share"] for row in rows]
    labels = [f"month {int(month)} lat {lat:.2f}" for month, lat in places]
    patterns = {
        f"monthly_zonal {name}": Pattern([row[name] for row in rows], weights, labels)
        for name in header
        if name not in MONTHLY_COORDINATES
    }
    return patterns, monthly_scalars(header, rows), places


def heat_transport_scalars(rows):
    """The largest, smallest and equatorial total ocean heat transport."""
    if not rows or "total_pw" not in rows[0]:
        return {}
    totals = [row["total_pw"] for row in rows]
    whole = None not in totals
    equator = min(rows, key=lambda row: abs(row["latitude_deg"]))
    return {
        "ocean_heat_transport total_pw max": max(totals) if whole else None,
        "ocean_heat_transport total_pw min": min(totals) if whole else None,
        "ocean_heat_transport total_pw at equator": equator["total_pw"],
    }


def read_run(path):
    """Every scalar and pattern of one run's climate/ folder."""
    folder = climate_folder(path)
    missing = [name for name in FILES if not os.path.isfile(os.path.join(folder, name))]
    if missing:
        raise RunError(f"{path}: missing {', '.join(missing)}")
    file = lambda name: os.path.join(folder, name)  # noqa: E731
    scalars = read_circulation(file("circulation.csv"))
    patterns = {}
    grid = {}

    zonal, _, grid["zonal_mean.csv"] = latitude_patterns(file("zonal_mean.csv"), "zonal_mean")
    cells, grid["annual_cells.csv"] = cell_patterns(file("annual_cells.csv"))
    seasonal, monthly, grid["monthly_zonal.csv"] = monthly_patterns(file("monthly_zonal.csv"))
    transport, transport_rows, grid["ocean_heat_transport.csv"] = latitude_patterns(
        file("ocean_heat_transport.csv"), "ocean_heat_transport"
    )
    overturning, _, grid["overturning.csv"] = latitude_patterns(file("overturning.csv"), "overturning")
    for group in (zonal, cells, seasonal, transport, overturning):
        patterns.update(group)

    scalars.update(monthly)
    scalars.update(heat_transport_scalars(transport_rows))
    return Run(folder, scalars, patterns, grid)


def check_grids(runs):
    """Raise RunError unless every run has the same cells, bands and months."""
    first = runs[0]
    for run in runs[1:]:
        for name, places in first.grid.items():
            other = run.grid[name]
            if len(other) != len(places):
                raise RunError(
                    f"different grids: {name} has {len(places)} rows in {first.path} "
                    f"but {len(other)} in {run.path}"
                )
            for a, b in zip(places, other):
                if any(abs(x - y) > 1e-3 for x, y in zip(a, b)):
                    raise RunError(
                        f"different grids: {name} has a point at {a} in {first.path} "
                        f"but {b} in {run.path}"
                    )


# ---------------------------------------------------------------- comparing


@dataclass
class ScalarResult:
    name: str
    trial: float
    mean: float
    sd: float
    low: float
    high: float
    diff: float
    z: float
    stands_out: bool


@dataclass
class CountResult:
    """A count, month or banded scalar: the values themselves, no z."""

    name: str
    trial_values: list
    member_values: list
    stands_out: bool  # the trial takes a value no member has


@dataclass
class PatternResult:
    name: str
    points: int
    d_trial: float
    noise: float  # expected noise for this many trial runs
    noise_max_ratio: float  # noise_max / noise of single members
    ratio: float
    largest: float  # signed trial − members at the largest |difference|
    where: str
    stands_out: bool


def mean(values):
    values = list(values)
    return math.fsum(values) / len(values)


def safe_ratio(numerator, denominator):
    """numerator / denominator, with 0/0 = 0 and x/0 = ±inf."""
    if denominator > 0:
        return numerator / denominator
    if numerator == 0:
        return 0.0
    return math.copysign(math.inf, numerator)


def compare_scalar(name, trial_values, member_values):
    k, n = len(trial_values), len(member_values)
    trial = mean(trial_values)
    centre = mean(member_values)
    sd = statistics.stdev(member_values)
    diff = trial - centre
    if abs(diff) <= 1e-12 * max(1.0, abs(centre)):
        diff = 0.0
    z = safe_ratio(diff, sd * math.sqrt(1 / k + 1 / n))
    low, high = min(member_values), max(member_values)
    outside = trial < low or trial > high
    stands_out = abs(z) > Z_LIMIT and outside
    return ScalarResult(name, trial, centre, sd, low, high, diff, z, stands_out)


def distinct(values):
    """The distinct values, with values within a millionth taken as one."""
    kept = []
    for v in sorted(values):
        if not kept or abs(v - kept[-1]) > 1e-6 * max(1.0, abs(v)):
            kept.append(v)
    return kept


def is_count(trial_values, member_values):
    """True for whole-valued scalars (counts, months) and banded ones.

    Banded: the members take at most BANDED_VALUES distinct values and some
    coincide, like a latitude that sits on a grid band. Requiring a repeat
    keeps two members with two different continuous values out of this
    class, and it covers every case where the members' sd is 0, so a z is
    never infinite.
    """
    if all(v == round(v) for v in trial_values + member_values):
        return True
    values = distinct(member_values)
    return len(values) <= BANDED_VALUES and len(values) < len(member_values)


def compare_count(name, trial_values, member_values):
    known = distinct(member_values)
    new = any(all(abs(t - m) > 1e-6 * max(1.0, abs(m)) for m in known) for t in trial_values)
    return CountResult(name, trial_values, member_values, new)


def weighted_rms(weights, differences):
    total = math.fsum(weights)
    return math.sqrt(math.fsum(w * d * d for w, d in zip(weights, differences)) / total)


def noise_scale(k, n):
    """What the noise measured member by member becomes for a mean of k trial runs.

    One member against the mean of the n − 1 others has an expected squared
    distance σ²(1 + 1/(n−1)); the mean of k trial runs against the mean of all
    n members has σ²(1/k + 1/n). For a single trial run we compare with the
    member-by-member noise directly, as specified: that accepts a small
    inconsistency (the factor would be sqrt((1 + 1/n)/(1 + 1/(n−1))), 0.98 for
    five members), which only makes the test very slightly harder to pass.
    """
    if k == 1:
        return 1.0
    return math.sqrt((1 / k + 1 / n) / (1 + 1 / (n - 1)))


def compare_pattern(name, trials, members):
    """The RMS difference of the trial from the members against their own noise."""
    runs = trials + members
    points = [
        i
        for i in range(len(members[0].values))
        if all(run.values[i] is not None for run in runs) and members[0].weights[i] is not None
    ]
    weights = [members[0].weights[i] for i in points]
    if not points or math.fsum(weights) <= 0:
        return None
    k, n = len(trials), len(members)
    trial = [mean(run.values[i] for run in trials) for i in points]
    member_values = [[run.values[i] for i in points] for run in members]
    sums = [math.fsum(column) for column in zip(*member_values)]
    centre = [s / n for s in sums]

    differences = [t - c for t, c in zip(trial, centre)]
    d_trial = weighted_rms(weights, differences)
    distances = [
        weighted_rms(weights, [v - (s - v) / (n - 1) for v, s in zip(values, sums)])
        for values in member_values
    ]
    noise = mean(distances)
    noise_max = max(distances)
    scale = noise_scale(k, n)
    expected = noise * scale
    ratio = safe_ratio(d_trial, expected)

    largest_at = max(range(len(points)), key=lambda j: abs(differences[j]))
    stands_out = ratio > RATIO_LIMIT and d_trial > noise_max * scale
    return PatternResult(
        name,
        len(points),
        d_trial,
        expected,
        safe_ratio(noise_max, noise),
        ratio,
        differences[largest_at],
        members[0].labels[points[largest_at]],
        stands_out,
    )


def shared_names(runs, attribute):
    """Names every run has, in the order of the first member."""
    tables = [getattr(run, attribute) for run in runs]
    return [name for name in tables[-1] if all(name in table for table in tables)]


@dataclass
class Comparison:
    scalars: list
    counts: list
    patterns: list
    scalars_left_out: int
    patterns_left_out: int


@dataclass
class Baseline:
    """Each member as a single trial against the others: what noise gives."""

    paths: list
    scalars_out: list  # per member, scalars standing out
    scalars: list  # per member, scalars compared
    patterns_out: list
    patterns: list


def compare(trials, members):
    runs = trials + members
    scalar_results = []
    count_results = []
    all_scalars = {name for run in runs for name in run.scalars}
    for name in shared_names(runs, "scalars"):
        trial_values = [run.scalars[name] for run in trials]
        member_values = [run.scalars[name] for run in members]
        if None in trial_values or None in member_values:
            continue
        if is_count(trial_values, member_values):
            count_results.append(compare_count(name, trial_values, member_values))
        else:
            scalar_results.append(compare_scalar(name, trial_values, member_values))
    left_out = len(all_scalars) - len(scalar_results) - len(count_results)

    pattern_results = []
    all_patterns = {name for run in runs for name in run.patterns}
    for name in shared_names(runs, "patterns"):
        result = compare_pattern(
            name, [run.patterns[name] for run in trials], [run.patterns[name] for run in members]
        )
        if result is not None:
            pattern_results.append(result)
    return Comparison(
        scalar_results,
        count_results,
        pattern_results,
        left_out,
        len(all_patterns) - len(pattern_results),
    )


def baseline(members):
    """Each member against the others by the same rules; None if too few members."""
    if len(members) < BASELINE_MEMBERS:
        return None
    result = Baseline([], [], [], [], [])
    for i, member in enumerate(members):
        others = members[:i] + members[i + 1 :]
        comparison = compare([member], others)
        result.paths.append(member.path)
        result.scalars_out.append(sum(r.stands_out for r in comparison.scalars))
        result.scalars.append(len(comparison.scalars))
        result.patterns_out.append(sum(r.stands_out for r in comparison.patterns))
        result.patterns.append(len(comparison.patterns))
    return result


# ---------------------------------------------------------------- reporting


def fmt(x, digits=5):
    """x to a few significant figures."""
    if x is None:
        return "-"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    if x == 0:
        return "0"
    text = f"{x:.{digits}g}"
    return "0" if text in ("-0", "0") else text


def count(number_of, noun):
    return f"{number_of} {noun}{'' if number_of == 1 else 's'}"


def render_table(header, rows):
    """Aligned columns: the first left-aligned, the rest right-aligned."""
    widths = [max(len(str(cell)) for cell in column) for column in zip(header, *rows)]
    lines = []
    for row in [header] + rows:
        cells = [
            str(cell).ljust(width) if i == 0 else str(cell).rjust(width)
            for i, (cell, width) in enumerate(zip(row, widths))
        ]
        lines.append("  ".join(cells).rstrip())
    return lines


def scalar_rows(results):
    rows = [
        [
            r.name,
            fmt(r.trial),
            f"{fmt(r.mean)} ± {fmt(r.sd, 3)}",
            f"[{fmt(r.low)}, {fmt(r.high)}]",
            fmt(r.diff, 4),
            fmt(r.z, 3),
            "*" if r.stands_out else "",
        ]
        for r in results
    ]
    return render_table(["scalar", "trial", "members", "range", "Δ", "z", ""], rows)


def count_rows(results):
    rows = [
        [
            r.name,
            " ".join(fmt(v) for v in r.trial_values),
            " ".join(fmt(v) for v in r.member_values),
            "*" if r.stands_out else "",
        ]
        for r in results
    ]
    return render_table(["count or month", "trial", "members", ""], rows)


def pattern_rows(results):
    rows = [
        [
            r.name,
            fmt(r.d_trial, 4),
            fmt(r.noise, 4),
            fmt(r.noise_max_ratio, 3),
            fmt(r.ratio, 3),
            fmt(r.largest, 4),
            r.where,
            "*" if r.stands_out else "",
        ]
        for r in results
    ]
    return render_table(
        ["pattern", "d_trial", "noise", "max/noise", "ratio", "largest Δ", "at", ""], rows
    )


def standing_out(results, key, top, write, title, render):
    chosen = sorted((r for r in results if r.stands_out), key=key)
    write(f"{title} ({len(chosen)})")
    if chosen:
        for line in render(chosen[:top]):
            write("  " + line)
        if len(chosen) > top:
            write(f"  … and {len(chosen) - top} more (--top to show them)")
    else:
        write("  none")
    write("")


def headlines(comparison, write):
    write("Headline quantities")
    scalars = {r.name: r for r in comparison.scalars}
    patterns = {r.name: r for r in comparison.patterns}
    present = [scalars[name] for name in HEADLINE_SCALARS if name in scalars]
    for line in scalar_rows(present):
        write("  " + line)
    write("")
    present = [patterns[name] for name in HEADLINE_PATTERNS if name in patterns]
    for line in pattern_rows(present):
        write("  " + line)
    counts = {r.name: r for r in comparison.counts}
    banded = [counts[name] for name in HEADLINE_SCALARS if name in counts]
    if banded:
        write("")
        for line in count_rows(banded):
            write("  " + line)
    absent = [name for name in HEADLINE_SCALARS if name not in scalars and name not in counts]
    absent += [name for name in HEADLINE_PATTERNS if name not in patterns]
    if absent:
        write("  not in every run: " + ", ".join(absent))
    write("")


def counts_and_months(comparison, write):
    title = "Counts and months (whole or banded values: no z; * = a value no member has)"
    write(f"{title} ({len(comparison.counts)})")
    if comparison.counts:
        for line in count_rows(comparison.counts):
            write("  " + line)
    else:
        write("  none")
    write("")


def spread(counts):
    """'1 to 8, mean 4.4' for a list of counts."""
    return f"{min(counts)} to {max(counts)}, mean {mean(counts):.1f}"


def members_among_themselves(base, k, n, write):
    title = "How the members compare with each other"
    if base is None:
        write(f"{title}: skipped, it needs at least {BASELINE_MEMBERS} members ({n} given)")
        write("")
        return
    trial = f"; the trial above is the mean of {k} runs" if k > 1 else ""
    write(f"{title} (each member as a single trial against the other {n - 1}, same rules{trial})")
    rows = [
        [path, f"{so} of {s}", f"{po} of {p}"]
        for path, so, s, po, p in zip(
            base.paths, base.scalars_out, base.scalars, base.patterns_out, base.patterns
        )
    ]
    for line in render_table(["member", "scalars", "patterns"], rows):
        write("  " + line)
    write(f"  scalars standing out: {spread(base.scalars_out)}; patterns: {spread(base.patterns_out)}")
    write("")


def summary(comparison, base):
    """The closing line: what stands out, beside what the members give among themselves."""
    scalars_out = sum(r.stands_out for r in comparison.scalars)
    patterns_out = sum(r.stands_out for r in comparison.patterns)
    counts_out = sum(r.stands_out for r in comparison.counts)
    scalars = f"scalars: {scalars_out} of {len(comparison.scalars)} stand out"
    patterns = f"patterns: {patterns_out} of {len(comparison.patterns)}"
    if base is None:
        patterns += " stand out"
    else:
        scalars += f" (members among themselves: {spread(base.scalars_out)})"
        patterns += f" ({spread(base.patterns_out)})"
    counts = (
        f"counts and months: {counts_out} of {len(comparison.counts)} "
        f"take a value no member has"
    )
    line = f"{scalars}; {patterns}; {counts}."
    if comparison.scalars_left_out or comparison.patterns_left_out:
        line += (
            f" Not in every run, left out: {count(comparison.scalars_left_out, 'scalar')}, "
            f"{count(comparison.patterns_left_out, 'pattern')}."
        )
    return line


def report(
    comparison, trial_paths, member_paths, base=None, show_all=False, top=DEFAULT_TOP, out=sys.stdout
):
    write = lambda line="": print(line, file=out)  # noqa: E731
    k, n = len(trial_paths), len(member_paths)
    write(f"Trial ({k} run{'s' if k > 1 else ''}{', their mean' if k > 1 else ''}):")
    for path in trial_paths:
        write(f"  {path}")
    write(f"Against {n} members:")
    for path in member_paths:
        write(f"  {path}")
    write(
        f"Each quantity's difference from the members' mean is set against the members' own "
        f"spread: a scalar stands out when |z| > {Z_LIMIT:g} and the trial is outside the "
        f"members' range, a pattern when its RMS difference is over {RATIO_LIMIT:g} × the noise "
        f"and beyond the furthest member (conventions, not statistics: {n} members make a coarse test)."
    )
    if k > 1:
        write(f"Pattern noise is scaled by {noise_scale(k, n):.3f} for a mean of {k} trial runs.")
    write("")

    by_z = lambda r: (-abs(r.z), r.name)  # noqa: E731
    by_ratio = lambda r: (-r.ratio, r.name)  # noqa: E731
    standing_out(comparison.scalars, by_z, top, write, "Scalars that stand out", scalar_rows)
    standing_out(comparison.patterns, by_ratio, top, write, "Patterns that stand out", pattern_rows)
    counts_and_months(comparison, write)
    members_among_themselves(base, k, n, write)
    headlines(comparison, write)

    if show_all:
        write(f"All scalars ({len(comparison.scalars)})")
        for line in scalar_rows(comparison.scalars):
            write("  " + line)
        write("")
        write(f"All patterns ({len(comparison.patterns)})")
        for line in pattern_rows(comparison.patterns):
            write("  " + line)
        write("")

    write(summary(comparison, base))


def run_comparison(trial_paths, member_paths, with_baseline=True):
    """The comparison of the trial with the members, and the members' baseline."""
    trials = [read_run(path) for path in trial_paths]
    members = [read_run(path) for path in member_paths]
    check_grids(members + trials)
    return compare(trials, members), baseline(members) if with_baseline else None


# ---------------------------------------------------------------- self-test


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def synthetic_run(folder, rng, offset, bands=6, cells=24, extra_column=False, blank=False, spin_up=False, band=16.875):
    """A tiny run: smooth fields plus noise of known size, shifted by offset × noise.

    With spin_up, monthly_zonal.csv starts with an absurd earlier year, as a
    run from rest writes every year: only the last may be compared. Two
    scalars test the counts: cells_north (whole, 3, or 2 when shifted) and
    hadley_latitude_deg_north (banded: band, one of two grid latitudes)."""
    os.makedirs(folder)
    draw = lambda base, size: base + size * (offset + rng.gauss(0, 1))  # noqa: E731
    centres = [-90 + 180 * (i + 0.5) / bands for i in range(bands)]
    edges = [-90 + 180 * i / bands for i in range(bands + 1)]
    path = lambda name: os.path.join(folder, name)  # noqa: E731

    circulation = [
        ("hadley_strength_kg_s_south", -5e10, 3e9),
        ("hadley_strength_kg_s_north", 5e10, 3e9),
        ("hadley_edge_deg_south", -25, 0.5),
        ("hadley_edge_deg_north", 25, 0.5),
        ("jet_speed_m_s_south", 30, 1),
        ("jet_speed_m_s_north", 25, 1),
        ("jet_latitude_deg_south", -40, 1),
        ("jet_latitude_deg_north", 40, 1),
        ("equator_pole_contrast_k", 45, 0.5),
        ("rain_belt_mean_deg", 0.2, 0.3),
        ("rain_belt_swing_deg", 8, 0.3),
    ]
    rows = [(name, draw(base, size)) for name, base, size in circulation]
    rows.append(("cells_north", 3 if offset == 0 else 2))
    rows.append(("hadley_latitude_deg_north", band))
    write_csv(path("circulation.csv"), ["measure", "value"], rows)

    fields = ["wind_upper_m_s", "wind_lower_m_s", "rad.surface_temperature"]
    extra = ["extra.members_only"] if extra_column else []
    rows = []
    for lat in centres:
        c = math.cos(math.radians(lat))
        values = [draw(20 * c, 1), draw(5 * c, 0.3), draw(250 + 40 * c, 0.5)]
        rows.append([lat] + values + [draw(1, 1) for _ in extra])
    write_csv(path("zonal_mean.csv"), ["latitude_deg"] + fields + extra, rows)

    fields = ["rad.surface_temperature", "atm.precipitation", "atm.cloud_cover"]
    rows = []
    for i in range(cells):
        lat = centres[i % bands]
        c = math.cos(math.radians(lat))
        values = [draw(250 + 40 * c, 0.5), draw(3 * c, 0.2), draw(0.6, 0.03)]
        if blank and i == 0:
            values[1] = ""
        rows.append([lat, -180 + 360 * i / cells, 0, 0] + values)
    write_csv(path("annual_cells.csv"), list(CELL_COORDINATES) + fields, rows)

    fields = [
        "ice_cover",
        "rad.surface_temperature",
        "atm.precipitation",
        "rad.outgoing_longwave",
        "rad.absorbed_shortwave",
        "atm.cloud_cover",
    ]
    rows = []
    for month in range(1, 13):
        for lat, lo, hi in zip(centres, edges, edges[1:]):
            share = (math.sin(math.radians(hi)) - math.sin(math.radians(lo))) / 2
            c = math.cos(math.radians(lat))
            ice = 0.5 if abs(lat) > 60 else 0.0
            values = [
                draw(ice, 0.02),
                draw(250 + 40 * c, 0.5),
                draw(3 * c, 0.2),
                draw(240, 2),
                draw(240, 2),
                draw(0.6, 0.03),
            ]
            rows.append([10, month, lat, share] + values)
    if spin_up:
        rows = [[9] + row[1:4] + [1e6] * len(fields) for row in rows] + rows
    write_csv(path("monthly_zonal.csv"), list(MONTHLY_COORDINATES) + fields, rows)

    rows = []
    for lat in edges:
        s = math.sin(math.radians(2 * lat))
        rows.append([lat, draw(0.2 * s, 0.02), draw(0.6 * s, 0.05)])
    write_csv(path("ocean_heat_transport.csv"), ["latitude_deg", "ekman_pw", "total_pw"], rows)

    rows = [[lat, draw(4e10 * math.sin(math.radians(2 * lat)), 2e9)] for lat in edges]
    write_csv(path("overturning.csv"), ["latitude_deg", "streamfunction_sigma_0.5_kg_s"], rows)
    return folder


def headline_results(comparison):
    names = set(HEADLINE_SCALARS) | set(HEADLINE_PATTERNS)
    return [r for r in comparison.scalars + comparison.patterns if r.name in names]


def report_text(trials, members, **options):
    """The report of these runs as a string, with the comparison behind it."""
    comparison, base = run_comparison(trials, members)
    text = io.StringIO()
    report(comparison, trials, members, base=base, out=text, **options)
    return comparison, base, text.getvalue()


def self_test():
    rng = random.Random(1)
    with tempfile.TemporaryDirectory() as root:
        place = lambda name: os.path.join(root, name)  # noqa: E731
        members = [
            synthetic_run(
                place(f"member-{i}"),
                rng,
                0,
                extra_column=True,
                blank=(i == 0),
                spin_up=True,
                band=11.25 if i == 4 else 16.875,  # banded: two values, one repeated
            )
            for i in range(5)
        ]
        alike = synthetic_run(place("alike"), rng, 0)
        shifted = [synthetic_run(place(f"shifted-{i}"), rng, 10) for i in range(2)]
        other_grid = synthetic_run(place("other-grid"), rng, 0, cells=30)
        infinite = re.compile(r"\binf\b")

        same, base, text = report_text([alike], members)
        headline = headline_results(same)
        assert len(headline) == len(HEADLINE_SCALARS) + len(HEADLINE_PATTERNS), [
            r.name for r in headline
        ]
        flagged = [r.name for r in headline if r.stands_out]
        assert not flagged, f"a run like the members stands out in {flagged}"
        names = {r.name for r in same.patterns}
        assert "zonal_mean extra.members_only" not in names, "a column the trial lacks was compared"
        cells = {r.name: r for r in same.patterns}["annual_cells atm.precipitation"]
        assert cells.points == 23, f"a missing point was not left out ({cells.points} points)"
        counts = {r.name: r for r in same.counts}
        assert set(counts) == {"cells_north", "hadley_latitude_deg_north"}, sorted(counts)
        assert not {r.name for r in same.scalars} & set(counts), "a count was z-tested"
        assert not counts["cells_north"].stands_out
        assert not infinite.search(text), "an infinite value was printed"
        assert base is not None and len(base.paths) == 5, "no baseline with five members"
        assert "How the members compare with each other (" in text
        assert "members among themselves:" in text

        for trial in ([shifted[0]], shifted):
            different, _, text = report_text(trial, members)
            quiet = [r.name for r in headline_results(different) if not r.stands_out]
            assert not quiet, f"a shifted run ({len(trial)}) does not stand out in {quiet}"
            assert {r.name: r for r in different.counts}["cells_north"].stands_out
            assert not infinite.search(text), "an infinite value was printed"

        three, base, text = report_text([alike], members[:3])
        assert base is None and "How the members compare with each other: skipped" in text
        assert not infinite.search(text), "an infinite value was printed"

        try:
            run_comparison([other_grid], members)
        except RunError as error:
            assert "different grids" in str(error)
        else:
            raise AssertionError("runs on different grids were compared")

        _, _, text = report_text(shifted, members, show_all=True, top=3)
        assert "… and" in text and "scalars:" in text
    print("self-test passed")


# ---------------------------------------------------------------- main


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Compare trial runs of fms-climate with an ensemble of members of the unchanged model.",
        usage="%(prog)s TRIAL_DIR [TRIAL_DIR…] --against MEMBER_DIR MEMBER_DIR [MEMBER_DIR…] [--all] [--top N]",
    )
    parser.add_argument("trials", nargs="*", metavar="TRIAL_DIR")
    parser.add_argument("--against", nargs="+", metavar="MEMBER_DIR", default=[])
    parser.add_argument("--all", action="store_true", help="print every quantity")
    parser.add_argument("--top", type=int, default=DEFAULT_TOP, help="lines per 'stand out' list")
    parser.add_argument("--self-test", action="store_true", help="check the script on synthetic runs")
    args = parser.parse_args(argv)

    if args.self_test:
        self_test()
        return 0
    if not args.trials:
        parser.error("give at least one TRIAL_DIR")
    if len(args.against) < 2:
        parser.error("--against needs at least two MEMBER_DIRs")
    if args.top < 1:
        parser.error("--top must be at least 1")
    both = sorted(set(map(os.path.realpath, args.trials)) & set(map(os.path.realpath, args.against)))
    for path in both:
        print(f"compare_runs.py: warning: {path} is both a trial and a member", file=sys.stderr)

    try:
        comparison, base = run_comparison(args.trials, args.against)
    except (RunError, OSError) as error:
        print(f"compare_runs.py: {error}", file=sys.stderr)
        return 1
    report(comparison, args.trials, args.against, base=base, show_all=args.all, top=args.top)
    return 0


if __name__ == "__main__":
    sys.exit(main())
