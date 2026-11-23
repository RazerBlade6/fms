"""Score an Earth climate run against observations, one row per measure.
From the repository root, with the project virtualenv (numpy):
    .venv/bin/python scripts/scorecard.py output/<run> [--members output/<run2> ...] [--csv FILE]

Each row gives the measure, its units, the model's value, the observed value
and their difference. Score rows (zonal RMS, map RMSE, pattern correlation)
have the score in the model column and no observed value. With --members, the
last column is the standard deviation of the measure across RUN and the member
runs: the weather noise to read a difference against.

Annual means are over the model's final year. Zonal RMS is area-weighted over
latitude bands and model months, against the reference interpolated to the
model's mid-months, as scripts/compare_earth.py does. Map measures bin the
reference grid (reference/earth/grids, built by scripts/build_reference.py and
read with scripts/reference_grids.py) onto the model's cells by nearest cell centre. A measure whose model output or
reference is missing prints "—". Model cells are weighted equally. Sources and
caveats: reference/earth/SOURCES.md.

Layers: there is a row per layer for each of the run's layers. The NCEP rows
on the model's layers (the "Layers" rows, the upper jet in the NCEP layer, the
lowest-layer westerlies, the Hadley strength and edges) were built on the layer
set recorded in reference/earth/circulation_ncep.csv (sigma_interface_1 …,
hadley_sigma; scripts/build_reference.py). If the run's interior interfaces
(line 1 of its summary.txt) differ from those by more than 1e-6, or cannot be
read, these rows show the model's value and "—" for the observed value (and
"—" for their zonal RMS scores), and a warning naming both layer sets goes to
stderr; the other rows are unaffected.

To add a row, add an entry to measures() at the bottom: (heading, name, units,
digits, function), where function(run, ref) returns (model, observed); return
NaN for observed on a score row. Wrap the function in layered() if its
observed value depends on the layer set."""
import argparse
import csv
import json
import math
import os
import re
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reference_grids  # noqa: E402

REF = os.path.join(HERE, "..", "reference", "earth")
GRIDS = os.path.join(REF, "grids")
NAN = float("nan")
YEAR = 365.2422
EQUINOX_DAY = 79.0
EARTH_AREA = 4 * math.pi * 6371.0**2 / 1e6  # million km²
LATENT = 2.501e6  # J/kg, NCEP's latent heat to evaporation
SIGMA_TOLERANCE = 1e-6  # interfaces closer than this are the same layer set


def read_csv(path):
    """Columns of a CSV as float arrays (non-numbers become NaN); None if absent."""
    if not os.path.exists(path):
        return None
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None

    def num(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return NAN
    return {k: np.array([num(r[k]) for r in rows]) for k in rows[0]}


def read_measures(path):
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            try:
                out[r["measure"]] = float(r["value"])
            except (TypeError, ValueError):
                out[r["measure"]] = NAN
    return out


def at_model_months(series):
    """Calendar-month values (12, …) interpolated cyclically to the model's mid-months."""
    series = np.asarray(series, dtype=float)
    out = []
    for m in range(12):
        day = (EQUINOX_DAY + (m + 0.5) * YEAR / 12) % YEAR
        x = day / (YEAR / 12) - 0.5
        k = math.floor(x)
        t = x - k
        out.append((1 - t) * series[k % 12] + t * series[(k + 1) % 12])
    return np.stack(out)


def unit_vectors(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


class Run:
    def __init__(self, path):
        if os.path.isdir(os.path.join(path, "climate")):
            path = os.path.join(path, "climate")
        self.path = path
        self.cells = read_csv(os.path.join(path, "annual_cells.csv"))
        if self.cells is None:
            raise SystemExit(f"{path}: no annual_cells.csv")
        mz = read_csv(os.path.join(path, "monthly_zonal.csv"))
        last = np.nanmax(mz["year"])
        keep = mz["year"] == last
        mz = {k: v[keep] for k, v in mz.items()}
        order = np.lexsort((mz["month"], mz["latitude_deg"]))
        self.mz = {k: v[order] for k, v in mz.items()}
        self.lats = np.unique(self.mz["latitude_deg"])
        if len(self.mz["month"]) != 12 * len(self.lats):
            raise SystemExit(f"{path}: the final year has fewer than 12 months")
        self.shares = self.mz["area_share"].reshape(len(self.lats), 12)[:, 0]
        self.edges = np.concatenate([[-90.0], (self.lats[1:] + self.lats[:-1]) / 2, [90.0]])
        self.za = read_csv(os.path.join(path, "zonal_mean.csv"))
        self.circ = read_measures(os.path.join(path, "circulation.csv"))
        self.inv = read_measures(os.path.join(path, "inversions.csv"))
        s = os.path.join(path, "summary.txt")
        self.summary = open(s, encoding="utf-8").read() if os.path.exists(s) else ""
        self.sigma = run_interfaces(self.summary)
        g = os.path.join(path, "global_means.csv")
        self.gm = {}
        if os.path.exists(g):
            with open(g, newline="", encoding="utf-8") as f:
                for r in csv.DictReader(f):
                    self.gm[r["field"]] = {k: _num(r.get(k)) for k in ("global", "land", "sea")}
        self._mc = None
        self._bins = {}
        self.xyz = unit_vectors(self.cells["latitude_deg"], self.cells["longitude_deg"])

    # Model values.
    def has(self, key):
        return key in self.cells

    def cell(self, key):
        return self.cells.get(key)

    def mean(self, key, mask=None):
        v = self.cells.get(key)
        if v is None:
            return NAN
        v = v if mask is None else v[mask]
        return float(np.nanmean(v)) if len(v) else NAN

    def zonal(self, key):
        """(bands, 12 model months) from monthly_zonal.csv, or None."""
        v = self.mz.get(key)
        return None if v is None else v.reshape(len(self.lats), 12)

    def zonal_annual(self, key):
        """Annual zonal mean by band: zonal_mean.csv, else the monthly mean."""
        if self.za is not None and key in self.za:
            order = np.argsort(self.za["latitude_deg"])
            return self.za["latitude_deg"][order], self.za[key][order]
        z = self.zonal(key)
        return (None, None) if z is None else (self.lats, z.mean(1))

    @property
    def mc(self):
        """monthly_cells.csv as {field: (12, cells)}, or {}."""
        if self._mc is None:
            m = read_csv(os.path.join(self.path, "monthly_cells.csv"))
            self._mc = {}
            if m is not None:
                n = len(self.cells["latitude_deg"])
                month = m["month"].astype(int)
                cell = m["cell"].astype(int)
                months = np.unique(month)
                if len(months) == 12:
                    for k, v in m.items():
                        if k in ("month", "cell", "year"):
                            continue
                        a = np.full((12, n), NAN)
                        a[np.searchsorted(months, month), cell] = v
                        self._mc[k] = a
        return self._mc

    @property
    def layers(self):
        """The run's layer count: from summary.txt, else from the layer
        temperatures in annual_cells.csv."""
        if self.sigma is not None:
            return len(self.sigma) + 1
        n = 0
        while f"dyn.temperature_l{n + 1}" in self.cells:
            n += 1
        return n

    def bins(self, grid, lat, lon):
        """For each point of a reference grid, its nearest model cell."""
        if grid not in self._bins:
            la, lo = np.meshgrid(lat, lon, indexing="ij")
            xyz = unit_vectors(la.ravel(), lo.ravel()).astype(np.float32)
            c = self.xyz.T.astype(np.float32)
            idx = np.empty(len(xyz), dtype=int)
            for a in range(0, len(xyz), 4000):
                idx[a:a + 4000] = (xyz[a:a + 4000] @ c).argmax(1)
            self._bins[grid] = idx
        return self._bins[grid]


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def run_interfaces(summary):
    """The interior σ interfaces (top down) stated on line 1 of a run's
    summary.txt ("… interfaces σ = [0.25, 0.5, 0.85] …"), or None."""
    found = re.search(r"interfaces σ = \[([^\]]*)\]", summary.split("\n", 1)[0])
    if not found:
        return None
    try:
        return tuple(float(x) for x in found.group(1).split(",") if x.strip())
    except ValueError:
        return None


def same_layers(a, b):
    return (a is not None and b is not None and len(a) == len(b)
            and all(abs(x - y) <= SIGMA_TOLERANCE for x, y in zip(a, b)))


class Reference:
    def __init__(self):
        self.boxes = {k: v for k, v in json.load(open(os.path.join(REF, "regions.json"))).items()
                      if not k.startswith("_")}
        with open(os.path.join(REF, "regions.csv"), newline="", encoding="utf-8") as f:
            self.regions = {r["region"]: {k: _num(v) for k, v in r.items() if k != "region"}
                            for r in csv.DictReader(f)}
        self.tables = {}
        self.grids = {}
        self.circ = read_measures(os.path.join(REF, "circulation_ncep.csv"))
        # The layer set the NCEP layer rows were built on: interior interfaces, top down.
        sigma = []
        while f"sigma_interface_{len(sigma) + 1}" in self.circ:
            sigma.append(self.circ[f"sigma_interface_{len(sigma) + 1}"])
        self.sigma = tuple(sigma) if sigma and all(map(math.isfinite, sigma)) else None

    def table(self, name):
        if name not in self.tables:
            self.tables[name] = read_csv(os.path.join(REF, f"{name}.csv"))
        return self.tables[name]

    def region(self, name, key):
        return self.regions.get(name, {}).get(key, NAN)

    def grid(self, name):
        if name not in self.grids:
            p = os.path.join(GRIDS, f"{name}.npz")
            self.grids[name] = reference_grids.load(p) if os.path.exists(p) else None
        return self.grids[name]

    def bands(self, table, key, edges, layer=None):
        """A reference column as (bands, 12 calendar months), area-weighted in each
        band; a band holding no reference row's centre takes the rows
        interpolated to its centre. None if absent."""
        t = self.table(table)
        if t is None or key not in t:
            return None
        sel = np.ones(len(t["month"]), dtype=bool) if layer is None else t["layer"] == layer
        out = np.full((len(edges) - 1, 12), NAN)
        for m in range(12):
            r = sel & (t["month"] == m + 1)
            lat, w, v = t["latitude_deg"][r], t["area_share"][r], t[key][r]
            ok = np.isfinite(v)
            order = np.argsort(lat[ok])
            for b, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                inb = ok & (lat >= lo) & (lat < hi)
                if w[inb].sum() > 0:
                    out[b, m] = (v[inb] * w[inb]).sum() / w[inb].sum()
                elif ok.any():
                    out[b, m] = np.interp((lo + hi) / 2, lat[ok][order], v[ok][order])
        return out

    def global_mean(self, table, key, layer=None, lat_range=None):
        """Area-weighted annual mean of a zonal table column."""
        t = self.table(table)
        if t is None or key not in t:
            return NAN
        sel = np.isfinite(t[key])
        if layer is not None:
            sel &= t["layer"] == layer
        if lat_range is not None:
            sel &= (np.abs(t["latitude_deg"]) >= lat_range[0]) & (np.abs(t["latitude_deg"]) <= lat_range[1])
        w = t["area_share"][sel]
        return float((t[key][sel] * w).sum() / w.sum()) if w.sum() > 0 else NAN


# ---- measure builders ----------------------------------------------------------

def layered(fn, score=False):
    """A row whose observed value depends on the layer set: where the run's
    layer set is not the reference's, the observed value is NaN, and so is a
    score (it compares against the observed)."""
    def f(run, ref):
        m, o = fn(run, ref)
        if same_layers(run.sigma, ref.sigma):
            return m, o
        return (NAN if score else m), NAN
    return f


def rms_score(model, ref, shares):
    if model is None or ref is None:
        return NAN
    ok = np.isfinite(model).all(1) & np.isfinite(ref).all(1)
    if not ok.any():
        return NAN
    w = shares[ok]
    return float(np.sqrt((w * ((model[ok] - ref[ok]) ** 2).mean(1)).sum() / w.sum()))


def zonal_rms(field, table, key, layer=None, transform=None):
    def f(run, ref):
        model = run.zonal(field)
        r = ref.bands(table, key, run.edges, layer)
        if r is not None:
            r = at_model_months(r.T).T
            if transform is not None:
                r = transform(r)
        return rms_score(model, r, run.shares), NAN
    return f


def zonal_rms_derived(fn_model, fn_ref):
    """Zonal RMS of a quantity combined from several columns."""
    def f(run, ref):
        try:
            model = fn_model(run, ref)
            r = fn_ref(run, ref)
        except TypeError:  # a column is missing
            return NAN, NAN
        return rms_score(model, None if r is None else at_model_months(r.T).T, run.shares), NAN
    return f


def global_cells(field, obs, fallback=None):
    """Model: mean over cells of an annual field (else global_means.csv); obs: a
    function of the reference."""
    def f(run, ref):
        m = run.mean(field)
        if not math.isfinite(m) and field in run.gm:
            m = run.gm[field]["global"]
        return m, obs(ref)
    return f


def in_box(run, box):
    lat, lon, land = run.cells["latitude_deg"], run.cells["longitude_deg"], run.cells["land_fraction"]
    m = (lat >= box["lat"][0]) & (lat <= box["lat"][1]) & (lon >= box["lon"][0]) & (lon <= box["lon"][1])
    if box["surface"] == "land":
        m &= land > 0.5
    elif box["surface"] == "ocean":
        m &= land <= 0.5
    return m


def region(field, ref_key, name):
    def f(run, ref):
        box = ref.boxes.get(name)
        if box is None:
            return NAN, NAN
        m = in_box(run, box)
        return (run.mean(field, m) if m.any() else NAN), ref.region(name, ref_key)
    return f


def binned(run, ref, grid, key, annual=True, ref_mask=None):
    """Reference grid field averaged onto the model's cells (area-weighted),
    annual (cells,) or by model month (12, cells); None if absent."""
    g = ref.grid(grid)
    if g is None or key not in g:
        return None
    lat, lon = g["lat"], g["lon"]
    idx = run.bins(grid, lat, lon)
    area = np.repeat(np.cos(np.radians(lat))[:, None], len(lon), 1).ravel()
    v = g[key].reshape(12, -1).astype(float)
    if ref_mask is not None:
        v = np.where(ref_mask(g).ravel()[None, :], v, NAN)
    n = len(run.cells["latitude_deg"])
    series = v.mean(0)[None, :] if annual else at_model_months(v)
    out = []
    for s in series:
        ok = np.isfinite(s)
        den = np.bincount(idx[ok], area[ok], n)
        num = np.bincount(idx[ok], area[ok] * s[ok], n)
        with np.errstate(invalid="ignore", divide="ignore"):
            out.append(np.where(den > 0, num / den, NAN))
    return out[0] if annual else np.stack(out)


def map_score(field, grid, key, kind, cell_mask=None, ref_mask=None, monthly=False):
    """RMSE or pattern correlation between a model field and a reference grid
    binned onto the model's cells."""
    def f(run, ref):
        if monthly:
            model = run.mc.get(field)
        else:
            model = run.cell(field)
        if model is None:
            return NAN, NAN
        r = binned(run, ref, grid, key, annual=not monthly, ref_mask=ref_mask)
        if r is None:
            return NAN, NAN
        ok = np.isfinite(model) & np.isfinite(r)
        if cell_mask is not None:
            ok &= cell_mask(run)
        if ok.sum() < 3:
            return NAN, NAN
        a, b = model[ok], r[ok]
        if kind == "rmse":
            return float(np.sqrt(((a - b) ** 2).mean())), NAN
        return float(np.corrcoef(a, b)[0, 1]), NAN
    return f


def land_cells(run):
    return run.cells["land_fraction"] > 0.5


def low_cells(run):
    return run.cells["surface_height_m"] < 1000


def ref_land(g):
    return g["land"]


def peak(lat, u, hemi):
    """Strongest westerly maximum of an annual zonal profile in a hemisphere,
    refined by a parabola: (speed, latitude)."""
    if lat is None or u is None:
        return NAN, NAN
    side = (lat < 0) if hemi == "south" else (lat > 0)
    x, y = lat[side], u[side]
    order = np.argsort(x)
    x, y = x[order], y[order]
    best = (NAN, NAN)
    for k in range(1, len(y) - 1):
        if y[k] > 0 and y[k] >= y[k - 1] and y[k] > y[k + 1] and not (y[k] <= best[0]):
            a, b, c = y[k - 1], y[k], y[k + 1]
            den = a - 2 * b + c
            off = 0.5 * (a - c) / den if den != 0 else 0.0
            best = (b - 0.25 * (a - c) * off, x[k] + off * (x[k + 1] - x[k - 1]) / 2)
    return best


def ref_annual_profile(ref, table, key):
    t = ref.table(table)
    if t is None or key not in t:
        return None, None
    lat = np.unique(t["latitude_deg"])
    v = np.array([np.nanmean(t[key][t["latitude_deg"] == la]) for la in lat])
    return lat, v


def westerlies(hemi, part):
    def f(run, ref):
        m = peak(*run.zonal_annual("atm.wind_10m_east"), hemi)
        o = peak(*ref_annual_profile(ref, "zonal_era5", "wind_10m_east_m_s"), hemi)
        return (m[0], o[0]) if part == "speed" else (m[1], o[1])
    return f


def peak_stress(hemi):
    """Largest zonal-mean eastward stress on the surface poleward of 20° (where
    the surface westerlies are)."""
    def pick(lat, v):
        if lat is None or v is None:
            return NAN
        side = (lat < -20) if hemi == "south" else (lat > 20)
        return float(np.nanmax(v[side])) if side.any() else NAN

    def f(run, ref):
        # The model writes the stress on the air; the table has the stress on the surface.
        lat, v = run.zonal_annual("atm.surface_stress_east")
        return (pick(lat, None if v is None else -v),
                pick(*ref_annual_profile(ref, "zonal_ncep_fluxes", "surface_stress_east_n_m2")))
    return f


def band_mean(lat, v, lo, hi, shares=None):
    if lat is None or v is None:
        return NAN
    sel = (np.abs(lat) >= lo) & (np.abs(lat) <= hi) if lo >= 0 else (lat >= lo) & (lat <= hi)
    w = np.cos(np.radians(lat[sel])) if shares is None else shares[sel]
    return float((v[sel] * w).sum() / w.sum()) if w.sum() > 0 else NAN


def trades(hemi):
    lo, hi = (10, 20) if hemi == "north" else (-20, -10)

    def model(run):
        lat, v = run.zonal_annual("atm.wind_10m_east")
        if lat is None:
            return NAN
        sel = (lat >= lo) & (lat <= hi)
        w = np.cos(np.radians(lat[sel]))
        return float((v[sel] * w).sum() / w.sum()) if sel.any() else NAN

    def f(run, ref):
        t = ref.table("zonal_era5")
        sel = (t["latitude_deg"] >= lo) & (t["latitude_deg"] <= hi)
        w = t["area_share"][sel]
        return model(run), float((t["wind_10m_east_m_s"][sel] * w).sum() / w.sum())
    return f


def circ(model_key, ref_key=None, scale=1.0):
    def f(run, ref):
        return run.circ.get(model_key, NAN) * scale, ref.circ.get(ref_key or model_key, NAN) * scale
    return f


def rain_band(kind):
    def f(run, ref):
        key = "tropical_rain_mm_day" if kind == "tropical" else "subtropical_rain_mm_day"
        lo, hi = (0, 10) if kind == "tropical" else (20, 30)
        return run.circ.get(key, NAN), ref.global_mean("zonal_gpcp", "precipitation_mm_day", lat_range=(lo, hi))
    return f


def ice(hemi, stat):
    def f(run, ref):
        ic = run.zonal("ice_cover")
        t = ref.table("sea_ice")
        obs = at_model_months(t[f"{hemi}_area"])
        if ic is None:
            model = np.full(12, NAN)
        else:
            side = run.lats > 0 if hemi == "north" else run.lats < 0
            model = (ic[side] * run.shares[side, None]).sum(0) * EARTH_AREA
        op = {"annual": np.mean, "max": np.max, "min": np.min}[stat]
        return float(op(model)), float(op(obs))
    return f


def sea_temperature_rms(run, ref):
    """Sea-only zonal RMS of the mixed layer's temperature against ERA5's sea
    temperature: by model month with monthly_cells.csv, else annual."""
    sea = run.cells["land_fraction"] <= 0.5
    band = np.clip(np.searchsorted(run.edges, run.cells["latitude_deg"], side="right") - 1, 0, len(run.lats) - 1)
    r = ref.bands("zonal_era5", "sea_temperature_k", run.edges)
    if r is None:
        return NAN, NAN
    r = at_model_months(r.T).T
    mc = run.mc.get("ocean.mixed_temperature")
    if mc is not None:
        model = np.full((len(run.lats), 12), NAN)
        for b in range(len(run.lats)):
            s = sea & (band == b)
            if s.any():
                model[b] = mc[:, s].mean(1)
        return rms_score(model, r, run.shares), NAN
    v = run.cell("ocean.mixed_temperature")
    if v is None:
        return NAN, NAN
    model = np.array([v[sea & (band == b)].mean() if (sea & (band == b)).any() else NAN
                      for b in range(len(run.lats))])
    obs = r.mean(1)
    ok = np.isfinite(model) & np.isfinite(obs)
    w = run.shares[ok]
    return float(np.sqrt((w * (model[ok] - obs[ok]) ** 2).sum() / w.sum())), NAN


def seasonal_range_land(run, ref):
    """Warmest minus coldest model month of the mean surface temperature over
    land 40–70° N."""
    lat = run.cells["latitude_deg"]
    m = land_cells(run) & (lat >= 40) & (lat <= 70)
    t = run.mc.get("rad.surface_temperature")
    model = NAN
    if t is not None and m.any():
        s = t[:, m].mean(1)
        model = float(s.max() - s.min())
    g = ref.grid("era5")
    obs = NAN
    if g is not None:
        sel = (g["lat"] >= 40) & (g["lat"] <= 70)
        w = np.cos(np.radians(g["lat"][sel]))[:, None] * g["land"][sel]
        s = at_model_months((g["skin_temperature_k"][:, sel] * w).sum((1, 2)) / w.sum())
        obs = float(s.max() - s.min())
    return model, obs


def albedo(run, ref):
    found = re.search(r"planetary albedo ([\d.]+)", run.summary)
    model = float(found.group(1)) if found else NAN
    return model, ref.region("Global", "albedo")


def net_top(run, ref):
    return (run.mean("rad.absorbed_shortwave") - run.mean("rad.outgoing_longwave"),
            ref.region("Global", "absorbed_shortwave") - ref.region("Global", "outgoing_longwave"))


def sea_net_heat(run, ref):
    sea = run.cells["land_fraction"] <= 0.5
    model = run.mean("atm.surface_net_heat", sea)
    if not math.isfinite(model) and "atm.surface_net_heat" in run.gm:
        model = run.gm["atm.surface_net_heat"]["sea"]
    o = lambda k: ref.region("Ocean", f"ncep_{k}_w_m2")  # noqa: E731
    obs = (o("downward_shortwave") - o("upward_shortwave") + o("downward_longwave") - o("upward_longwave")
           - o("latent_heat") - o("sensible_heat"))
    return model, obs


def convective_share(run, ref):
    return run.mean("atm.convective_precipitation") / run.mean("atm.precipitation"), NAN


def evaporation(run, ref):
    return run.mean("atm.evaporation"), ref.region("Global", "ncep_latent_heat_w_m2") / LATENT * 86400


def layer_global(k):
    def f(run, ref):
        return run.mean(f"dyn.temperature_l{k}"), ref.global_mean("zonal_ncep_layers", "temperature_k", layer=k)
    return f


def layer_humidity(k):
    """The model's specific humidity is taken to be in kg/kg (as inside the
    model); the table is in g/kg."""
    def f(run, ref):
        return (run.mean(f"atm.specific_humidity_l{k}") * 1000,
                ref.global_mean("zonal_ncep_layers", "specific_humidity_g_kg", layer=k))
    return f


# Published global surface budgets (Wild et al. 2015, Clim. Dyn. 44, 3393–3429,
# doi:10.1007/s00382-014-2430-z, Table 3, "This study", globe).
PUBLISHED = {"sensible_heat": 20.7, "latent_heat": 82.0, "downward_longwave": 341.5}


def toa_imbalance(run, ref):
    found = re.search(r"net in at the top of the atmosphere ([+-]?[\d.eE+-]+)", run.summary)
    return (float(found.group(1)) if found else NAN), NAN


def largest_jump(run, ref):
    return run.inv.get("largest_jump_k", NAN), NAN


def ceres_net(run, ref):
    return run.zonal("rad.absorbed_shortwave") - run.zonal("rad.outgoing_longwave")


def ceres_net_ref(run, ref):
    a = ref.bands("zonal_ceres", "absorbed_shortwave", run.edges)
    b = ref.bands("zonal_ceres", "outgoing_longwave", run.edges)
    return a - b


def ceres_global(key):
    return lambda ref: ref.global_mean("zonal_ceres", key)


def region_rows(heading, field, ref_key, units, digits, names):
    return [(heading, f"{n}", units, digits, region(field, ref_key, n)) for n in names]


BOXES = [k for k in json.load(open(os.path.join(REF, "regions.json"))) if not k.startswith("_")]
CERES = [("absorbed sunlight", "rad.absorbed_shortwave", "absorbed_shortwave"),
         ("outgoing longwave", "rad.outgoing_longwave", "outgoing_longwave"),
         ("clear-sky outgoing longwave", "rad.clear_outgoing_longwave", "clear_outgoing_longwave"),
         ("clear-sky absorbed sunlight", "rad.clear_absorbed_shortwave", "clear_absorbed_shortwave"),
         ("shortwave cloud effect", "rad.shortwave_cloud_effect", "shortwave_cloud_effect"),
         ("longwave cloud effect", "rad.longwave_cloud_effect", "longwave_cloud_effect")]

def measures(layers):
    """The rows, with layer rows for layers 1 … `layers`."""
    ks = range(1, layers + 1)
    return (
        # Radiation (CERES EBAF 2001–2020).
        [("Radiation (CERES)", f"global {n}", "W/m²", 1, global_cells(m, lambda ref, k=k: ref.region("Global", k)))
         for n, m, k in CERES[:2]]
        + [("Radiation (CERES)", "global net at the top", "W/m²", 2, net_top),
           ("Radiation (CERES)", "planetary albedo", "", 3, albedo)]
        + [("Radiation (CERES)", f"global {n}", "W/m²", 1, global_cells(m, ceres_global(k))) for n, m, k in CERES[2:4]]
        + [("Radiation (CERES)", f"global {n}", "W/m²", 1, global_cells(m, lambda ref, k=k: ref.region("Global", k)))
           for n, m, k in CERES[4:]]
        + [("Radiation (CERES)", "global cloud cover", "0–1", 3,
            global_cells("atm.cloud_cover", lambda ref: ref.region("Global", "cloud_fraction")))]
        + [("Radiation (CERES)", f"zonal RMS {n}", "W/m²", 1, zonal_rms(m, "zonal_ceres", k)) for n, m, k in CERES]
        + [("Radiation (CERES)", "zonal RMS net at the top", "W/m²", 1, zonal_rms_derived(ceres_net, ceres_net_ref)),
           ("Radiation (CERES)", "zonal RMS cloud cover", "0–1", 3,
            zonal_rms("atm.cloud_cover", "zonal_ceres", "cloud_fraction"))]
        + [row for n, m, k in (CERES[1], CERES[0], CERES[4], CERES[5]) for row in (
            ("Radiation (CERES)", f"map RMSE {n}", "W/m²", 1, map_score(m, "ceres", k, "rmse")),
            ("Radiation (CERES)", f"map correlation {n}", "", 3, map_score(m, "ceres", k, "corr")))]
        # Surface (NCEP R1 1991–2020).
        + [("Surface (NCEP)", "global downward longwave", "W/m²", 1,
            global_cells("rad.surface_downward_longwave", lambda ref: ref.region("Global", "ncep_downward_longwave_w_m2"))),
           ("Surface (NCEP)", "global clear-sky downward longwave", "W/m²", 1,
            global_cells("rad.clear_surface_downward_longwave",
                         lambda ref: ref.region("Global", "ncep_clear_downward_longwave_w_m2"))),
           ("Surface (NCEP)", "global sensible heat", "W/m²", 1,
            global_cells("atm.sensible_heat_flux", lambda ref: ref.region("Global", "ncep_sensible_heat_w_m2"))),
           ("Surface (NCEP)", "global latent heat", "W/m²", 1,
            global_cells("atm.latent_heat_flux", lambda ref: ref.region("Global", "ncep_latent_heat_w_m2"))),
           ("Surface (NCEP)", "global downward longwave (published)", "W/m²", 1,
            global_cells("rad.surface_downward_longwave", lambda ref: PUBLISHED["downward_longwave"])),
           ("Surface (NCEP)", "global sensible heat (published)", "W/m²", 1,
            global_cells("atm.sensible_heat_flux", lambda ref: PUBLISHED["sensible_heat"])),
           ("Surface (NCEP)", "global latent heat (published)", "W/m²", 1,
            global_cells("atm.latent_heat_flux", lambda ref: PUBLISHED["latent_heat"])),
           ("Surface (NCEP)", "zonal RMS latent heat", "W/m²", 1,
            zonal_rms("atm.latent_heat_flux", "zonal_ncep_fluxes", "latent_heat_w_m2")),
           ("Surface (NCEP)", "zonal RMS sensible heat", "W/m²", 1,
            zonal_rms("atm.sensible_heat_flux", "zonal_ncep_fluxes", "sensible_heat_w_m2")),
           ("Surface (NCEP)", "zonal RMS downward longwave", "W/m²", 1,
            zonal_rms("rad.surface_downward_longwave", "zonal_ncep_fluxes", "downward_longwave_w_m2")),
           ("Surface (NCEP)", "map RMSE latent heat", "W/m²", 1,
            map_score("atm.latent_heat_flux", "ncep_fluxes", "latent_heat_w_m2", "rmse")),
           ("Surface (NCEP)", "map correlation latent heat", "", 3,
            map_score("atm.latent_heat_flux", "ncep_fluxes", "latent_heat_w_m2", "corr")),
           ("Surface (NCEP)", "net heat into the sea", "W/m²", 1, sea_net_heat)]
        # Temperature (ERA5 1991–2020; layers NCEP).
        + [("Temperature (ERA5)", "global surface temperature", "K", 2,
            global_cells("rad.surface_temperature", lambda ref: ref.region("Global", "skin_temperature_k"))),
           ("Temperature (ERA5)", "land surface temperature", "K", 2, region("rad.surface_temperature",
                                                                          "skin_temperature_k", "Land")),
           ("Temperature (ERA5)", "zonal RMS surface temperature", "K", 2,
            zonal_rms("rad.surface_temperature", "zonal_era5", "skin_temperature_k")),
           ("Temperature (ERA5)", "map RMSE surface temperature over land", "K", 2,
            map_score("rad.surface_temperature", "era5", "skin_temperature_k", "rmse", land_cells, ref_land)),
           ("Temperature (ERA5)", "map RMSE monthly surface temperature over land", "K", 2,
            map_score("rad.surface_temperature", "era5", "skin_temperature_k", "rmse", land_cells, ref_land,
                      monthly=True)),
           ("Temperature (ERA5)", "seasonal range, land 40–70° N", "K", 1, seasonal_range_land)]
        + region_rows("Temperature by region (ERA5 skin)", "rad.surface_temperature", "skin_temperature_k", "K", 2,
                      [b for b in BOXES if b not in ("Global", "Land")])
        + [("Layers (NCEP)", f"layer {k} global temperature", "K", 2, layered(layer_global(k))) for k in ks]
        + [("Layers (NCEP)", f"layer {k} zonal RMS temperature", "K", 2,
            layered(zonal_rms(f"dyn.temperature_l{k}", "zonal_ncep_layers", "temperature_k", layer=k), score=True))
           for k in ks]
        + [("Layers (NCEP)", f"layer {k} zonal RMS eastward wind", "m/s", 2,
            layered(zonal_rms(f"dyn.wind_east_l{k}", "zonal_ncep_layers", "wind_east_m_s", layer=k), score=True))
           for k in ks]
        + [("Layers (NCEP)", f"layer {k} global specific humidity", "g/kg", 3, layered(layer_humidity(k)))
           for k in ks]
        # Winds.
        + [("Winds", "zonal RMS 10 m eastward wind (ERA5)", "m/s", 2,
            zonal_rms("atm.wind_10m_east", "zonal_era5", "wind_10m_east_m_s"))]
        + [("Winds", f"{h} surface westerlies {p} (ERA5 10 m)", u, d, westerlies(h, p))
           for h in ("south", "north") for p, u, d in (("speed", "m/s", 2), ("latitude", "°", 1))]
        + [("Winds", f"{h} peak eastward surface stress (NCEP)", "N/m²", 3, peak_stress(h)) for h in ("south", "north")]
        + [("Winds", f"{h} trades, 10 m wind at 10–20° (ERA5)", "m/s", 2, trades(h)) for h in ("south", "north")]
        + [("Winds", f"{h} upper jet {p} (NCEP layer)", u, d,
            layered(circ(f"jet_{p}_{'m_s' if p == 'speed' else 'deg'}_{h}")))
           for h in ("south", "north") for p, u, d in (("speed", "m/s", 1), ("latitude", "°", 1))]
        + [("Winds", f"{h} upper jet {p} (NCEP 250 hPa)", u, d,
            circ(f"jet_{p}_{'m_s' if p == 'speed' else 'deg'}_{h}", f"jet_{p}_{'m_s' if p == 'speed' else 'deg'}_{h}_250hpa"))
           for h in ("south", "north") for p, u, d in (("speed", "m/s", 1), ("latitude", "°", 1))]
        + [("Winds", f"{h} lowest-layer westerlies {p} (NCEP)", u, d,
            layered(circ(f"westerlies_{p}_{'m_s' if p == 'speed' else 'deg'}_{h}")))
           for h in ("south", "north") for p, u, d in (("speed", "m/s", 1), ("latitude", "°", 1))]
        + [("Winds", f"{h} Hadley strength (NCEP)", "10⁹ kg/s", 1,
            layered(circ(f"hadley_strength_kg_s_{h}", scale=1e-9))) for h in ("south", "north")]
        + [("Winds", f"{h} Hadley edge (NCEP)", "°", 1, layered(circ(f"hadley_edge_deg_{h}")))
           for h in ("south", "north")]
        + [("Winds", "zonal RMS sea-level pressure (ERA5)", "hPa", 2,
            zonal_rms("atm.sea_level_pressure", "zonal_era5", "sea_level_pressure_hpa")),
           ("Winds", "map RMSE sea-level pressure, below 1,000 m (ERA5)", "hPa", 2,
            map_score("atm.sea_level_pressure", "era5", "sea_level_pressure_hpa", "rmse", low_cells))]
        # Water (GPCP 1991–2020).
        + [("Water (GPCP)", "global precipitation", "mm/day", 2,
            global_cells("atm.precipitation", lambda ref: ref.region("Global", "precipitation_mm_day"))),
           ("Water (GPCP)", "global evaporation (NCEP latent heat)", "mm/day", 2, evaporation),
           ("Water (GPCP)", "zonal RMS precipitation", "mm/day", 2,
            zonal_rms("atm.precipitation", "zonal_gpcp", "precipitation_mm_day")),
           ("Water (GPCP)", "map RMSE precipitation", "mm/day", 2,
            map_score("atm.precipitation", "gpcp", "precipitation_mm_day", "rmse")),
           ("Water (GPCP)", "map correlation precipitation", "", 3,
            map_score("atm.precipitation", "gpcp", "precipitation_mm_day", "corr")),
           ("Water (GPCP)", "rain within 10° of the equator", "mm/day", 2, rain_band("tropical")),
           ("Water (GPCP)", "rain at 20–30°", "mm/day", 2, rain_band("subtropical")),
           ("Water (GPCP)", "convective share of rain", "", 3, convective_share),
           ("Water (GPCP)", "rain belt, annual centroid", "°", 2, circ("rain_belt_mean_deg")),
           ("Water (GPCP)", "rain belt, furthest north", "°", 2, circ("rain_belt_north_deg")),
           ("Water (GPCP)", "rain belt, furthest south", "°", 2, circ("rain_belt_south_deg")),
           ("Water (GPCP)", "rain belt, swing", "°", 2, circ("rain_belt_swing_deg")),
           ("Water (GPCP)", "global precipitable water (NCEP)", "kg/m²", 2,
            global_cells("atm.water_vapour", lambda ref: ref.region("Global", "ncep_precipitable_water_kg_m2"))),
           ("Water (GPCP)", "zonal RMS precipitable water (NCEP)", "kg/m²", 2,
            zonal_rms("atm.water_vapour", "zonal_ncep_fluxes", "precipitable_water_kg_m2"))]
        + region_rows("Rain by region (GPCP)", "atm.precipitation", "precipitation_mm_day", "mm/day", 2,
                      [b for b in BOXES if b != "Global"])
        # Sea ice and ocean.
        + [("Sea ice (NSIDC area) and ocean", f"{h} ice area, {s}", "10⁶ km²", 2, ice(h, s))
           for h in ("north", "south") for s in ("annual", "max", "min")]
        + [("Sea ice (NSIDC area) and ocean", "zonal RMS sea temperature (ERA5, sea only)", "K", 2,
            sea_temperature_rms)]
        # Health.
        + [("Health", "energy in at the top (summary)", "W/m²", 3, toa_imbalance),
           ("Health", "largest jump across the lowest interface", "K", 2, largest_jump)]
    )


def evaluate(fn, run, ref):
    try:
        m, o = fn(run, ref)
        return float(m), float(o)
    except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError):
        return NAN, NAN


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run")
    ap.add_argument("--members", nargs="+", default=[])
    ap.add_argument("--csv")
    a = ap.parse_args()
    ref = Reference()
    run = Run(a.run)
    paths = [run.path] + [p for p in (Run(m).path for m in a.members) if p != run.path]
    members = [run] + [Run(p) for p in paths[1:]] if a.members else []
    if not same_layers(run.sigma, ref.sigma):
        def show(sigma, where):
            return f"σ = [{', '.join(f'{x:g}' for x in sigma)}]" if sigma is not None else f"not readable from {where}"
        print(f"scorecard: the run's layer set ({show(run.sigma, 'its summary.txt')}) is not the reference's "
              f"({show(ref.sigma, 'reference/earth/circulation_ncep.csv')}): no observed values on the layer rows, "
              "the NCEP-layer jets, the lowest-layer westerlies and the Hadley rows", file=sys.stderr)
    rows = []
    for heading, name, units, digits, fn in measures(run.layers):
        with np.errstate(all="ignore"):
            m, o = evaluate(fn, run, ref)
            noise = NAN
            if members:
                vals = [evaluate(fn, r, ref)[0] if r is not run else m for r in members]
                vals = [v for v in vals if math.isfinite(v)]
                noise = float(np.std(vals, ddof=1)) if len(vals) > 1 else NAN
        rows.append((heading, name, units, digits, m, o, m - o, noise))

    def fmt(x, d):
        return f"{x:.{d}f}" if math.isfinite(x) else "—"
    print(f"{run.path}: {len(run.cells['latitude_deg'])} cells, {run.layers} layers"
          + (f"; noise from {len(members)} runs" if members else ""))
    width = max(len(r[1]) for r in rows) + 2
    last = None
    for heading, name, units, d, m, o, diff, noise in rows:
        if heading != last:
            print(f"\n{heading}")
            print(f"  {'measure':{width}}{'units':>10}{'model':>11}{'observed':>11}{'diff':>10}"
                  + (f"{'noise':>9}" if members else ""))
            last = heading
        print(f"  {name:{width}}{units:>10}{fmt(m, d):>11}{fmt(o, d):>11}{fmt(diff, d):>10}"
              + (f"{fmt(noise, d):>9}" if members else ""))
    if a.csv:
        with open(a.csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["heading", "measure", "units", "model", "observed", "difference", "noise"])
            for heading, name, units, d, m, o, diff, noise in rows:
                w.writerow([heading, name, units] + [f"{x:.{d + 2}f}" if math.isfinite(x) else ""
                                                     for x in (m, o, diff, noise)])


if __name__ == "__main__":
    main()
