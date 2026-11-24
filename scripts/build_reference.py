"""Build the committed Earth reference tables in reference/earth from the raw
files in data/reference/raw: those scripts/fetch-reference.sh downloads, plus
two that need an account (reference/earth/SOURCES.md says how to get them):
era5.grib and CERES_EBAF-4.nc. From the repository root, with the project
virtualenv (numpy, netCDF4, eccodes):
    .venv/bin/python scripts/build_reference.py
Reading ERA5 takes a few minutes. All tables use calendar months; ERA5, GPCP,
NCEP and NSIDC cover 1991–2020 and CERES 2001–2020.

It also writes the gridded monthly climatologies the scripts read (the
scorecard's maps, scripts/build_model_columns.py) to reference/earth/grids, in
the compact 16-bit form of scripts/reference_grids.py."""
import csv
import json
import os
import sys

import netCDF4
import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_prescribed_sea import FREEZING, coarsen, coarsening, era5_climatology, under_ice  # noqa: E402
import reference_grids  # noqa: E402

RAW = "data/reference/raw"
OUT = "reference/earth"
GRIDS = "reference/earth/grids"
# Steps of the committed grids' 16-bit codes (scripts/reference_grids.py).
STEP_TEMPERATURE = 0.01  # K
STEP_PRESSURE = 0.01  # hPa
STEP_FLUX = 0.02  # W/m²
STEP_PRECIPITATION = 0.002  # mm/day
YEARS = range(1991, 2021)
CERES_YEARS = range(2001, 2021)
GRAVITY = 9.80665  # ERA5's geopotential to height
# NSIDC's Arctic pole hole (million km²; user guide v4, Table 8): left out of
# the northern area, assumed fully ice-covered here, as extent assumes it.
POLE_HOLE = {y: (0.31 if y <= 2007 else 0.029) for y in YEARS}
ERA5_MONTHLY = ("skt", "2t", "msl", "10u", "10v", "tp", "ci", "sea_t")


def field(name, var):
    d = netCDF4.Dataset(f"{RAW}/{name}.nc")
    lat = np.asarray(d["lat"][:], dtype=float)
    lon = np.asarray(d["lon"][:], dtype=float)
    data = np.ma.filled(np.ma.asarray(d[var][:], dtype=float), np.nan)
    return lat, lon, data


def era5():
    """ERA5 monthly climatology, 1991–2020: {name: (12, lat, lon)}, plus the
    fixed fields as (lat, lon), and the grid. Read in one pass (and cached in
    data/reference/cache) by scripts/build_prescribed_sea.py."""
    lat, lon, clim, fixed = era5_climatology()
    return lat, lon, {k: np.asarray(clim[k]) for k in ERA5_MONTHLY}, fixed


def ceres():
    """CERES EBAF monthly climatology, 2001–2020: {name: (12, lat, lon)}."""
    d = netCDF4.Dataset(f"{RAW}/CERES_EBAF-4.nc")
    dates = netCDF4.num2date(d["time"][:], d["time"].units)
    pick = [[i for i, t in enumerate(dates) if t.year in CERES_YEARS and t.month == m]
            for m in range(1, 13)]
    if any(len(p) != len(CERES_YEARS) for p in pick):
        raise SystemExit("CERES: missing months in 2001–2020")

    def clim(var):
        a = np.ma.filled(np.ma.asarray(d[var][:], dtype=float), np.nan)
        return np.stack([a[p].mean(axis=0) for p in pick])

    solar, sw, lw = clim("solar_mon"), clim("toa_sw_all_mon"), clim("toa_lw_all_mon")
    sw_clr, lw_clr = clim("toa_sw_clr_c_mon"), clim("toa_lw_clr_c_mon")
    fields = {
        "solar": solar,
        "absorbed_shortwave": solar - sw,
        "outgoing_longwave": lw,
        "shortwave_cloud_effect": sw_clr - sw,
        "longwave_cloud_effect": lw_clr - lw,
        "cloud_fraction": clim("cldarea_total_daynight_mon") / 100,
        "reflected_shortwave": sw,
        "clear_outgoing_longwave": lw_clr,
        "clear_absorbed_shortwave": solar - sw_clr,
    }
    return np.asarray(d["lat"][:], dtype=float), np.asarray(d["lon"][:], dtype=float), fields


def band_shares(lat):
    """Area share of each grid row, with row edges midway between rows."""
    order = np.argsort(lat)
    s = np.sort(lat)
    edges = np.concatenate([[-90.0], (s[1:] + s[:-1]) / 2, [90.0]])
    share_sorted = (np.sin(np.radians(edges[1:])) - np.sin(np.radians(edges[:-1]))) / 2
    share = np.empty_like(share_sorted)
    share[order] = share_sorted
    return share


def weights(lat, lon):
    return np.repeat(band_shares(lat)[:, None] / len(lon), len(lon), axis=1)


def wrap(lon):
    return np.where(lon > 180, lon - 360, lon)


def nearest(src_lat, src_lon, src, lat, lon):
    """A source field sampled at the nearest point of another grid."""
    iy = np.abs(src_lat[None, :] - lat[:, None]).argmin(axis=1)
    ix = np.abs(((src_lon[None, :] - lon[:, None]) + 180) % 360 - 180).argmin(axis=1)
    return src[np.ix_(iy, ix)]


def region_mask(lat, lon, land, box):
    la, lo = np.meshgrid(lat, wrap(lon), indexing="ij")
    m = (la >= box["lat"][0]) & (la <= box["lat"][1]) & (lo >= box["lon"][0]) & (lo <= box["lon"][1])
    if box["surface"] == "land":
        m &= land > 0.5
    elif box["surface"] == "ocean":
        m &= land <= 0.5
    return m


def weighted(values, w, mask):
    w = np.where(mask & np.isfinite(values), w, 0.0)
    return float(np.sum(np.where(w > 0, values, 0.0) * w) / w.sum()) if w.sum() > 0 else float("nan")


def zonal_rows(lat, monthly, coarsen=None):
    """Monthly zonal means per grid row, or per `coarsen`-degree band:
    yields (month, latitude, area share, [values])."""
    share = band_shares(lat)
    if coarsen is None:
        groups = [(lat[j], [j]) for j in np.argsort(lat)]
    else:
        key = np.clip(np.floor((lat + 90) / coarsen), 0, 180 / coarsen - 1)
        groups = [(-90 + (k + 0.5) * coarsen, list(np.nonzero(key == k)[0])) for k in np.unique(key)]
    for m in range(12):
        for centre, rows in groups:
            w = share[rows]
            yield m + 1, centre, w.sum(), [float((np.nanmean(f[m, rows], axis=1) * w).sum() / w.sum())
                                           for f in monthly]


def zonal_masked(lat, monthly, mask, coarsen):
    """Monthly zonal means over the points in mask (lat, lon), per
    `coarsen`-degree band: yields (month, latitude, area share, [value])."""
    share = band_shares(lat)
    key = np.clip(np.floor((lat + 90) / coarsen), 0, 180 / coarsen - 1)
    w = share[:, None] * mask
    for m in range(12):
        for k in np.unique(key):
            rows = key == k
            ws = w[rows].sum()
            v = float((monthly[m, rows] * w[rows]).sum() / ws) if ws > 0 else float("nan")
            yield m + 1, -90 + (k + 0.5) * coarsen, share[rows].sum(), [v]


def write_zonal(path, header, rows, digits):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["month", "latitude_deg", "area_share"] + header)
        for m, lat, share, values in rows:
            w.writerow([m, f"{lat:.3f}", f"{share:.6f}"] + [f"{v:.{d}f}" for v, d in zip(values, digits)])


# --- NCEP on the model's σ layers ---------------------------------------------
KAPPA = 2 / 7
P0 = 1000.0  # hPa
SIGMA = (0.0, 0.125, 0.25, 0.4, 0.6, 0.85, 1.0)  # the model's layer interfaces, top to bottom
LAYERS = len(SIGMA) - 1
# The Hadley cell is read from the streamfunction at the interior interface
# nearest σ = 0.5, ties to the upper one, as the model does
# (crates/atmos/src/circulation.rs, Overturning::nearest_row).
HADLEY_ROW = min(range(LAYERS - 1), key=lambda i: abs(SIGMA[i + 1] - 0.5))
HADLEY_SIGMA = SIGMA[HADLEY_ROW + 1]
EARTH_RADIUS = 6.371e6
# NCEP has no humidity above 300 hPa. Above it the humidity is extended
# (extended_humidity): the 300 hPa relative humidity carried up through NCEP's
# temperatures at EXTEND_LEVELS, linear in pressure between levels, nothing
# above EXTEND_TOP.
HUMIDITY_TOP = 300.0  # hPa: NCEP's top humidity level
EXTEND_LEVELS = (100.0, 150.0, 200.0, 250.0)  # hPa: NCEP temperature levels the extension uses
EXTEND_TOP = EXTEND_LEVELS[0]  # hPa: the extended humidity stops here
EPSILON = 0.622


def ncep_p(var):
    """A pressure-level NCEP field as (levels ascending in hPa, (12, levels, lat, lon))."""
    d = netCDF4.Dataset(f"{RAW}/ncep_p_{var}.nc")
    lev = np.asarray(d["level"][:], dtype=float)
    data = np.ma.filled(np.ma.asarray(d[var][:], dtype=float), np.nan)
    order = np.argsort(lev)
    return lev[order], data[:, order]


def saturation_pressure(t):
    """The model's (crates/atmos/src/radiation.rs): Magnus over water at or
    above 0 °C, over ice below (Pa), of a temperature in K."""
    c = t - 273.15
    return np.where(c >= 0, 610.94 * np.exp(17.625 * c / (c + 243.04)),
                    611.21 * np.exp(22.587 * c / (c + 273.86)))


def specific_humidity(e, p):
    """Specific humidity (kg/kg) of vapour pressure e at pressure p (both Pa)."""
    e = np.minimum(e, 0.25 * p)
    return EPSILON * e / (p - (1 - EPSILON) * e)


def ncep_shum():
    """NCEP's specific humidity in kg/kg: (levels ascending in hPa, (12, levels, lat, lon))."""
    lev, q = ncep_p("shum")
    units = netCDF4.Dataset(f"{RAW}/ncep_p_shum.nc")["shum"].units
    if units != "grams/kg":
        raise SystemExit(f"NCEP shum: expected grams/kg, found {units}")
    return lev, q / 1000.0


def extended_humidity(tlev, t, qlev, q):
    """The specific humidity profile extended above NCEP's top humidity level
    (HUMIDITY_TOP, 300 hPa): its relative humidity there, RH = q(300) /
    q_sat(T(300), 300 hPa) by the model's Magnus formulas (over ice below
    0 °C), carried up through NCEP's temperatures at EXTEND_LEVELS. With
    `cumulative`'s 'zero' top it is linear in pressure between the levels and
    nothing above EXTEND_TOP. t (K) on the levels tlev, q (kg/kg) on qlev, both
    ascending in hPa with the months first: (levels, profile (12, levels, …),
    RH at 300 hPa (12, …))."""
    if qlev[0] != HUMIDITY_TOP:
        raise SystemExit(f"NCEP humidity: expected the top level at {HUMIDITY_TOP} hPa, found {qlev[0]}")
    at = {p: t[:, list(tlev).index(p)] for p in (HUMIDITY_TOP,) + EXTEND_LEVELS}
    rh = q[:, 0] / specific_humidity(saturation_pressure(at[HUMIDITY_TOP]), HUMIDITY_TOP * 100)
    up = list(EXTEND_LEVELS)
    levels = np.array(up + list(qlev))
    profile = np.concatenate([np.stack([rh * specific_humidity(saturation_pressure(at[p]), p * 100) for p in up], 1),
                              q], 1)
    return levels, profile, rh


def extended_relative_humidity(rlev, r):
    """NCEP's relative humidity r on rlev (ascending in hPa, months first) with
    its HUMIDITY_TOP value carried up unchanged to EXTEND_TOP (through
    EXTEND_LEVELS) and nothing above: (levels, profile)."""
    if rlev[0] != HUMIDITY_TOP:
        raise SystemExit(f"NCEP rhum: expected the top level at {HUMIDITY_TOP} hPa, found {rlev[0]}")
    up = list(EXTEND_LEVELS)
    return (np.array(up + list(rlev)),
            np.concatenate([np.repeat(r[:, :1], len(up), axis=1), r], 1))


def cumulative(lev, v, p, top):
    """G(p) = ∫₀ᵖ v dp' for a profile linear in pressure between the levels
    `lev` (ascending) with values v (12, L, …), at pressures p (12, …). Above
    the first level: 'const' holds its value, 'theta' holds its temperature
    (θ ∝ p^-κ), 'zero' is zero."""
    dp = np.diff(lev)
    first = {"const": v[:, 0] * lev[0], "theta": v[:, 0] * lev[0] / (1 - KAPPA), "zero": 0 * v[:, 0]}[top]
    nodes = np.concatenate([first[:, None], first[:, None] + np.cumsum((v[:, 1:] + v[:, :-1]) / 2
                                                                      * dp[None, :, None, None], axis=1)], 1)
    i = np.clip(np.searchsorted(lev, p, side="right") - 1, 0, len(lev) - 2)
    take = lambda a, k: np.take_along_axis(a, k[:, None], 1)[:, 0]  # noqa: E731
    x = p - lev[i]
    vi, vj = take(v, i), take(v, i + 1)
    g = take(nodes, i) + vi * x + (vj - vi) * x**2 / (2 * dp[i])
    above = {"const": v[:, 0] * p,
             "theta": v[:, 0] * lev[0] / (1 - KAPPA) * (np.maximum(p, 0) / lev[0]) ** (1 - KAPPA),
             "zero": 0 * p}[top]
    return np.where(p < lev[0], above, g)


def layer_means(lev, v, ps, top, sigma=SIGMA):
    """Mass-weighted means over the σ layers with interfaces `sigma` (0 to 1,
    top down; the model's, SIGMA, by default) of a profile linear in pressure
    between levels, levels below the surface left out and the lowest level
    above it held down to the surface: (layers, 12, lat, lon)."""
    below = np.where(lev[None, :, None, None] <= ps[:, None], np.arange(len(lev))[None, :, None, None], -1).max(1)
    pl = lev[below]
    vl = np.take_along_axis(v, below[:, None], 1)[:, 0]
    out = []
    for st, sb in zip(sigma[:-1], sigma[1:]):
        a, b = st * ps, sb * ps
        integral = cumulative(lev, v, np.minimum(b, pl), top) - cumulative(lev, v, np.minimum(a, pl), top) \
            + vl * (np.maximum(b, pl) - np.maximum(a, pl))
        out.append(integral / (b - a))
    return np.stack(out)


def ncep_layers():
    """NCEP's monthly fields on the model's σ layers (SIGMA): lat, lon, surface
    pressure (12, lat, lon) and {name: (layers, 12, lat, lon)}. The humidities
    are extended above 300 hPa, where NCEP has none: the specific humidity by
    extended_humidity (g/kg), the relative humidity (a fraction) with its
    300 hPa value carried up unchanged to 100 hPa; nothing above 100 hPa."""
    d = netCDF4.Dataset(f"{RAW}/ncep_pres.nc")
    lat, lon = np.asarray(d["lat"][:], dtype=float), np.asarray(d["lon"][:], dtype=float)
    ps = np.ma.filled(np.ma.asarray(d["pres"][:], dtype=float), np.nan)  # hPa
    tlev, t = ncep_p("air")
    theta = (t + 273.15) * (P0 / tlev[None, :, None, None]) ** KAPPA
    out = {"potential_temperature": layer_means(tlev, theta, ps, "theta"),
           "temperature_mass_mean": layer_means(tlev, t + 273.15, ps, "const")}
    exner = []
    for st, sb in zip(SIGMA[:-1], SIGMA[1:]):
        pt, pb = st * ps, sb * ps
        exner.append((pb ** (KAPPA + 1) - pt ** (KAPPA + 1)) / ((KAPPA + 1) * (pb - pt)) / P0**KAPPA)
    out["temperature"] = out["potential_temperature"] * np.stack(exner)
    for name, var in (("wind_east", "uwnd"), ("wind_north", "vwnd")):
        lev, v = ncep_p(var)
        out[name] = layer_means(lev, v, ps, "const")
    qlev, q = ncep_shum()
    elev, eq, _ = extended_humidity(tlev, t + 273.15, qlev, q)
    out["specific_humidity"] = layer_means(elev, eq * 1000.0, ps, "zero")
    rlev, r = ncep_p("rhum")
    elev, er = extended_relative_humidity(rlev, r * 0.01)
    out["relative_humidity"] = layer_means(elev, er, ps, "zero")
    return lat, lon, ps, out


def peaks(lat, u, floor):
    """Maxima of a westerly profile at least `floor` m/s and 15% of its
    strongest westerly above their surroundings (the lower of the minima on
    each side out to higher ground), refined by a parabola: [(speed, lat)]."""
    order = np.argsort(lat)
    x, y = lat[order], u[order]
    need = max(floor, 0.15 * max(y.max(), 0))
    found = []
    for k in range(1, len(y) - 1):
        if not (y[k] > 0 and y[k] >= y[k - 1] and y[k] > y[k + 1]):
            continue
        left = right = y[k]
        for j in range(k - 1, -1, -1):
            if y[j] > y[k]:
                break
            left = min(left, y[j])
        for j in range(k + 1, len(y)):
            if y[j] > y[k]:
                break
            right = min(right, y[j])
        if y[k] - max(left, right) < need:
            continue
        a, b, c = y[k - 1], y[k], y[k + 1]
        den = a - 2 * b + c
        off = 0.5 * (a - c) / den if den != 0 else 0.0
        found.append((b - 0.25 * (a - c) * off, x[k] + off * (x[k + 1] - x[k - 1]) / 2))
    return found


def cells(lat, psi):
    """Overturning cells of a streamfunction profile (lat ascending): runs of
    one sign with edges at the zero crossings; runs under 3% of the largest
    value dropped and same-sign neighbours joined: [(south edge, north edge,
    extreme value, its latitude)]."""
    biggest = np.abs(psi).max()
    runs = []
    k = 0
    while k < len(psi):
        if psi[k] == 0:
            k += 1
            continue
        j = k
        while j + 1 < len(psi) and np.sign(psi[j + 1]) == np.sign(psi[k]):
            j += 1
        runs.append([k, j])
        k = j + 1
    runs = [r for r in runs if np.abs(psi[r[0]:r[1] + 1]).max() >= 0.03 * biggest]
    joined = []
    for r in runs:
        if joined and np.sign(psi[joined[-1][0]]) == np.sign(psi[r[0]]):
            joined[-1][1] = r[1]
        else:
            joined.append(r)

    def crossing(i, j):  # zero between rows i and j
        if i < 0 or j >= len(psi):
            return lat[max(min(i, j), 0)] if i < 0 else lat[-1]
        if psi[i] == psi[j]:
            return (lat[i] + lat[j]) / 2
        return lat[i] + (lat[j] - lat[i]) * psi[i] / (psi[i] - psi[j])

    out = []
    for a, b in joined:
        seg = psi[a:b + 1]
        m = a + int(np.abs(seg).argmax())
        south = -90.0 if a == 0 else crossing(a - 1, a)
        north = 90.0 if b == len(psi) - 1 else crossing(b, b + 1)
        out.append((south, north, psi[m], lat[m]))
    return out


def gpcp_rain_belt(lat, monthly_profiles):
    """The rain belt's centroid Σ φ P cos φ / Σ P cos φ over bands centred
    within 20° of the equator, for each profile (…, lat)."""
    sel = np.abs(lat) < 20
    w = np.cos(np.radians(lat[sel]))
    p = monthly_profiles[..., sel]
    return (p * w * lat[sel]).sum(-1) / (p * w).sum(-1)


def at_model_months(series):
    """Calendar-month values (12, …) interpolated cyclically to the model's
    mid-months, as scripts/compare_earth.py does."""
    out = []
    for m in range(12):
        day = (79.0 + (m + 0.5) * 365.2422 / 12) % 365.2422
        x = day / (365.2422 / 12) - 0.5
        k = int(np.floor(x))
        t = x - k
        out.append((1 - t) * series[k % 12] + t * series[(k + 1) % 12])
    return np.stack(out)


def circulation_ncep(lat, ps, layers, glat, gpcp):
    """measure → value, from NCEP's layer means and GPCP (see SOURCES.md),
    led by the layer set: sigma_interface_1 … (the interior interfaces, top
    down) and hadley_sigma."""
    out = {f"sigma_interface_{i}": s for i, s in enumerate(SIGMA[1:-1], 1)}
    out["hadley_sigma"] = HADLEY_SIGMA
    # Northward mass flux of the layers above HADLEY_SIGMA per unit length,
    # zonally integrated, summed from the top.
    flux = sum(layers["wind_north"][k] * (SIGMA[k + 1] - SIGMA[k]) * ps * 100 for k in range(HADLEY_ROW + 1))
    psi = (2 * np.pi * EARTH_RADIUS * np.cos(np.radians(lat))[None, :] / GRAVITY
           * np.nanmean(flux, axis=2)).mean(0)
    order = np.argsort(lat)
    la, ps_ = lat[order], psi[order]
    found = cells(la, ps_)
    for hemi, sign in (("south", -1), ("north", 1)):
        mine = [c for c in found if np.sign(c[3]) == sign or (c[3] == 0 and sign > 0)]
        direct = [c for c in mine if np.sign(c[2]) == sign]
        out[f"cells_{hemi}"] = len(mine)
        if direct:
            h = max(direct, key=lambda c: abs(c[2]))
            out[f"hadley_strength_kg_s_{hemi}"] = h[2]
            out[f"hadley_latitude_deg_{hemi}"] = h[3]
            out[f"hadley_edge_deg_{hemi}"] = h[0] if sign < 0 else h[1]
    # Jets: the layer holding 250 hPa at a standard surface pressure (1013.25 hPa);
    # westerlies: the bottom layer.
    jet_layer = int(np.searchsorted(SIGMA, 250 / 1013.25)) - 1
    for name, layer, floor in (("jet", jet_layer, 2.0), ("westerlies", LAYERS - 1, 1.0)):
        u = np.nanmean(layers["wind_east"][layer], axis=2).mean(0)
        for hemi, sign in (("south", -1), ("north", 1)):
            side = np.sign(lat) == sign
            p = peaks(lat[side], u[side], floor)
            key = "jets" if name == "jet" else "westerly_belts"
            out[f"{key}_{hemi}"] = len(p)
            if p:
                speed, where = max(p)
                sp = "jet_speed_m_s" if name == "jet" else "westerlies_speed_m_s"
                lt = "jet_latitude_deg" if name == "jet" else "westerlies_latitude_deg"
                out[f"{sp}_{hemi}"], out[f"{lt}_{hemi}"] = speed, where
    out["jet_layer"] = jet_layer + 1
    # For scale: the same jets on NCEP's own 200 and 250 hPa levels (the layer
    # mean above also takes in the stratosphere's winds).
    lev, uwnd = ncep_p("uwnd")
    for level in (200, 250):
        u = np.nanmean(uwnd[:, list(lev).index(level)], axis=2).mean(0)
        for hemi, sign in (("south", -1), ("north", 1)):
            side = np.sign(lat) == sign
            p = peaks(lat[side], u[side], 2.0)
            if p:
                speed, where = max(p)
                out[f"jet_speed_m_s_{hemi}_{level}hpa"], out[f"jet_latitude_deg_{hemi}_{level}hpa"] = speed, where
    # Rain belt from GPCP, at the model's months (from the March equinox) and by calendar month.
    zonal = np.nanmean(gpcp, axis=2)  # (12, lat)
    model = at_model_months(zonal)
    for tag, prof in (("", model), ("_calendar", zonal)):
        c = gpcp_rain_belt(glat, prof)
        if not tag:
            out["rain_belt_mean_deg"] = float(gpcp_rain_belt(glat, prof.mean(0)))
        out[f"rain_belt_north_deg{tag}"], out[f"rain_belt_north_month{tag}"] = c.max(), int(c.argmax()) + 1
        out[f"rain_belt_south_deg{tag}"], out[f"rain_belt_south_month{tag}"] = c.min(), int(c.argmin()) + 1
        out[f"rain_belt_swing_deg{tag}"] = c.max() - c.min()
    return out, la, ps_


def save_grid(name, lat, lon, land, **fields):
    """A compact gridded reference: fields given as name=(values, step)."""
    reference_grids.save(f"{GRIDS}/{name}.npz", {"lat": lat, "lon": lon, "land": land}, fields)


def main():
    regions = {k: v for k, v in json.load(open(f"{OUT}/regions.json")).items() if not k.startswith("_")}

    print("reading ERA5 ...", flush=True)
    elat, elon, e, efixed = era5()
    eland, eheight = efixed["lsm"], efixed["z"] / GRAVITY
    clat, clon, c = ceres()
    nlat, nlon, nskt = field("ncep_skt", "skt")
    nskt = nskt + 273.15  # degC to K
    _, _, nland = field("ncep_land", "land")
    nland = nland[0]
    glat, glon, pr = field("gpcp_precip", "precip")
    g_land = nearest(elat, elon, eland, glat, glon)
    c_land = nearest(elat, elon, eland, clat, clon)

    esea = eland < 0.5
    # Sea temperature as in the prescribed sea, at ERA5's own points: the open
    # water's value where there is no ice, nearer freezing with ice (points with
    # no ice value count as ice-free).
    e["sea_t"] = under_ice(e["sea_t"], e["ci"])
    sea_t = np.where(esea, e["sea_t"], 0.0)
    write_zonal(f"{OUT}/zonal_era5.csv",
                ["skin_temperature_k", "air_2m_k", "sea_level_pressure_hpa", "wind_10m_east_m_s",
                 "wind_10m_north_m_s", "precipitation_mm_day", "sea_temperature_k"],
                (a[:3] + (a[3] + b[3],) for a, b in zip(
                    zonal_rows(elat, [e["skt"], e["2t"], e["msl"] / 100, e["10u"], e["10v"], e["tp"] * 1000],
                               coarsen=1.0),
                    zonal_masked(elat, sea_t, esea, 1.0))),
                [3, 3, 2, 3, 3, 4, 3])
    write_zonal(f"{OUT}/zonal_gpcp.csv", ["precipitation_mm_day"], zonal_rows(glat, [pr]), [4])
    ckeys = ["solar", "absorbed_shortwave", "outgoing_longwave", "shortwave_cloud_effect",
             "longwave_cloud_effect", "cloud_fraction"]
    ckeys_clear = ["clear_outgoing_longwave", "clear_absorbed_shortwave"]
    write_zonal(f"{OUT}/zonal_ceres.csv", ckeys + ckeys_clear,
                zonal_rows(clat, [c[k] for k in ckeys + ckeys_clear]), [2, 2, 2, 2, 2, 4, 2, 2])

    # NCEP surface fluxes on their Gaussian grid. NCEP's heat fluxes are positive
    # upward; its momentum flux is the stress on the atmosphere (westward under
    # the southern westerlies), so the stress on the surface is its negative.
    flux = {"latent_heat": field("ncep_lhtfl", "lhtfl")[2], "sensible_heat": field("ncep_shtfl", "shtfl")[2],
            "surface_stress_east": -field("ncep_uflx", "uflx")[2],
            "surface_stress_north": -field("ncep_vflx", "vflx")[2],
            "downward_longwave": field("ncep_dlwrf", "dlwrf")[2],
            "downward_shortwave": field("ncep_dswrf", "dswrf")[2],
            "upward_longwave": field("ncep_ulwrf", "ulwrf")[2],
            "upward_shortwave": field("ncep_uswrf", "uswrf")[2],
            "clear_downward_longwave": field("ncep_csdlf", "csdlf")[2]}
    wlat, wlon, pw = field("ncep_pr_wtr", "pr_wtr")
    w_land = nearest(elat, elon, eland, wlat, wlon)
    fkeys = list(flux)
    frows = list(zonal_rows(nlat, [flux[k] for k in fkeys]))
    pw_zonal = np.nanmean(pw, axis=2)  # (12, lat) on 2.5°, to the Gaussian rows
    order = np.argsort(wlat)
    frows = [(m, la, sh, v + [float(np.interp(la, wlat[order], pw_zonal[m - 1, order]))])
             for m, la, sh, v in frows]
    write_zonal(f"{OUT}/zonal_ncep_fluxes.csv",
                [f"{k}_n_m2" if "stress" in k else f"{k}_w_m2" for k in fkeys] + ["precipitable_water_kg_m2"],
                frows, [2, 2, 4, 4, 2, 2, 2, 2, 2, 3])

    # NCEP on the model's σ layers.
    print("NCEP layers ...", flush=True)
    llat, llon, lps, layers = ncep_layers()
    lkeys = [("temperature", "temperature_k", 3), ("wind_east", "wind_east_m_s", 3),
             ("wind_north", "wind_north_m_s", 4), ("specific_humidity", "specific_humidity_g_kg", 4),
             ("relative_humidity", "relative_humidity", 4),
             ("temperature_mass_mean", "temperature_mass_mean_k", 3)]
    per_layer = [list(zonal_rows(llat, [layers[k][layer] for k, _, _ in lkeys])) for layer in range(LAYERS)]
    with open(f"{OUT}/zonal_ncep_layers.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["month", "latitude_deg", "area_share", "layer"] + [h for _, h, _ in lkeys])
        for rows in zip(*per_layer):
            for layer, (m, lat, share, values) in enumerate(rows):
                w.writerow([m, f"{lat:.3f}", f"{share:.6f}", layer + 1]
                           + [f"{v:.{d}f}" for v, (_, _, d) in zip(values, lkeys)])
    circ, psi_lat, psi = circulation_ncep(llat, lps, layers, glat, pr)
    with open(f"{OUT}/circulation_ncep.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["measure", "value"])
        for k, v in circ.items():
            w.writerow([k, v if isinstance(v, (int, np.integer)) else f"{float(v):.6g}"])
    gm = band_shares(llat)
    for k in ("temperature", "wind_east", "specific_humidity"):
        print(k, "global means by layer:",
              [round(float((np.nanmean(layers[k][i].mean(0), axis=1) * gm).sum()), 3) for i in range(LAYERS)])

    ew, nw, gw, cw = weights(elat, elon), weights(nlat, nlon), weights(glat, glon), weights(clat, clon)
    pww = weights(wlat, wlon)
    annual = {k: v.mean(axis=0) for k, v in c.items()}
    with open(f"{OUT}/regions.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["region", "skin_temperature_k", "air_2m_k", "height_m", "ncep_skin_temperature_k",
                    "precipitation_mm_day", "solar", "absorbed_shortwave", "outgoing_longwave",
                    "shortwave_cloud_effect", "longwave_cloud_effect", "cloud_fraction", "albedo",
                    "area_share", "sea_level_pressure_hpa", "era5_precipitation_mm_day"]
                   + [f"ncep_{k}_n_m2" if "stress" in k else f"ncep_{k}_w_m2" for k in fkeys]
                   + ["ncep_precipitable_water_kg_m2"])
        for name, box in regions.items():
            em = region_mask(elat, elon, eland, box)
            cm = region_mask(clat, clon, c_land, box)
            rad = {k: weighted(annual[k], cw, cm) for k in annual}
            w.writerow([name,
                        f"{weighted(e['skt'].mean(axis=0), ew, em):.2f}",
                        f"{weighted(e['2t'].mean(axis=0), ew, em):.2f}",
                        f"{weighted(eheight, ew, em):.0f}",
                        f"{weighted(nskt.mean(axis=0), nw, region_mask(nlat, nlon, nland, box)):.2f}",
                        f"{weighted(pr.mean(axis=0), gw, region_mask(glat, glon, g_land, box)):.3f}"]
                       + [f"{rad[k]:.2f}" for k in ckeys[:-1]]
                       + [f"{rad['cloud_fraction']:.3f}", f"{rad['reflected_shortwave'] / rad['solar']:.4f}",
                          f"{float(ew[em].sum()):.5f}"]
                       + [f"{weighted(e['msl'].mean(axis=0) / 100, ew, em):.2f}",
                          f"{weighted(e['tp'].mean(axis=0) * 1000, ew, em):.3f}"]
                       + [f"{weighted(flux[k].mean(axis=0), nw, region_mask(nlat, nlon, nland, box)):.{4 if 'stress' in k else 2}f}"
                          for k in fkeys]
                       + [f"{weighted(pw.mean(axis=0), pww, region_mask(wlat, wlon, w_land, box)):.2f}"])

    ice = {}
    for h in "NS":
        for m in range(1, 13):
            rows = list(csv.reader(open(f"{RAW}/nsidc_{h}_{m:02d}.csv")))[1:]
            rows = [[x.strip() for x in r] for r in rows if r and int(r[0]) in YEARS]
            extent = [float(r[4]) for r in rows]
            area = [float(r[5]) + (POLE_HOLE[int(r[0])] if h == "N" else 0.0) for r in rows]
            if len(rows) != len(YEARS) or min(extent + area) < 0:
                raise SystemExit(f"NSIDC {h} month {m}: missing years in 1991–2020")
            ice[h, m] = (sum(area) / len(area), sum(extent) / len(extent))
    with open(f"{OUT}/sea_ice.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["month", "north_area", "north_extent", "south_area", "south_extent"])
        for m in range(1, 13):
            w.writerow([m] + [f"{v:.2f}" for h in "NS" for v in ice[h, m]])

    # Gridded monthly climatologies (calendar months), only the fields some
    # script reads: the scorecard's maps (scripts/scorecard.py) and the
    # reference longwave of scripts/build_model_columns.py.
    print("grids ...", flush=True)
    wl, wo = coarsening(elat, elon)
    g1lat, g1lon = -90 + np.arange(180) + 0.5, -180 + np.arange(360) + 0.5
    allpts = np.ones_like(eland, dtype=bool)
    one = {k: coarsen(wl, wo, e[k], allpts)[0] for k in ("skt", "msl")}
    land1 = coarsen(wl, wo, eland, allpts)[0]
    save_grid("era5", g1lat, g1lon, land1 > 0.5, skin_temperature_k=(one["skt"], STEP_TEMPERATURE),
              sea_level_pressure_hpa=(one["msl"] / 100, STEP_PRESSURE))
    save_grid("ceres", clat, clon, c_land > 0.5,
              **{k: (c[k], STEP_FLUX) for k in ("absorbed_shortwave", "outgoing_longwave", "clear_outgoing_longwave",
                                                "shortwave_cloud_effect", "longwave_cloud_effect")})
    save_grid("gpcp", glat, glon, g_land > 0.5, precipitation_mm_day=(pr, STEP_PRECIPITATION))
    save_grid("ncep_fluxes", nlat, nlon, nland > 0.5,
              **{f"{k}_w_m2": (flux[k], STEP_FLUX)
                 for k in ("latent_heat", "downward_longwave", "clear_downward_longwave")})
    print("wrote", ", ".join(f"{OUT}/{n}" for n in
                             ["zonal_era5.csv", "zonal_gpcp.csv", "zonal_ceres.csv", "regions.csv", "sea_ice.csv",
                              "zonal_ncep_fluxes.csv", "zonal_ncep_layers.csv", "circulation_ncep.csv"]),
          "and", GRIDS)


if __name__ == "__main__":
    main()
