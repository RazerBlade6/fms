#!/usr/bin/env python3
"""Anchors the land's albedo against its year's mean wetness, outside any run of the model.

The model gives snow-free land one albedo. Observed land is brighter where it is dry. This script
measures how much, in the model's own terms:

1. The albedo: CERES EBAF-Surface's clear-sky surface albedo (shortwave up over shortwave down,
   summed over each cell's snow-free months) on its 1° grid.
2. The wetness: the model's own soil bucket (`land.soil_water_capacity` 150 kg/m², evaporating
   freely above `land.critical_wetness` 0.75 of it, in proportion to its water below), run on
   each cell with ERA5's 1991-2020 monthly rain and 2 m temperature and with a potential
   evaporation by Priestley and Taylor (1972) from CERES's net radiation at the surface. Snow
   falls at or under 0 °C and melts by a degree-day rule. The year's mean of the share of the
   potential evaporation the land supplies is the wetness (0 to 1), as
   `LandParams::wetness` defines it.
3. The fit: over all-land cells with at least three snow-free months, a ramp by least squares
   (weighted by area): one albedo at and below a lower wetness, another at and above an upper
   wetness, a straight line between.

It prints the binned curve, the fit, the deserts one by one and how the fit moves with the
choices made here, and with --out writes the binned curve as CSV.

From the repository root, with the project virtualenv (numpy, netCDF4):
    .venv/bin/python -I scripts/anchor_land_albedo.py [--out reference/earth/land_albedo_wetness.csv]
It reads data/reference/raw/CERES_EBAF-surface.nc and data/reference/cache/era5_*.npy
(scripts/fetch-reference.sh and scripts/build_prescribed_sea.py make them).
"""
import argparse
import sys

import numpy as np

CERES = "data/reference/raw/CERES_EBAF-surface.nc"
CACHE = "data/reference/cache/"
CAPACITY = 150.0  # land.soil_water_capacity, kg/m²
CRITICAL = 0.75  # land.critical_wetness
DAYS = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
LATENT = 2.45e6  # J/kg, FAO-56
DEGREE_DAY = 3.0  # kg/m² of snow melted per day and per K above freezing
SNOW_FREE_ABOVE = 5.0  # °C: a month counts as snow-free above this and with no snow in the bucket
LAND_SHARE = 0.95  # of a 1° cell, for it to count as all land
REGIONS = {  # deserts and wet forests, as boxes (south, north, west, east)
    "Sahara": (18, 30, -10, 30),
    "Arabia": (18, 28, 42, 55),
    "Inner Australia": (-30, -20, 120, 140),
    "Kalahari and Namib": (-28, -18, 15, 25),
    "Gobi and Taklamakan": (37, 45, 78, 108),
    "South-western North America": (26, 36, -116, -104),
    "Patagonia": (-50, -40, -72, -66),
    "Amazon": (-10, 0, -70, -55),
    "Congo": (-5, 5, 12, 28),
    "South-East Asia's islands": (-5, 5, 100, 118),
    "Boreal forest (Siberia)": (55, 65, 80, 120),
    "Eastern North America": (33, 45, -90, -76),
}


def ceres():
    """Calendar-month climatologies on CERES's 1° grid: clear-sky up and down, the net radiation."""
    import warnings

    import netCDF4

    # The file's valid_min and valid_max do not fit its variables' type; netCDF4 says so on every read.
    warnings.filterwarnings("ignore", message=".*valid_m(in|ax) not used.*")
    d = netCDF4.Dataset(CERES)
    lat, lon = np.array(d["lat"][:]), np.array(d["lon"][:])
    dates = netCDF4.num2date(d["time"][:], d["time"].units)
    months = np.array([date.month - 1 for date in dates])  # each record's calendar month, January 0

    def clim(name):
        x = np.ma.filled(d[name][:], np.nan).astype(float)
        return np.stack([np.nanmean(x[months == m], axis=0) for m in range(12)])

    up, down = clim("sfc_sw_up_clr_t_mon"), clim("sfc_sw_down_clr_t_mon")
    net = (clim("sfc_sw_down_all_mon") - clim("sfc_sw_up_all_mon")
           + clim("sfc_lw_down_all_mon") - clim("sfc_lw_up_all_mon"))
    return lat, lon, up, down, net


def era5_on(lat, lon):
    """ERA5's monthly 2 m temperature (°C), rain (mm/day), land share and height (m) on 1° boxes."""
    g = np.load(CACHE + "era5_grid.npz")
    elat, elon = g["lat"], g["lon"]
    if elat[0] > elat[-1]:
        flip = slice(None, None, -1)
        elat = elat[flip]
    else:
        flip = slice(None)

    def boxes(field):  # (..., 721, 1440) on 0.25° nodes -> (..., 180, 360) boxes centred on lat, lon
        f = field[..., flip, :]
        w = np.array([0.5, 1, 1, 1, 0.5]) / 4.0
        rows = sum(w[k] * f[..., k:k + 4 * 180:4, :] for k in range(5))  # nodes -90+k/4 ..
        ext = np.concatenate([rows, rows[..., :1]], axis=-1)  # wrap the longitude
        out = sum(w[k] * ext[..., k:k + 4 * 360:4] for k in range(5))  # boxes 0-1, 1-2, .. east
        return out

    t = boxes(np.load(CACHE + "era5_2t.npy")) - 273.15
    p = np.maximum(boxes(np.load(CACHE + "era5_tp.npy")) * 1000.0, 0.0)
    land = boxes(g["lsm"])
    height = boxes(g["z"]) / 9.80665
    # ERA5's boxes start at longitude 0; CERES's centres run 0.5 .. 359.5 too.
    assert abs(elat[0] + 90) < 1e-6 and abs(elon[0]) < 1e-6 and abs(lon[0] - 0.5) < 1e-6 and abs(lat[0] + 89.5) < 1e-6
    return t, p, land, height


def potential(t, net, height, alpha):
    """Priestley and Taylor's potential evaporation (mm/day) from monthly means."""
    pressure = 101.3 * ((293.0 - 0.0065 * height) / 293.0) ** 5.26  # kPa, FAO-56 eq. 7
    gamma = 0.665e-3 * pressure  # kPa/K, FAO-56 eq. 8
    es = 0.6108 * np.exp(17.27 * t / (t + 237.3))
    slope = 4098.0 * es / (t + 237.3) ** 2  # kPa/K, FAO-56 eq. 13
    return alpha * slope / (slope + gamma) * np.maximum(net, 0.0) * 86400.0 / LATENT


def bucket(t, p, pet, degree_day=DEGREE_DAY, years=40):
    """The model's bucket on monthly forcing, daily steps: the year's mean wetness and, by month,
    whether snow lay."""
    shape = t.shape[1:]
    water = np.full(shape, CRITICAL * CAPACITY)
    snow = np.zeros(shape)
    critical = CRITICAL * CAPACITY
    for year in range(years):
        mean = np.zeros(shape)
        lay = np.zeros((12,) + shape)
        before = water.copy()
        for m in range(12):
            n = int(round(DAYS[m])) if m != 1 else 28
            cold = t[m] <= 0.0
            for _ in range(n):
                snow += np.where(cold, p[m], 0.0)
                melt = np.where(cold, 0.0, np.minimum(snow, degree_day * np.maximum(t[m], 0.0)))
                snow -= melt
                water = np.minimum(water + np.where(cold, 0.0, p[m]) + melt, CAPACITY)
                wetness = np.minimum((water + snow) / critical, 1.0)
                loss = wetness * pet[m]
                from_snow = np.minimum(snow, loss)
                snow -= from_snow
                water = np.maximum(water - (loss - from_snow), 0.0)
                mean += wetness
                lay[m] += snow > 0.5
            lay[m] /= n
        mean /= 365.0
        if year > 3 and np.nanmax(np.abs(water - before)) < 0.01:
            break
    return mean, lay


def ramp_fit(w, a, weight):
    """The least-squares ramp: (albedo dry, albedo wet, lower wetness, upper wetness, rms)."""
    best = None
    grid = np.round(np.arange(0.0, 1.0001, 0.025), 3)
    sw = weight.sum()
    for lo in grid:
        for hi in grid:
            if hi < lo + 0.1:
                continue
            s = np.clip((w - lo) / (hi - lo), 0.0, 1.0)  # 0 dry .. 1 wet
            # albedo = dry + (wet - dry) s: weighted linear least squares in (dry, wet - dry)
            ms, ma = (weight * s).sum() / sw, (weight * a).sum() / sw
            var = (weight * (s - ms) ** 2).sum()
            if var <= 0:
                continue
            slope = (weight * (s - ms) * (a - ma)).sum() / var
            dry = ma - slope * ms
            rms = np.sqrt((weight * (a - dry - slope * s) ** 2).sum() / sw)
            if best is None or rms < best[4]:
                best = (dry, dry + slope, lo, hi, rms)
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", help="write the binned curve here as CSV")
    args = parser.parse_args()

    lat, lon, up, down, net = ceres()
    t, p, land, height = era5_on(lat, lon)
    area = np.cos(np.radians(lat))[:, None] * np.ones(lon.size)
    lon180 = np.where(lon > 180, lon - 360, lon)

    def analyse(alpha, degree_day=DEGREE_DAY):
        pet = potential(t, net, height, alpha)
        wet, lay = bucket(t, p, pet, degree_day)
        free = (t > SNOW_FREE_ABOVE) & (lay < 0.05) & (down > 20.0)
        months = free.sum(axis=0)
        albedo = np.where(months > 0, (up * free).sum(axis=0) / np.maximum((down * free).sum(axis=0), 1e-9), np.nan)
        ok = (land >= LAND_SHARE) & (months >= 3) & np.isfinite(albedo)
        return pet, wet, albedo, ok

    pet, wet, albedo, ok = analyse(1.26)
    w, a, wt = wet[ok], albedo[ok], area[ok]
    print(f"all-land 1° cells with three or more snow-free months: {ok.sum()} "
          f"({(area * ok).sum() / (area * (land >= LAND_SHARE)).sum():.0%} of the all-land area)")
    print(f"their mean albedo {np.average(a, weights=wt):.4f}; mean wetness {np.average(w, weights=wt):.3f}; "
          f"potential evaporation {np.average(pet.mean(axis=0)[ok], weights=wt):.2f} mm/day, "
          f"rain {np.average(p.mean(axis=0)[ok], weights=wt):.2f} mm/day")
    print()
    print("the binned curve (area-weighted): wetness from, to; share of the area; albedo mean, quartiles")
    edges = np.round(np.arange(0.0, 1.0001, 0.05), 2)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (w >= lo) & ((w < hi) | (hi == 1.0))
        if not sel.any():
            continue
        order = np.argsort(a[sel])
        cum = np.cumsum(wt[sel][order]) / wt[sel].sum()
        q = [a[sel][order][np.searchsorted(cum, x)] for x in (0.25, 0.5, 0.75)]
        row = (lo, hi, wt[sel].sum() / wt.sum(), np.average(a[sel], weights=wt[sel]), q[0], q[1], q[2])
        rows.append(row)
        print(f"  {lo:4.2f} {hi:4.2f}   {row[2]:6.1%}   {row[3]:.3f}   {q[0]:.3f} {q[1]:.3f} {q[2]:.3f}")
    print()
    dry, wetv, lo, hi, rms = ramp_fit(w, a, wt)
    print(f"the fitted ramp: albedo {dry:.3f} at and below a wetness of {lo:.3f}, {wetv:.3f} at and above {hi:.3f}; "
          f"contrast {dry - wetv:.3f}; rms {rms:.3f}")
    flat = np.sqrt(np.average((a - np.average(a, weights=wt)) ** 2, weights=wt))
    print(f"  one albedo for all of it leaves an rms of {flat:.3f}")
    print()
    print("regions: area-weighted wetness, albedo, rain and potential evaporation (mm/day), cells")
    for name, (s, n, west, east) in REGIONS.items():
        box = ok & (lat[:, None] >= s) & (lat[:, None] <= n) & (lon180[None, :] >= west) & (lon180[None, :] <= east)
        if not box.any():
            print(f"  {name:28s} no cells")
            continue
        ww = area[box]
        print(f"  {name:28s} wetness {np.average(wet[box], weights=ww):.3f}  albedo {np.average(albedo[box], weights=ww):.3f}  "
              f"rain {np.average(p.mean(axis=0)[box], weights=ww):5.2f}  potential {np.average(pet.mean(axis=0)[box], weights=ww):5.2f}  "
              f"{int(box.sum())}")
    print()
    print("how the fit moves with this script's choices")
    for label, kwargs in (("Priestley-Taylor's 1.26 (as above)", dict(alpha=1.26)),
                          ("its coefficient at 1.0", dict(alpha=1.0)),
                          ("its coefficient at 1.5", dict(alpha=1.5)),
                          ("snow melting at 1.5 kg/m² per day and K", dict(alpha=1.26, degree_day=1.5)),
                          ("snow melting at 6", dict(alpha=1.26, degree_day=6.0))):
        _, w2, a2, ok2 = analyse(**kwargs)
        d2, v2, l2, h2, r2 = ramp_fit(w2[ok2], a2[ok2], area[ok2])
        print(f"  {label:42s} dry {d2:.3f}  wet {v2:.3f}  contrast {d2 - v2:.3f}  from {l2:.3f} to {h2:.3f}  rms {r2:.3f}")

    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write("wetness_from,wetness_to,area_share,albedo_mean,albedo_q25,albedo_median,albedo_q75\n")
            for row in rows:
                f.write(f"{row[0]:.2f},{row[1]:.2f},{row[2]:.4f},{row[3]:.4f},{row[4]:.4f},{row[5]:.4f},{row[6]:.4f}\n")
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    sys.exit(main())
