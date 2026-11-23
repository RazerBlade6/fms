"""Build the prescribed sea for the model from ERA5's monthly means in
data/reference/raw/era5.grib: the committed compact copy,
reference/earth/prescribed_sea.npz, and from it the file the model reads,
data/reference/prescribed_sea.bin (gitignored). From the repository root,
with the project virtualenv (numpy, eccodes):
    .venv/bin/python -I scripts/build_prescribed_sea.py [--out FILE]
    .venv/bin/python -I scripts/build_prescribed_sea.py --from-reference [--out FILE]
The second rebuilds the .bin from the committed copy alone, with no raw data.
The .bin is always written from the compact copy, never from the raw data
directly, so the model's sea is a function of the committed file only; both
ways give the same bytes. --out (default data/reference/prescribed_sea.bin)
names the .bin.

Sea temperature starts as max(skin temperature, 271.35 K) at ERA5's sea points
(land–sea mask < 0.5): skin temperature over open water is the SST to a few
tenths of a kelvin. Ice cover is ERA5's sea-ice fraction. Both are 1991–2020
means by calendar month, averaged onto a 1° grid from the sea points only
(area-weighted), with land points filled from the nearest sea point. Where
there is ice the skin is the ice's surface, so the water under and among it is
put near freezing: 271.35 + (1 − ice) × (that value − 271.35), on the 1°
calendar-month climatology.

Time axis: 12 slices, each a twelfth of the model year, slice s centred
(s + 0.5)/12 of a year after the March equinox (day 79.0). The calendar-month
means become a daily series that keeps each month's mean (the mid-month values
of Taylor, Williamson & Zwiers 2000, linear in between, true month lengths of a
365-day year), which is averaged over each slice; the slice-centre values are
then those whose cyclic linear interpolation has those slice means (slice mean
= 1/8 previous + 3/4 own + 1/8 next). Finally clipped to temperature ≥ 271.35 K
and ice 0…1.

Compact copy (scripts/reference_grids.py): `sea_temperature_k` as 16-bit codes
in steps of 0.01 K and `ice_cover` in steps of 0.0001, (slice, lat, lon), with
the grid's `lat` and `lon`. The .bin holds its decoded values, clipped again
to temperature ≥ 271.35 K and ice 0…1 against rounding, as float32.

File: one ASCII line "FMSSEA 1 180 360 12\\n", then little-endian float32 sea
temperature (K) as slice × lat × lon in C order (lat_j = −90 + (j + 0.5), south
to north; lon_i = −180 + (i + 0.5)), then the ice cover (0–1) likewise.

The one pass over the GRIB also caches every ERA5 field's 0.25° monthly
climatology in data/reference/cache/ for scripts/build_reference.py."""
import argparse
import csv
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_grids  # noqa: E402

RAW = "data/reference/raw"
CACHE = "data/reference/cache"
OUT = "data/reference/prescribed_sea.bin"
COMPACT = "reference/earth/prescribed_sea.npz"
STEP_TEMPERATURE = 0.01  # K
STEP_ICE = 0.0001
YEARS = range(1991, 2021)
FREEZING = 271.35  # K, sea water
MONTHLY = ("skt", "2t", "msl", "10u", "10v", "tp", "ci")
FIXED = ("z", "lsm")
EQUINOX_DAY = 79.0
YEAR = 365.2422
MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=float)
EARTH_AREA = 4 * np.pi * 6371.0**2 / 1e6  # million km²


def era5_climatology():
    """ERA5 1991–2020 monthly climatology at 0.25°: (lat, lon, {name: (12, lat,
    lon)}, {fixed name: (lat, lon)}). Read from the cache, or built from the
    GRIB in one pass and cached. `sea_t` is the mean of max(skt, 271.35); `ci`
    is NaN where ERA5 has no ice value (land)."""
    names = MONTHLY + ("sea_t",)
    paths = {n: f"{CACHE}/era5_{n}.npy" for n in names}
    grid = f"{CACHE}/era5_grid.npz"
    if os.path.exists(grid) and all(os.path.exists(p) for p in paths.values()):
        g = np.load(grid)
        return g["lat"], g["lon"], {n: np.load(paths[n], mmap_mode="r") for n in names}, \
            {k: g[k] for k in FIXED}
    import eccodes
    sums, counts, fixed = {}, {}, {}
    ci_count = None
    lat = lon = None
    print("reading ERA5 (a few minutes) ...", flush=True)
    with open(f"{RAW}/era5.grib", "rb") as f:
        while True:
            h = eccodes.codes_grib_new_from_file(f)
            if h is None:
                break
            try:
                name = eccodes.codes_get(h, "shortName")
                date = eccodes.codes_get(h, "validityDate")
                year, month = date // 10000, date // 100 % 100
                if year not in YEARS or name not in MONTHLY + FIXED:
                    continue
                if name in FIXED and name in fixed:
                    continue
                if lat is None:
                    ni, nj = eccodes.codes_get(h, "Ni"), eccodes.codes_get(h, "Nj")
                    lat0 = eccodes.codes_get(h, "latitudeOfFirstGridPointInDegrees")
                    step = eccodes.codes_get(h, "jDirectionIncrementInDegrees")
                    lat = lat0 - step * np.arange(nj)
                    lon = eccodes.codes_get(h, "longitudeOfFirstGridPointInDegrees") \
                        + eccodes.codes_get(h, "iDirectionIncrementInDegrees") * np.arange(ni)
                values = eccodes.codes_get_values(h).reshape(len(lat), len(lon))
                if name in FIXED:
                    fixed[name] = values
                    continue
                if name not in sums:
                    sums[name] = np.zeros((12, len(lat), len(lon)))
                    counts[name] = np.zeros(12)
                if name == "ci":
                    missing = eccodes.codes_get(h, "missingValue")
                    ok = values != missing
                    if ci_count is None:
                        ci_count = np.zeros((12, len(lat), len(lon)), dtype=np.int16)
                    sums[name][month - 1] += np.where(ok, values, 0.0)
                    ci_count[month - 1] += ok
                else:
                    sums[name][month - 1] += values
                if name == "skt":
                    if "sea_t" not in sums:
                        sums["sea_t"] = np.zeros((12, len(lat), len(lon)))
                        counts["sea_t"] = np.zeros(12)
                    sums["sea_t"][month - 1] += np.maximum(values, FREEZING)
                    counts["sea_t"][month - 1] += 1
                counts[name][month - 1] += 1
            finally:
                eccodes.codes_release(h)
    for name in names:
        if not (counts[name] == len(YEARS)).all():
            raise SystemExit(f"ERA5 {name}: expected {len(YEARS)} years per month, got {counts[name]}")
    os.makedirs(CACHE, exist_ok=True)
    clim = {}
    for name in names:
        if name == "ci":
            with np.errstate(invalid="ignore", divide="ignore"):
                c = np.where(ci_count > 0, sums[name] / np.maximum(ci_count, 1), np.nan)
        else:
            c = sums[name] / counts[name][:, None, None]
        np.save(paths[name], c)
        clim[name] = c
        del sums[name]
    np.savez(grid, lat=lat, lon=lon, **fixed)
    return lat, lon, clim, fixed


def under_ice(sea_t, ice):
    """Sea temperature with ice: freezing + (1 − ice) × (max(skt, freezing) − freezing)."""
    return FREEZING + (1 - np.nan_to_num(np.clip(ice, 0, 1))) * (sea_t - FREEZING)


def overlap(lo_a, hi_a, lo_b, hi_b):
    return np.clip(np.minimum(hi_a[:, None], hi_b[None, :]) - np.maximum(lo_a[:, None], lo_b[None, :]), 0, None)


def coarsening(lat, lon, step=1.0):
    """Area-overlap weights from a regular fine grid (cell-centred at lat, lon)
    to a `step`-degree cell-centred grid: (wlat (nj, len(lat)), wlon (ni,
    len(lon))), so that sum(w f) / sum(w) is the area mean."""
    d_lat = abs(lat[1] - lat[0]) / 2
    d_lon = abs(lon[1] - lon[0]) / 2
    nj, ni = int(round(180 / step)), int(round(360 / step))
    edges = -90 + step * np.arange(nj + 1)
    s = np.sin(np.radians(edges))
    flo = np.sin(np.radians(np.clip(lat - d_lat, -90, 90)))
    fhi = np.sin(np.radians(np.clip(lat + d_lat, -90, 90)))
    wlat = overlap(s[:-1], s[1:], flo, fhi)
    x = (lon + 180) % 360 - 180
    clo = -180 + step * np.arange(ni)
    wlon = sum(overlap(clo, clo + step, x - d_lon + k, x + d_lon + k) for k in (-360, 0, 360))
    return wlat, wlon


def coarsen(wlat, wlon, field, mask):
    """Masked area mean of field (…, lat, lon) on the coarse grid, and the
    covered fraction of each coarse cell."""
    m = mask.astype(float)
    den = wlat @ m @ wlon.T
    num = wlat @ np.where(mask, field, 0.0) @ wlon.T
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan), den / (wlat.sum(1)[:, None] * wlon.sum(1)[None, :])


def fill_nearest(field, lat, lon):
    """Fill NaN points (…, lat, lon), the same at every leading index, from the
    nearest finite point by great-circle distance."""
    la, lo = np.meshgrid(np.radians(lat), np.radians(lon), indexing="ij")
    xyz = np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1).reshape(-1, 3)
    flat = field.reshape(field.shape[:-2] + (-1,))
    bad = ~np.isfinite(flat.reshape(-1, flat.shape[-1])[0])
    src, dst = np.nonzero(~bad)[0], np.nonzero(bad)[0]
    near = np.empty(len(dst), dtype=int)
    for a in range(0, len(dst), 1000):
        d = xyz[dst[a:a + 1000]].astype(np.float32) @ xyz[src].T.astype(np.float32)
        near[a:a + 1000] = src[d.argmax(axis=1)]
    out = flat.copy()
    out[..., dst] = flat[..., near]
    return out.reshape(field.shape)


def calendar_to_slices():
    """The 12 × 12 matrices taking calendar-month means to (slice means,
    slice-centre values) of the model's twelfths of the year."""
    n = 100  # samples per day
    t = (np.arange(int(365 * n)) + 0.5) / n
    starts = np.concatenate([[0], np.cumsum(MONTH_DAYS)])
    mids = (starts[:-1] + starts[1:]) / 2
    nodes = np.concatenate([mids[-1:] - 365, mids, mids[:1] + 365])
    hat = np.stack([np.interp(t, nodes, np.eye(12)[j][np.r_[11, 0:12, 0]]) for j in range(12)], 1)
    month = np.searchsorted(starts, t, side="right") - 1
    p = np.stack([hat[month == k].mean(0) for k in range(12)])  # month means of each mid-month hat
    # Model slice s spans [equinox + s/12, equinox + (s+1)/12) of a year, on the 365-day calendar.
    phase = ((t / 365 - EQUINOX_DAY / YEAR) % 1.0) * 12
    sl = np.floor(phase).astype(int) % 12
    s = np.stack([hat[sl == k].mean(0) for k in range(12)])
    slice_means = s @ np.linalg.inv(p)
    c = 0.75 * np.eye(12) + 0.125 * (np.roll(np.eye(12), 1, 1) + np.roll(np.eye(12), -1, 1))
    return slice_means, np.linalg.solve(c, slice_means)


def write_bin(out):
    """The model's file from the compact copy: (sea temperature, ice cover) as written."""
    c = reference_grids.load(COMPACT)
    lat, lon, t, ice = c["lat"], c["lon"], c["sea_temperature_k"], c["ice_cover"]
    slices, nj, ni = t.shape
    if ice.shape != t.shape or len(lat) != nj or len(lon) != ni \
            or np.abs(lat - (-90 + (np.arange(nj) + 0.5) * 180 / nj)).max() > 1e-9 \
            or np.abs(lon - (-180 + (np.arange(ni) + 0.5) * 360 / ni)).max() > 1e-9:
        raise SystemExit(f"{COMPACT}: not a cell-centred grid south to north from −180°")
    t, ice = np.maximum(t, FREEZING).astype("<f4"), np.clip(ice, 0.0, 1.0).astype("<f4")
    if not (np.isfinite(t).all() and np.isfinite(ice).all()):
        raise SystemExit(f"{COMPACT}: missing values")
    with open(out + ".tmp", "wb") as f:  # renamed into place: a reader never sees half a file
        f.write(f"FMSSEA 1 {nj} {ni} {slices}\n".encode())
        f.write(t.tobytes(order="C"))
        f.write(ice.tobytes(order="C"))
    os.replace(out + ".tmp", out)
    print(f"wrote {out} ({os.path.getsize(out)} bytes) from {COMPACT}")
    return t.astype(float), ice.astype(float)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--from-reference", action="store_true",
                        help=f"rebuild the .bin from {COMPACT} alone, with no raw data")
    parser.add_argument("--out", default=OUT, help=f"the .bin to write (default {OUT})")
    args = parser.parse_args()
    if args.from_reference:
        write_bin(args.out)
        return
    lat, lon, clim, fixed = era5_climatology()
    sea = fixed["lsm"] < 0.5
    wlat, wlon = coarsening(lat, lon)
    clat = -90 + np.arange(180) + 0.5
    clon = -180 + np.arange(360) + 0.5
    temp, sea_share = coarsen(wlat, wlon, np.asarray(clim["sea_t"]), sea)
    ci = np.asarray(clim["ci"])
    ice, _ = coarsen(wlat, wlon, ci, sea & np.isfinite(ci))
    # ERA5's ice mask differs a little from its land-sea mask along coasts:
    # sea cells with no ice value take the nearest cell's, like land.
    missing_ice = int((np.isfinite(temp[0]) & ~np.isfinite(ice).all(0)).sum())
    ice = np.where(np.isfinite(ice).all(0), ice, np.nan)
    temp, ice = fill_nearest(temp, clat, clon), fill_nearest(ice, clat, clon)
    # Water under and among the ice is near freezing: where there is ice the
    # skin is the ice's surface (≈ 273 K when melting), so only the open part
    # keeps the skin's excess over freezing.
    open_water = temp
    temp = under_ice(temp, ice)
    change = open_water - temp

    slice_means, centres = calendar_to_slices()
    t_mean = np.einsum("sm,mji->sji", slice_means, temp)
    t_c = np.einsum("sm,mji->sji", centres, temp)
    i_mean = np.einsum("sm,mji->sji", slice_means, ice)
    i_c = np.einsum("sm,mji->sji", centres, ice)
    t_out, i_out = np.maximum(t_c, FREEZING), np.clip(i_c, 0.0, 1.0)
    if not (np.isfinite(t_out).all() and np.isfinite(i_out).all()):
        raise SystemExit("non-finite values left")
    reference_grids.save(COMPACT, {"lat": clat, "lon": clon},
                         {"sea_temperature_k": (t_out, STEP_TEMPERATURE), "ice_cover": (i_out, STEP_ICE)})
    print(f"wrote {COMPACT} ({os.path.getsize(COMPACT)} bytes)")
    written_t, written_i = write_bin(args.out)

    # Checks.
    area = (np.sin(np.radians(clat + 0.5)) - np.sin(np.radians(clat - 0.5)))[:, None] / 2 / 360 * np.ones(360)
    w_sea = area * np.nan_to_num(sea_share)
    print(f"1° cells with no ERA5 sea point (filled): {int((sea_share <= 0).sum())}; "
          f"sea cells without an ice value (filled likewise): {missing_ice}")
    w_month = w_sea[None] * np.ones((12, 1, 1))
    print(f"ice's lowering of the calendar-month sea temperature: largest {change.max():.3f} K, "
          f"sea-area mean {(change * w_month).sum() / w_month.sum():.4f} K")
    print(f"largest change made by clipping: temperature {np.abs(t_out - t_c).max():.3f} K, "
          f"ice {np.abs(i_out - i_c).max():.4f}")
    print(f"largest change made by the 16-bit steps: temperature {np.abs(written_t - t_out).max():.5f} K, "
          f"ice {np.abs(written_i - i_out).max():.6f}")
    t_out, i_out = written_t, written_i  # the checks below are of the file as written
    # Mean preserved by the linear interpolation of the clipped centres (before clipping it is exact).
    def interp_mean(x):
        return 0.125 * np.roll(x, 1, 0) + 0.75 * x + 0.125 * np.roll(x, -1, 0)
    print(f"slice means reproduced: before clipping {np.abs(interp_mean(t_c) - t_mean).max():.2e} K, "
          f"after {np.abs(interp_mean(t_out) - t_mean).max():.3f} K and ice {np.abs(interp_mean(i_out) - i_mean).max():.4f}")
    ref = list(csv.DictReader(open("reference/earth/sea_ice.csv")))
    ref_n = slice_means @ np.array([float(r["north_area"]) for r in ref])
    ref_s = slice_means @ np.array([float(r["south_area"]) for r in ref])
    north, south = clat > 0, clat < 0
    print("slice  sea T (K)  north ice  NSIDC  south ice  NSIDC   (million km², slice means of the "
          "written centres, interpolated)")
    tl, il = interp_mean(t_out), interp_mean(i_out)
    for s in range(12):
        gt = (tl[s] * w_sea).sum() / w_sea.sum()
        an = (il[s] * w_sea)[north].sum() * EARTH_AREA
        as_ = (il[s] * w_sea)[south].sum() * EARTH_AREA
        print(f"{s:5d}  {gt:9.2f}  {an:9.2f}  {ref_n[s]:5.2f}  {as_:9.2f}  {ref_s[s]:5.2f}")
    an = [(i * w_sea)[north].sum() * EARTH_AREA for i in ice]
    as_ = [(i * w_sea)[south].sum() * EARTH_AREA for i in ice]
    print("calendar months, ERA5 ice area north/south against NSIDC:")
    for m in range(12):
        print(f"  {m + 1:2d}  {an[m]:6.2f} {float(ref[m]['north_area']):6.2f}   "
              f"{as_[m]:6.2f} {float(ref[m]['south_area']):6.2f}")


if __name__ == "__main__":
    main()
