"""Build the observed climate that `fms-climate observed` reads:
data/reference/observed_climate.bin (gitignored), from ERA5's 1991–2020
monthly climatology at 0.25° as cached in data/reference/cache/ by
scripts/build_prescribed_sea.py (which builds the cache from
data/reference/raw/era5.grib if it is missing). From the repository root,
with the project virtualenv (numpy, eccodes):
    .venv/bin/python -I scripts/build_observed_climate.py [--out FILE]
--out (default data/reference/observed_climate.bin) names the file.

Fields: ERA5's 2 m temperature `2t` (K) and precipitation `tp` (its monthly
means are metres a day: × 1000 gives mm/day), and the fixed surface
geopotential `z` (height = z / 9.80665 m) and land–sea mask `lsm` (the land
share, 0–1).

Grid: ERA5's is node-registered (latitudes 90 … −90 and longitudes
0 … 359.75 in 0.25° steps). The file's is cell-centred at 0.25°, 720 × 1440,
latitudes −90 + (j + ½)/4 from south to north and longitudes −180 + (i + ½)/4:
each cell's value is the mean of the four ERA5 points at its corners (the
longitudes wrap; the pole rows are ERA5's single pole value repeated).

Months: twelve calendar months (January first), and twelve of the model's,
each a twelfth of the year counted from the March equinox (day 79.0), as the
mean over that slice of the year of the daily series that keeps each calendar
month's mean (scripts/build_prescribed_sea.py's calendar_to_slices(), its
slice means). Precipitation that this makes negative is set to 0.

File: one ASCII line "FMSOBS 1 <nlat> <nlon>\\n", then little-endian float32
arrays of nlat × nlon in C order (latitude south to north, then longitude):
height (m), land share (0–1), then 12 × temperature (K) and 12 ×
precipitation (mm/day) for the calendar months, then the same two blocks
for the model's months. Every value is finite."""
import argparse
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_prescribed_sea import calendar_to_slices, era5_climatology  # noqa: E402

OUT = "data/reference/observed_climate.bin"
GRAVITY = 9.80665  # ERA5's geopotential to height
STEP = 0.25  # degrees


def to_cells(field, lat, lon):
    """The node-registered ERA5 field (…, lat 90 → −90, lon 0 → 359.75) on
    the cell-centred grid (…, south to north, from −180°): the mean of each
    cell's four corners."""
    nj, ni = len(lat), len(lon)
    if not (np.allclose(lat, 90 - STEP * np.arange(nj)) and nj == int(180 / STEP) + 1
            and np.allclose(lon, STEP * np.arange(ni)) and ni == int(360 / STEP)):
        raise SystemExit("ERA5's grid is not the node-registered 0.25° grid from 90° N and 0° E")
    a = np.asarray(field, dtype=float)[..., ::-1, :]  # row r at latitude −90 + r/4
    a = np.roll(a, -ni // 2, axis=-1)  # column c at longitude −180 + c/4
    a = np.concatenate([a, a[..., :1]], axis=-1)  # the wrap: column ni is column 0
    return 0.25 * (a[..., :-1, :-1] + a[..., 1:, :-1] + a[..., :-1, 1:] + a[..., 1:, 1:])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=OUT, help=f"the file to write (default {OUT})")
    args = parser.parse_args()
    lat, lon, clim, fixed = era5_climatology()
    height = to_cells(fixed["z"], lat, lon) / GRAVITY
    land = to_cells(fixed["lsm"], lat, lon)
    t_cal = to_cells(clim["2t"], lat, lon)
    p_cal = to_cells(clim["tp"], lat, lon) * 1000.0
    slice_means, _ = calendar_to_slices()
    t_model = np.einsum("sm,mji->sji", slice_means, t_cal)
    p_model = np.einsum("sm,mji->sji", slice_means, p_cal)
    negative = p_model < 0
    print(f"model-month precipitation made negative by the conversion: {int(negative.sum())} points, "
          f"largest magnitude {(-p_model[negative]).max() if negative.any() else 0.0:.3e} mm/day; set to 0")
    p_model = np.maximum(p_model, 0.0)
    if (p_cal < 0).any():
        print(f"calendar-month precipitation below 0: {int((p_cal < 0).sum())} points, "
              f"least {p_cal.min():.3e} mm/day (left as ERA5 has it)")
    nj, ni = height.shape
    arrays = [height[None], land[None], t_cal, p_cal, t_model, p_model]
    if not all(np.isfinite(a).all() for a in arrays):
        raise SystemExit("non-finite values")
    with open(args.out + ".tmp", "wb") as f:  # renamed into place: a reader never sees half a file
        f.write(f"FMSOBS 1 {nj} {ni}\n".encode())
        for a in arrays:
            f.write(a.astype("<f4").tobytes(order="C"))
    os.replace(args.out + ".tmp", args.out)
    print(f"wrote {args.out} ({os.path.getsize(args.out)} bytes), {nj} × {ni}")

    clat = -90 + (np.arange(nj) + 0.5) * STEP
    area = (np.sin(np.radians(clat + STEP / 2)) - np.sin(np.radians(clat - STEP / 2)))[:, None] * np.ones(ni)
    area /= area.sum()

    def mean(x, w=area):
        return (x * w).sum() / w.sum()

    wl = area * land
    print(f"land share of the sphere {mean(land):.4f}; highest cell {height.max():.0f} m, "
          f"lowest {height.min():.0f} m")
    print(f"annual means, global: temperature {mean(t_cal.mean(0)):.2f} K (model months "
          f"{mean(t_model.mean(0)):.2f}), precipitation {mean(p_cal.mean(0)):.3f} mm/day "
          f"(model months {mean(p_model.mean(0)):.3f})")
    print(f"annual means over land: temperature {mean(t_cal.mean(0), wl):.2f} K, "
          f"precipitation {mean(p_cal.mean(0), wl):.3f} mm/day")
    print("model month  global T (K)  land T (K)  global P (mm/day)")
    for s in range(12):
        print(f"{s:11d}  {mean(t_model[s]):12.2f}  {mean(t_model[s], wl):10.2f}  {mean(p_model[s]):17.3f}")


if __name__ == "__main__":
    main()
