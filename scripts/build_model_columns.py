"""Build a columns file for `fms-climate radiation-check` from a model run's
annual means, in the format of scripts/build_columns.py. From the repository
root, with the project virtualenv (numpy):
    .venv/bin/python -I scripts/build_model_columns.py RUN OUT.csv

RUN is a run's output folder (it holds climate/annual_cells.csv and
climate/summary.txt). The columns are on the run's own layers, the interior
interfaces stated on line 1 of its summary.txt, and the file's first line
states them as scripts/build_columns.py does ("# sigma_interfaces 0.25 0.5
0.85"). One row per cell, month 1 (the annual mean), equal area weights:

- `ps_pa` from `dyn.surface_pressure`; `t_skin` and `t_2m` both from
  `rad.surface_temperature` (the radiation's surface; `t_2m` is unused by the
  tool);
- `t_theta_lk` and `t_mass_lk` both from `dyn.temperature_lk`; `q_lk` from
  `atm.specific_humidity_lk`, layer 1's also as `q_l1_extended`;
- `ceres_clear_olr`, `ceres_olr`: CERES's annual means, `ncep_clear_dlw`,
  `ncep_dlw`: NCEP's, each averaged over the reference grid's points within
  half a cell spacing of the cell's centre (area-weighted), from the gridded
  references in reference/earth/grids (scripts/build_reference.py, read with
  scripts/reference_grids.py);
- `model_clear_olr`, `model_clear_dlw`: the run's own `rad.clear_outgoing_longwave`
  and `rad.clear_surface_downward_longwave` (ignored by the tool's reader).

Prints the global means (equal weights) of every column as a check."""
import csv
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_grids  # noqa: E402
from scorecard import run_interfaces  # noqa: E402

GRIDS = "reference/earth/grids"


def unit(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def cap_means(clat, clon, glat, glon, fields, radius):
    """Area-weighted means of grid fields (lat, lon) over the points within
    `radius` (radians) of each cell centre; the nearest point if none."""
    la, lo = np.meshgrid(glat, glon, indexing="ij")
    pts = unit(la.ravel(), lo.ravel())
    w = np.cos(np.radians(la.ravel()))
    cells = unit(clat, clon)
    flat = [f.ravel() for f in fields]
    out = np.empty((len(fields), len(clat)))
    cos_r = np.cos(radius)
    for a in range(0, len(clat), 256):
        d = cells[a:a + 256] @ pts.T
        inside = d >= cos_r
        none = ~inside.any(1)
        inside[none, d[none].argmax(1)] = True
        ww = inside * w[None, :]
        for k, f in enumerate(flat):
            out[k, a:a + 256] = (ww @ f) / ww.sum(1)
    return out


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    run, out = sys.argv[1], sys.argv[2]
    summary = f"{run}/climate/summary.txt"
    sigma = run_interfaces(open(summary, encoding="utf-8").read()) if os.path.exists(summary) else None
    if sigma is None:
        raise SystemExit(f"{summary}: no layer interfaces on line 1")
    layers = len(sigma) + 1
    with open(f"{run}/climate/annual_cells.csv") as f:
        rows = list(csv.DictReader(f))
    for name in ("dyn.temperature_l", "atm.specific_humidity_l"):
        if f"{name}{layers}" not in rows[0] or f"{name}{layers + 1}" in rows[0]:
            raise SystemExit(f"{run}: annual_cells.csv's {name}k do not match the {layers} layers of summary.txt")
    col = lambda name: np.array([float(r[name]) for r in rows])  # noqa: E731
    lat, lon = col("latitude_deg"), col("longitude_deg")
    n = len(rows)
    spacing = np.sqrt(4 * np.pi / n)  # a cell's width (radians)
    c = reference_grids.load(f"{GRIDS}/ceres.npz")
    ceres = cap_means(lat, lon, c["lat"], c["lon"],
                      [c["clear_outgoing_longwave"].mean(0), c["outgoing_longwave"].mean(0)], spacing / 2)
    g = reference_grids.load(f"{GRIDS}/ncep_fluxes.npz")
    ncep = cap_means(lat, lon, g["lat"], g["lon"],
                     [g["clear_downward_longwave_w_m2"].mean(0), g["downward_longwave_w_m2"].mean(0)], spacing / 2)
    skin = col("rad.surface_temperature")
    columns = {"land_fraction": col("land_fraction"), "ps_pa": col("dyn.surface_pressure"),
               "t_skin": skin, "t_2m": skin}
    for stem in ("t_theta_l", "t_mass_l"):
        for k in range(1, layers + 1):
            columns[f"{stem}{k}"] = col(f"dyn.temperature_l{k}")
    for k in range(1, layers + 1):
        columns[f"q_l{k}"] = col(f"atm.specific_humidity_l{k}")
    columns["q_l1_extended"] = columns["q_l1"]
    columns.update(ceres_clear_olr=ceres[0], ceres_olr=ceres[1], ncep_clear_dlw=ncep[0], ncep_dlw=ncep[1],
                   model_clear_olr=col("rad.clear_outgoing_longwave"),
                   model_clear_dlw=col("rad.clear_surface_downward_longwave"))
    for name, v in columns.items():
        if not np.all(np.isfinite(v)):
            raise SystemExit(f"{name}: {np.sum(~np.isfinite(v))} values not finite")
    if columns["ps_pa"].mean() < 5e4:
        raise SystemExit("dyn.surface_pressure: expected Pa")
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        # The interfaces line of scripts/build_columns.py (interfaces_line), which
        # this file does not import so as to need numpy only.
        w.writerow([" ".join(["# sigma_interfaces"] + [repr(float(x)) for x in sigma])])
        w.writerow(["month", "latitude_deg", "longitude_deg", "area_weight"] + list(columns))
        for i in range(n):
            w.writerow([1, f"{lat[i]:.3f}", f"{lon[i]:.3f}", f"{1 / n:.8e}"]
                       + [f"{v[i]:.6e}" if name.startswith("q_") else f"{v[i]:.4f}" for name, v in columns.items()])
    print(f"wrote {out}: {n} cells, {layers} layers")
    for name, v in columns.items():
        print(f"  {name:16s} {v.mean() * 1000:.4f} g/kg" if name.startswith("q_") else f"  {name:16s} {v.mean():.3f}")


if __name__ == "__main__":
    main()
