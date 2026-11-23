"""Build observed atmospheric columns for `fms-climate radiation-check`:
data/reference/columns.csv (gitignored), from the raw files in
data/reference/raw and the ERA5 cache in data/reference/cache. From the
repository root, with the project virtualenv (numpy, netCDF4):
    .venv/bin/python -I scripts/build_columns.py [--sigma 0.25,0.5,0.85] [--out FILE]

The layers are the model's, scripts/build_reference.py's SIGMA, unless
--sigma gives other interior interfaces (σ, top down, comma-separated, as
`fms-climate run --levels`). The file's first line states them:
"# sigma_interfaces 0.25 0.4 0.55 0.7 0.85" (space-separated; nothing after
the name for a single layer); the CSV header follows. radiation-check refuses
a file whose interfaces are not its own.

One row per NCEP 2.5° grid point and calendar month (1991–2020 means; CERES
2001–2020):

- `area_weight`: the point's share of the globe (rows edged midway between
  grid rows), so each month's weights sum to 1;
- `land_fraction`: ERA5's land–sea mask averaged over the 2.5° box centred on
  the point; `ps_pa`: NCEP's surface pressure;
- `t_skin`, `t_2m` (K): ERA5's skin and 2 m temperature averaged over the box;
- per σ layer k = 1…n (1 at the top), as scripts/build_reference.py makes
  zonal_ncep_layers.csv but per point:
  `t_theta_lk`, the mass-weighted mean potential temperature times the layer's
  mean Exner function (the model's definition of a layer's temperature),
  `t_mass_lk`, the plain mass-weighted mean temperature, and `q_lk` (kg/kg),
  the mass-weighted mean specific humidity, zero above 300 hPa (NCEP has
  none above);
- `q_l1_extended`: layer 1's humidity with the 300 hPa relative humidity
  (over ice below 0 °C, by the model's Magnus formulas) carried up through
  NCEP's 250, 200, 150 and 100 hPa temperatures, linear in pressure between
  levels, and nothing above 100 hPa;
- `ceres_clear_olr`, `ceres_olr` (W/m²): CERES EBAF clear-sky and all-sky
  outgoing longwave averaged over the box; `ncep_clear_dlw`, `ncep_dlw`
  (W/m²): NCEP's clear-sky (csdlf) and all-sky (dlwrf) downward longwave at
  the surface, averaged over the box from NCEP's Gaussian grid.

Box averages weight each source cell by its area overlap with the box. Prints
the area-weighted global annual mean of every column as a check."""
import argparse
import csv
import os
import sys

import netCDF4
import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_prescribed_sea import era5_climatology  # noqa: E402
from build_reference import KAPPA, P0, RAW, SIGMA, band_shares, ceres, field, layer_means, ncep_p  # noqa: E402

OUT = "data/reference/columns.csv"
EXTEND_TOP = 100.0  # hPa: the extended humidity stops here
EPSILON = 0.622
HALF = 1.25  # half the 2.5° box


def interfaces_line(interior):
    """A columns file's first line, without its end: the interior interfaces,
    exactly (repr)."""
    return " ".join(["# sigma_interfaces"] + [repr(float(x)) for x in interior])


def saturation_pressure(t):
    """The model's (crates/atmos/src/radiation.rs): Magnus over water at or
    above 0 °C, over ice below (Pa)."""
    c = t - 273.15
    return np.where(c >= 0, 610.94 * np.exp(17.625 * c / (c + 243.04)),
                    611.21 * np.exp(22.587 * c / (c + 273.86)))


def specific_humidity(e, p):
    e = np.minimum(e, 0.25 * p)
    return EPSILON * e / (p - (1 - EPSILON) * e)


def edges_of(centres, lo, hi):
    """Cell edges midway between sorted centres, the outer ones at lo and hi."""
    s = np.sort(centres)
    return np.concatenate([[lo], (s[1:] + s[:-1]) / 2, [hi]]), np.argsort(centres)


def overlap(lo_a, hi_a, lo_b, hi_b):
    return np.clip(np.minimum(hi_a[:, None], hi_b[None, :]) - np.maximum(lo_a[:, None], lo_b[None, :]), 0, None)


def box_weights(src_lat, src_lon, lat, lon):
    """Area-overlap weights from a source grid (cells edged midway between its
    rows and columns) to 2.5° boxes centred on (lat, lon): (wlat (len(lat),
    len(src_lat)), wlon (len(lon), len(src_lon))), each row normalised."""
    e, order = edges_of(src_lat, -90.0, 90.0)
    s_lo, s_hi = np.empty(len(src_lat)), np.empty(len(src_lat))
    s_lo[order], s_hi[order] = np.sin(np.radians(e[:-1])), np.sin(np.radians(e[1:]))
    b_lo = np.sin(np.radians(np.clip(lat - HALF, -90, 90)))
    b_hi = np.sin(np.radians(np.clip(lat + HALF, -90, 90)))
    wlat = overlap(b_lo, b_hi, s_lo, s_hi)
    x = src_lon % 360
    step = np.diff(np.sort(x)).mean()
    c = lon % 360
    wlon = sum(overlap(c - HALF, c + HALF, x - step / 2 + k, x + step / 2 + k) for k in (-360, 0, 360))
    return wlat / wlat.sum(1, keepdims=True), wlon / wlon.sum(1, keepdims=True)


def boxed(weights, f):
    """f (…, src_lat, src_lon) averaged over the boxes: (…, lat, lon)."""
    wlat, wlon = weights
    return wlat @ np.asarray(f, dtype=float) @ wlon.T


def layers(ps, sigma):
    """Per point (layers, 12, lat, lon) on the interfaces `sigma` (0 to 1): t_theta,
    t_mass, q; and q_l1_extended (12, lat, lon)."""
    lev, t = ncep_p("air")
    t = t + 273.15
    theta = t * (P0 / lev[None, :, None, None]) ** KAPPA
    exner = np.stack([(sb * ps) ** (KAPPA + 1) - (st * ps) ** (KAPPA + 1) for st, sb in zip(sigma[:-1], sigma[1:])])
    exner /= np.stack([(KAPPA + 1) * (sb - st) * ps for st, sb in zip(sigma[:-1], sigma[1:])]) * P0**KAPPA
    t_theta = layer_means(lev, theta, ps, "theta", sigma) * exner
    t_mass = layer_means(lev, t, ps, "const", sigma)
    qlev, q = ncep_p("shum")
    units = netCDF4.Dataset(f"{RAW}/ncep_p_shum.nc")["shum"].units
    if units != "grams/kg":
        raise SystemExit(f"NCEP shum: expected grams/kg, found {units}")
    q = q / 1000.0
    q_layers = layer_means(qlev, q, ps, "zero", sigma)
    # Layer 1 extended: the 300 hPa relative humidity carried up to 100 hPa.
    at = {p: t[:, list(lev).index(p)] for p in (300.0, 250.0, 200.0, 150.0, 100.0)}
    rh = q[:, list(qlev).index(300.0)] / specific_humidity(saturation_pressure(at[300.0]), 300e2)
    up = [100.0, 150.0, 200.0, 250.0]
    ext_lev = np.array(up + list(qlev[qlev >= 300.0]))
    ext = np.concatenate([np.stack([rh * specific_humidity(saturation_pressure(at[p]), p * 100) for p in up], 1),
                          q[:, qlev >= 300.0]], 1)
    q_ext = layer_means(ext_lev, ext, ps, "zero", sigma)[0]
    return t_theta, t_mass, q_layers, q_ext, rh


def interior(text):
    """--sigma's interior interfaces: strictly increasing within (0, 1)."""
    try:
        values = tuple(float(x) for x in text.split(","))
    except ValueError:
        raise argparse.ArgumentTypeError(f"not numbers: {text}")
    if any(not 0 < x < 1 for x in values) or any(a >= b for a, b in zip(values, values[1:])):
        raise argparse.ArgumentTypeError(f"must increase strictly within (0, 1): {text}")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sigma", type=interior, default=SIGMA[1:-1],
                        help="interior interfaces, top down, comma-separated (default: build_reference.SIGMA's)")
    parser.add_argument("--out", default=OUT, help=f"the file to write (default {OUT})")
    args = parser.parse_args()
    sigma = (0.0,) + tuple(args.sigma) + (1.0,)
    n = len(sigma) - 1
    d = netCDF4.Dataset(f"{RAW}/ncep_pres.nc")
    lat, lon = np.asarray(d["lat"][:], dtype=float), np.asarray(d["lon"][:], dtype=float)
    ps = np.ma.filled(np.ma.asarray(d["pres"][:], dtype=float), np.nan)  # hPa
    print(f"NCEP layers on σ = {list(sigma[1:-1])} ...", flush=True)
    t_theta, t_mass, q, q_ext, rh300 = layers(ps, sigma)

    print("ERA5, CERES, NCEP fluxes ...", flush=True)
    elat, elon, eclim, efixed = era5_climatology()
    ew = box_weights(elat, elon, lat, lon)
    t_skin, t_2m = boxed(ew, eclim["skt"]), boxed(ew, eclim["2t"])
    land = boxed(ew, efixed["lsm"])
    clat, clon, c = ceres()
    cw = box_weights(clat, clon, lat, lon)
    clear_olr, olr = boxed(cw, c["clear_outgoing_longwave"]), boxed(cw, c["outgoing_longwave"])
    glat, glon, csdlf = field("ncep_csdlf", "csdlf")
    dlwrf = field("ncep_dlwrf", "dlwrf")[2]
    gw = box_weights(glat, glon, lat, lon)
    clear_dlw, dlw = boxed(gw, csdlf), boxed(gw, dlwrf)

    weight = np.repeat(band_shares(lat)[:, None] / len(lon), len(lon), axis=1)
    weight /= weight.sum()
    columns = {"land_fraction": np.broadcast_to(land, ps.shape), "ps_pa": ps * 100, "t_skin": t_skin, "t_2m": t_2m}
    for k in range(n):
        columns[f"t_theta_l{k + 1}"] = t_theta[k]
    for k in range(n):
        columns[f"t_mass_l{k + 1}"] = t_mass[k]
    for k in range(n):
        columns[f"q_l{k + 1}"] = q[k]
    columns["q_l1_extended"] = q_ext
    columns.update(ceres_clear_olr=clear_olr, ceres_olr=olr, ncep_clear_dlw=clear_dlw, ncep_dlw=dlw)
    for name, v in columns.items():
        if not np.all(np.isfinite(v)):
            raise SystemExit(f"{name}: {np.sum(~np.isfinite(v))} values not finite")

    la, lo = np.meshgrid(lat, lon, indexing="ij")
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([interfaces_line(sigma[1:-1])])
        w.writerow(["month", "latitude_deg", "longitude_deg", "area_weight"] + list(columns))
        for m in range(12):
            for j in range(len(lat)):
                for i in range(len(lon)):
                    row = [m + 1, f"{la[j, i]:.3f}", f"{lo[j, i]:.3f}", f"{weight[j, i]:.8e}"]
                    for name, v in columns.items():
                        x = v[m, j, i]
                        row.append(f"{x:.6e}" if name.startswith("q_") else f"{x:.4f}")
                    w.writerow(row)
    print(f"wrote {args.out}: {12 * len(lat) * len(lon)} rows, {n} layers")
    print("global annual means (area-weighted):")
    for name, v in columns.items():
        mean = float((np.asarray(v).mean(0) * weight).sum())
        print(f"  {name:16s} {mean * 1000:.4f} g/kg" if name.startswith("q_") else f"  {name:16s} {mean:.3f}")
    print(f"  {'rh_300hpa':16s} {float((rh300.mean(0) * weight).sum()):.4f}  (layer 1's extension)")


if __name__ == "__main__":
    main()
