"""line_by_line_check.py: the model's clear-sky longwave against line-by-line results on the same columns.

Feeds the saturated columns of the model output archive of Goldblatt et al. (2013, Nature Geosci. 6,
661-667; see REFERENCES.md) to `fms-climate radiation-check` and compares the outgoing longwave, the
downward longwave at the surface and each layer's longwave cooling with the archive's own fluxes. It
runs no model. The archive is not in the repository (its author's copyright; the link is in
REFERENCES.md): unpack it and pass its folder.

  .venv/bin/python -I scripts/line_by_line_check.py [--archive DIR] [--levels S,S,...] [--params FILE]
      [--set NAME=VALUE]... [--bin PATH] [--out DIR] [--temperatures K,K,...] [--gases NAME,NAME,...]

The columns: a moist pseudo-adiabat from the surface to a tropopause at 215 K, isothermal above,
saturated throughout, 1 bar of background gas, at surface temperatures of 260 to 400 K in 10 K steps.
The gas sets (the archive's names) and the CO2 the model is given for each:

  B0          water vapour alone                               0.001 ppm
  preind      287 ppm CO2, 0.806 ppm methane, 275 ppb N2O        287 ppm
  rcp85-2100  936 ppm, 3.75 ppm, 435 ppb                         936 ppm
  E3          3,000 ppm, 10 ppm, 500 ppb                       3,000 ppm
  E2b         5,000 ppm, 10 ppm, 500 ppb                       5,000 ppm
  E4          30,000 ppm, 10 ppm, 500 ppb                     30,000 ppm

The model has no methane or nitrous oxide, so only B0 is like for like in absolute terms; the steps
E3 to E2b to E4 are CO2 alone.
"""
import argparse
import math
import os
import re
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KAPPA, P0, EPS = 2.0 / 7.0, 1.0e5, 0.622
P_TOP = 10.0  # Pa: where the top layer's means stop, as in the synthetic columns of M2.16.5
GASES = {"B0": 0.001, "preind": 287.0, "rcp85-2100": 936.0, "E3": 3000.0, "E2b": 5000.0, "E4": 30000.0}
ATMOSPHERES = "Fig5_changepress/salb_12/pres1"  # temperature and water vapour of the saturated columns
FLUXES = "Fig4_idealgas/salb_12/wv_sat"


def read_atm(path):
    """Pressure (Pa), temperature (K) and water vapour's volume mixing ratio, top level first."""
    rows = []
    for line in open(path, encoding="latin-1"):
        parts = line.split()
        if len(parts) != 3:
            continue
        try:
            rows.append([float(x) for x in parts])
        except ValueError:
            continue
    a = np.array(rows)
    if a.ndim != 2 or len(a) < 10 or not np.all(np.diff(a[:, 0]) > 0):
        raise SystemExit(f"{path}: not an atmosphere file this script understands")
    return a[:, 0], a[:, 1], a[:, 2]


def read_fluxes(path):
    """Level pressure (Pa) and the net upward longwave (W/m2) on the levels, top level first.

    A file holds one block per sun angle; the longwave is the same in each, so the first is read. In a
    block the first row (the top level) lacks the two heating-rate columns."""
    rows, started = [], False
    for line in open(path, encoding="latin-1"):
        if "Solar Zenith Angle" in line:
            if started:
                break
            started = True
            continue
        if not started:
            continue
        parts = line.split()
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            continue
        if len(vals) in (10, 12):
            rows.append(vals)
    if len(rows) < 10 or len(rows[0]) != 10:
        raise SystemExit(f"{path}: not a flux file this script understands")
    p = np.array([rows[0][8]] + [r[10] for r in rows[1:]]) * 1.0e5
    up = np.array([rows[0][7]] + [r[9] for r in rows[1:]])
    down = np.array([rows[0][6]] + [r[8] for r in rows[1:]])
    return p, up, down


def layer_means(p, t, x, sigma):
    """The model's layer temperatures (mean potential temperature times the layer's mean Exner
    function), mass-mean temperatures and mass-mean specific humidities, top layer first.

    Between the archive's levels temperature is taken as linear, and the mixing ratio as a power law,
    in pressure's logarithm; above its top level (1 hPa) the column is isothermal with the same mixing
    ratio, as the archive's stratosphere is."""
    ps = p[-1]
    lnp = np.concatenate([[math.log(P_TOP)], np.log(p)])
    tt = np.concatenate([[t[0]], t])
    lnx = np.log(np.concatenate([[x[0]], x]))
    edges = [0.0] + list(sigma) + [1.0]
    theta_t, mass_t, q = [], [], []
    for st, sb in zip(edges[:-1], edges[1:]):
        grid = np.linspace(max(st * ps, P_TOP), sb * ps, 8001)
        tg = np.interp(np.log(grid), lnp, tt)
        xg = np.exp(np.interp(np.log(grid), lnp, lnx))
        qg = EPS * xg / (1.0 - (1.0 - EPS) * xg)
        span = grid[-1] - grid[0]
        exner = ((sb * ps) ** (KAPPA + 1) - (st * ps) ** (KAPPA + 1)) / ((KAPPA + 1) * (sb - st) * ps * P0**KAPPA)
        theta_t.append(float(np.trapezoid(tg * (P0 / grid) ** KAPPA, grid) / span) * exner)
        mass_t.append(float(np.trapezoid(tg, grid) / span))
        q.append(float(np.trapezoid(qg, grid) / span))
    return theta_t, mass_t, q


def write_column(path, sigma, ps, ts, theta_t, mass_t, q):
    n = len(sigma) + 1
    head = (["month", "latitude_deg", "longitude_deg", "area_weight", "land_fraction", "ps_pa", "t_skin", "t_2m"]
            + [f"t_theta_l{k}" for k in range(1, n + 1)] + [f"t_mass_l{k}" for k in range(1, n + 1)]
            + [f"q_l{k}" for k in range(1, n + 1)]
            + ["q_l1_extended", "ceres_clear_olr", "ceres_olr", "ncep_clear_dlw", "ncep_dlw"])
    row = ([1, 0.0, 0.0, 1.0, 0.0, f"{ps:.1f}", ts, ts] + [f"{v:.4f}" for v in theta_t] + [f"{v:.4f}" for v in mass_t]
           + [f"{v:.6e}" for v in q] + [f"{q[0]:.6e}", 0.0, 0.0, 0.0, 0.0])
    with open(path, "w") as f:
        f.write("# sigma_interfaces " + " ".join(f"{s:g}" for s in sigma) + "\n")
        f.write(",".join(head) + "\n" + ",".join(str(v) for v in row) + "\n")


def model(binary, columns, levels, co2, extra):
    """The global rows of `radiation-check` on one column: {measure: value}."""
    cmd = [binary, "radiation-check", "--columns", columns, "--levels", levels, "--co2", f"{co2:g}",
           "--top-temperature", "mass", "--top-humidity", "ncep", *extra]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"{' '.join(cmd)}\nfailed:\n{r.stdout}{r.stderr}")
    out = {}
    for line in r.stdout.splitlines():
        m = re.match(r"^(\S+)\s+global\s+(-?[0-9.]+)", line)
        if m and m.group(1) not in out:
            out[m.group(1)] = float(m.group(2))
    return out


def line_by_line(path, sigma):
    """Outgoing longwave, downward longwave at the surface, the surface's net loss and each layer's
    cooling (W/m2, top layer first) from one of the archive's flux files."""
    p, up, down = read_fluxes(path)
    net = up - down
    ps = p[-1]
    at = [net[0]] + [float(np.interp(math.log(s * ps), np.log(p), net)) for s in sigma] + [net[-1]]
    return {"olr": float(up[0]), "dlr": float(down[-1]), "surface": float(net[-1]),
            "cooling": [at[k] - at[k + 1] for k in range(len(at) - 1)]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--archive", default=os.path.join(ROOT, "docs/sources/M2/goldblatt-model-archive"))
    ap.add_argument("--levels", default="0.125,0.25,0.4,0.6,0.85", help="interior interfaces, as for run")
    ap.add_argument("--params", help="a parameter file, as for run")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    ap.add_argument("--bin", default=os.path.join(ROOT, "target/release/fms-climate"))
    ap.add_argument("--out", default=os.path.join(ROOT, "output/line-by-line"))
    ap.add_argument("--temperatures", default="260,270,280,290,300,310,320,330")
    ap.add_argument("--gases", default="B0,preind,E3,E2b,E4")
    a = ap.parse_args()

    sigma = [float(s) for s in a.levels.split(",")]
    temps = [int(t) for t in a.temperatures.split(",")]
    gases = a.gases.split(",")
    for g in gases:
        if g not in GASES:
            raise SystemExit(f"unknown gas set {g}; one of {', '.join(GASES)}")
    extra = (["--params", a.params] if a.params else []) + [x for s in a.set for x in ("--set", s)]
    os.makedirs(a.out, exist_ok=True)
    n = len(sigma) + 1

    results = {}  # (gas, ts) -> (model dict, line-by-line dict)
    columns = {}
    for ts in temps:
        p, t, x = read_atm(os.path.join(a.archive, ATMOSPHERES, f"rwig_ts{ts}_B0.atm"))
        if abs(t[-1] - ts) > 0.01:
            raise SystemExit(f"the {ts} K atmosphere's lowest level is at {t[-1]} K")
        theta_t, mass_t, q = layer_means(p, t, x, sigma)
        path = os.path.join(a.out, f"t{ts}.csv")
        write_column(path, sigma, p[-1], ts, theta_t, mass_t, q)
        columns[ts] = (p[-1], mass_t, q)
        for g in gases:
            flux = os.path.join(a.archive, FLUXES, f"rwig_ts{ts}_{g}.hrt")
            results[g, ts] = (model(a.bin, path, a.levels, GASES[g], extra), line_by_line(flux, sigma))

    lines = []
    say = lines.append
    say(f"layers {a.levels}; parameters {a.params or 'default'}{' ' + ' '.join(a.set) if a.set else ''}")
    say("W/m2; 'model' is fms-climate radiation-check, 'lbl' the archive (line by line), saturated columns")
    say("")
    say("columns: surface pressure (hPa), layer mass-mean temperatures (K), layer humidities (g/kg), top first")
    for ts in temps:
        ps, mass_t, q = columns[ts]
        say(f"  {ts} K  {ps / 100:7.1f}   " + " ".join(f"{v:6.1f}" for v in mass_t) + "   "
            + " ".join(f"{1000 * v:8.4f}" for v in q))
    for g in gases:
        say("")
        say(f"== {g} (model CO2 {GASES[g]:g} ppm)")
        say("  Ts    outgoing: model    lbl   diff    down at surface: model    lbl   diff    surface air (K)")
        for ts in temps:
            m, l = results[g, ts]
            say(f"  {ts}          {m['clear_olr']:8.1f} {l['olr']:6.1f} {m['clear_olr'] - l['olr']:+6.1f}"
                f"                    {m['clear_surface_down']:8.1f} {l['dlr']:6.1f} "
                f"{m['clear_surface_down'] - l['dlr']:+6.1f}    {m['edge_temperature_surface_air']:8.1f}")
        say("  cooling of each layer, top first: model / lbl / model minus lbl")
        for ts in temps:
            m, l = results[g, ts]
            mc = [-m[f"clear_lw_heating_layer{k}"] for k in range(1, n + 1)]
            say(f"  {ts}  model " + " ".join(f"{v:6.1f}" for v in mc))
            say("       lbl   " + " ".join(f"{v:6.1f}" for v in l["cooling"]))
            say("       diff  " + " ".join(f"{u - v:+6.1f}" for u, v in zip(mc, l["cooling"])))
    steps = [(g1, g2) for g1, g2 in (("E3", "E2b"), ("E2b", "E4")) if g1 in gases and g2 in gases]
    if steps:
        say("")
        say("== CO2 alone: the fall in outgoing longwave, W/m2 per doubling")
        for g1, g2 in steps:
            d = math.log2(GASES[g2] / GASES[g1])
            say(f"  {GASES[g1]:g} to {GASES[g2]:g} ppm:   Ts  model  lbl")
            for ts in temps:
                mm = (results[g1, ts][0]["clear_olr"] - results[g2, ts][0]["clear_olr"]) / d
                ll = (results[g1, ts][1]["olr"] - results[g2, ts][1]["olr"]) / d
                say(f"                          {ts}  {mm:5.2f} {ll:5.2f}")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(a.out, "report.txt"), "w") as f:
        f.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
