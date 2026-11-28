"""anchor_longwave.py: fit the longwave's gas constants outside any run.

A damped least-squares fit whose every evaluation is a handful of `fms-climate radiation-check` calls
(no model run). The constants: the water bands' opacity, spread, four shares and edge, the continuum's
opacity, and the CO2 band's width and wing. The targets, each block counting as one unit of cost when
its root-mean-square error equals its tolerance:

  observed columns (scripts/build_columns.py), in 10 K bins of 2 m temperature, weighted by area:
    olr      CERES clear-sky outgoing longwave, less 2.3 W/m2 for its cloud-free sampling and
             --averaging (2.6) for the averaging of the columns                               +- 1.5
    dlr      NCEP clear-sky downward longwave at the surface, plus 3.0                         +- 4
  share      CO2's share of the clear-sky greenhouse effect, 30.5 W/m2 (Kiehl & Trenberth 1997) +- 2
  drop       the fall in outgoing longwave for doubled CO2 on the observed columns, --drop    +- --drop-tolerance
  slopes     the rise of outgoing longwave per kelvin of surface temperature on Koll & Cronin
             (2018)'s idealised column, 2.2 W/m2 per K over 230-250, 250-270, 270-290, 290-300 K +- 0.2 each
  line by line (the archive of Goldblatt et al. 2013; scripts/line_by_line_check.py), on its
  saturated columns at --lbl-temperatures:
    lbl-olr      the outgoing longwave with water vapour alone                                +- 2
    lbl-cooling  each layer's longwave cooling, with water vapour alone and with pre-industrial
                 gases                                                                        +- 3

  .venv/bin/python -I scripts/anchor_longwave.py --columns FILE --start FILE --out PREFIX
      [--free a,b,...] [--iterations N] [--weight BLOCK=W]... [--archive DIR] [--bin PATH] ...

The layers are the columns file's. --start is a parameter file: its radiation.* constants are the
starting point and everything in it is passed to every evaluation. --free names what is fitted, from
water_opacity, water_spread, share_ratio (one ratio between successive shares) or ratio_1, ratio_2,
ratio_3 (each on its own), water_edge, water_rotation (the rotation band's own strength, below
--rotation-edge), continuum_opacity, co2_width, co2_wing. --weight scales a
block's cost (0 leaves it out). Writes PREFIX.params (the constants, as overrides) and PREFIX.txt (the
measures). A constant that ends within 2% of a bound is marked: such a fit is compensating.
"""
import argparse
import concurrent.futures
import math
import os
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import line_by_line_check as lbl  # noqa: E402

ROOT = lbl.ROOT
BINS = list(range(210, 311, 10))  # centres of the 2 m temperature bins, K
KC = list(range(220, 306, 5))     # surface temperatures of the idealised column, K
KC_HUMIDITY, KC_CAP, KC_CO2 = 0.5, 150.0, 400.0
OLR_SAMPLING, DLR_OFFSET, CO2_SHARE, KC_SLOPE = 2.3, 3.0, 30.5, 2.2
TOLERANCE = {"olr": 1.5, "dlr": 4.0, "share": 2.0, "slopes": 0.2, "lbl-olr": 2.0, "lbl-cooling": 3.0}
BLOCKS = ["olr", "dlr", "share", "drop", "slopes", "lbl-olr", "lbl-cooling"]
LBL_GASES = ("B0", "preind")

NAMES = ["water_opacity", "water_spread", "ratio_1", "ratio_2", "ratio_3", "water_edge", "water_rotation",
         "continuum_opacity", "co2_width", "co2_wing"]
LINEAR = {"co2_width"}
BOUNDS = {"water_opacity": (0.3, 200.0), "water_spread": (2.0, 30.0), "ratio_1": (0.3, 8.0), "ratio_2": (0.3, 8.0),
          "ratio_3": (0.3, 8.0), "share_ratio": (0.5, 6.0), "water_edge": (0.002, 1.0), "water_rotation": (0.3, 300.0),
          "continuum_opacity": (0.003, 0.1), "co2_width": (100.0, 260.0), "co2_wing": (6.0, 40.0)}


def pseudo(i):
    """The latitude that puts row i in radiation-check's i-th 10-degree band."""
    return -85.0 + 10.0 * i


def read_params(path):
    out = {}
    for line in open(path):
        if "=" in line and not line.lstrip().startswith("#"):
            k, x = [t.strip() for t in line.split("=", 1)]
            out[k] = x
    return out


def shares(v):
    w = np.array([1.0, v["ratio_1"], v["ratio_1"] * v["ratio_2"], v["ratio_1"] * v["ratio_2"] * v["ratio_3"]])
    w /= w.sum()
    return w


def overrides(v):
    w = shares(v)
    text = [f"{x:.10f}" for x in w[:3]]
    text.append(f"{1.0 - sum(float(t) for t in text):.10f}")
    out = {"radiation.water_opacity": f"{v['water_opacity']:.6g}", "radiation.water_spread": f"{v['water_spread']:.6g}",
           "radiation.water_weights": ",".join(text), "radiation.water_edge": f"{v['water_edge']:.6g}",
           "radiation.continuum_opacity": f"{v['continuum_opacity']:.6g}",
           "radiation.co2_width": f"{v['co2_width']:.6g}", "radiation.co2_wing": f"{v['co2_wing']:.6g}"}
    # The rotation band's own strength (radiation.water_rotation; 1 = the band is not set apart) is named
    # only when it is in play, so that a binary older than the parameter still runs the rest.
    if v.get("rotation_in_play") or v["water_rotation"] != 1.0:
        out["radiation.water_rotation"] = f"{v['water_rotation']:.6g}"
        out["radiation.water_rotation_edge"] = f"{v['water_rotation_edge']:.6g}"
    return out


def start_values(params):
    need = ["radiation.water_opacity", "radiation.water_spread", "radiation.water_weights", "radiation.water_edge",
            "radiation.continuum_opacity", "radiation.co2_width", "radiation.co2_wing"]
    missing = [k for k in need if k not in params]
    if missing:
        raise SystemExit(f"--start lacks {', '.join(missing)}")
    w = [float(t) for t in params["radiation.water_weights"].split(",")]
    v = {k.split(".", 1)[1]: float(params[k]) for k in need if k != "radiation.water_weights"}
    v.update(ratio_1=w[1] / w[0], ratio_2=w[2] / w[1], ratio_3=w[3] / w[2])
    v["water_rotation"] = float(params.get("radiation.water_rotation", 1.0))
    v["water_rotation_edge"] = float(params.get("radiation.water_rotation_edge", 350.0))
    return v


# --- the columns ---------------------------------------------------------------------------------
def binned_columns(columns, out):
    """The observed columns with each row's latitude replaced by its temperature bin's, so that
    radiation-check's bands are the bins: the file, the bins' area shares and mean temperatures."""
    lines = open(columns).read().split("\n")
    names = lines[1].split(",")
    it, il, iw = names.index("t_2m"), names.index("latitude_deg"), names.index("area_weight")
    area, temp, rows = np.zeros(len(BINS)), np.zeros(len(BINS)), lines[:2]
    for line in lines[2:]:
        if not line:
            continue
        f = line.split(",")
        i = min(max(int((float(f[it]) - (BINS[0] - 5)) // 10), 0), len(BINS) - 1)
        area[i] += float(f[iw]) / 12
        temp[i] += float(f[iw]) / 12 * float(f[it])
        f[il] = f"{pseudo(i):.3f}"
        rows.append(",".join(f))
    with open(out, "w") as f:
        f.write("\n".join(rows) + "\n")
    sigma = [float(x) for x in lines[0].split()[2:]]
    return sigma, area, temp / np.maximum(area, 1e-30)


def idealised_profile(ts, humidity, cap, n=20000):
    """Koll & Cronin's column: a moist pseudo-adiabat from the surface (1000 hPa) up to where it has
    cooled to `cap`, isothermal above; relative humidity `humidity` below that level and that level's
    specific humidity above. Pressure (Pa, surface first), temperature, specific humidity."""
    rd, cp, latent, ps = 287.04, 1004.64, 2.501e6, 1.0e5
    lnp = np.linspace(math.log(ps), math.log(10.0), n)
    p, t = np.exp(lnp), np.empty(n)

    def q_sat(tt, pp):
        e = np.minimum(611.2 * np.exp(17.67 * (tt - 273.15) / (tt - 29.65)), 0.5 * pp)
        return lbl.EPS * e / (pp - (1 - lbl.EPS) * e)

    t[0] = ts
    for i in range(1, n):
        ti, pi = t[i - 1], p[i - 1]
        qs = float(q_sat(ti, pi))
        r = qs / (1 - qs)
        slope = (rd * ti + latent * r) / (cp + latent * latent * r * lbl.EPS / (rd * ti * ti))
        t[i] = max(ti + slope * (lnp[i] - lnp[i - 1]), cap)
    q = humidity * q_sat(t, p)
    top = int(np.argmax(t <= cap)) if (t <= cap).any() else n - 1
    q[top:] = q[top]
    return p, t, q


def idealised_columns(out, sigma):
    """One file holding the idealised column at every temperature of KC, one per band."""
    ps = 1.0e5
    edges = [0.0] + list(sigma) + [1.0]
    n = len(edges) - 1
    head = (["month", "latitude_deg", "longitude_deg", "area_weight", "land_fraction", "ps_pa", "t_skin", "t_2m"]
            + [f"t_theta_l{k}" for k in range(1, n + 1)] + [f"t_mass_l{k}" for k in range(1, n + 1)]
            + [f"q_l{k}" for k in range(1, n + 1)]
            + ["q_l1_extended", "ceres_clear_olr", "ceres_olr", "ncep_clear_dlw", "ncep_dlw"])
    rows = []
    for i, ts in enumerate(KC):
        p, t, q = idealised_profile(float(ts), KC_HUMIDITY, KC_CAP)
        theta = t * (lbl.P0 / p) ** lbl.KAPPA
        tt, tm, qq = [], [], []
        for st, sb in zip(edges[:-1], edges[1:]):
            grid = np.linspace(max(st * ps, 10.0), sb * ps, 4001)
            mean = lambda v: float(np.trapezoid(np.interp(grid, p[::-1], v[::-1]), grid) / (grid[-1] - grid[0]))  # noqa: E731
            exner = ((sb * ps) ** (lbl.KAPPA + 1) - (st * ps) ** (lbl.KAPPA + 1)) / (
                (lbl.KAPPA + 1) * (sb - st) * ps * lbl.P0**lbl.KAPPA)
            tt.append(mean(theta) * exner)
            tm.append(mean(t))
            qq.append(mean(q))
        rows.append([1, f"{pseudo(i):.3f}", 0.0, f"{1 / len(KC):.8f}", 0.0, ps, ts, ts] + [f"{x:.4f}" for x in tt]
                    + [f"{x:.4f}" for x in tm] + [f"{x:.6e}" for x in qq] + [f"{qq[0]:.6e}", 0.0, 0.0, 0.0, 0.0])
    with open(out, "w") as f:
        f.write("# sigma_interfaces " + " ".join(f"{s:g}" for s in sigma) + "\n" + ",".join(head) + "\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")


def line_by_line_columns(archive, out, sigma, temps):
    """The archive's saturated columns as files, and its own fluxes per gas set and temperature."""
    paths, reference = {}, {}
    for ts in temps:
        p, t, x = lbl.read_atm(os.path.join(archive, lbl.ATMOSPHERES, f"rwig_ts{ts}_B0.atm"))
        theta_t, mass_t, q = lbl.layer_means(p, t, x, sigma)
        paths[ts] = os.path.join(out, f"lbl-t{ts}.csv")
        lbl.write_column(paths[ts], sigma, p[-1], ts, theta_t, mass_t, q)
        for g in LBL_GASES:
            reference[g, ts] = lbl.line_by_line(os.path.join(archive, lbl.FLUXES, f"rwig_ts{ts}_{g}.hrt"), sigma)
    return paths, reference


# --- one evaluation ------------------------------------------------------------------------------
def tool(ctx, columns, sets, extra=()):
    cmd = [ctx["bin"], "radiation-check", "--columns", columns, "--levels", ctx["levels"], "--params", ctx["start"]]
    for k, x in sets.items():
        cmd += ["--set", f"{k}={x}"]
    cmd += list(extra)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"{' '.join(cmd)}\nfailed:\n{r.stdout}{r.stderr}")
    glob, band = {}, {}
    for line in r.stdout.split("\n"):
        p = line.split()
        if len(p) < 3:
            continue
        try:
            values = [float(x) for x in p[2:]]
        except ValueError:
            continue
        if p[1] == "global":
            glob.setdefault(p[0], values)
        elif p[0] in ("clear_olr", "clear_surface_down"):
            try:
                band[p[0], float(p[1])] = values
            except ValueError:
                pass
    return glob, band


def evaluate(v, ctx):
    s = overrides(v)
    synthetic = ("--top-temperature", "mass", "--top-humidity", "ncep")
    jobs = {"obs": (ctx["binned"], s, ()), "obs0": (ctx["binned"], s, ("--co2", "0.001")),
            "kc": (ctx["kc"], s, ("--co2", f"{KC_CO2:g}", *synthetic))}
    for (g, ts) in ctx["lbl_ref"]:
        jobs["lbl", g, ts] = (ctx["lbl_paths"][ts], s, ("--co2", f"{lbl.GASES[g]:g}", *synthetic))
    with concurrent.futures.ThreadPoolExecutor(max_workers=ctx["threads"]) as pool:
        done = {k: pool.submit(tool, ctx, *a) for k, a in jobs.items()}
        out = {k: f.result() for k, f in done.items()}
    g, b = out["obs"]
    n = ctx["layers"]
    m = {"olr": g["clear_olr"][0], "olr_obs": g["clear_olr"][1], "dlr": g["clear_surface_down"][0],
         "dlr_obs": g["clear_surface_down"][1], "share": out["obs0"][0]["clear_olr"][0] - g["clear_olr"][0],
         "drop": g["olr_drop_2xco2"][0], "rise": g["olr_rise_plus_1k"][0],
         "cooling": [-g[f"clear_lw_heating_layer{k}"][0] for k in range(1, n + 1)],
         "olr_bins": [b.get(("clear_olr", pseudo(i)), [math.nan, math.nan]) for i in range(len(BINS))],
         "dlr_bins": [b.get(("clear_surface_down", pseudo(i)), [math.nan, math.nan]) for i in range(len(BINS))]}
    kc = [out["kc"][1]["clear_olr", pseudo(i)][0] for i in range(len(KC))]
    seg = lambda a, c: (kc[KC.index(c)] - kc[KC.index(a)]) / (c - a)  # noqa: E731
    m["slopes"] = [seg(230, 250), seg(250, 270), seg(270, 290), seg(290, 300)]
    m["lbl"] = {}
    for (gas, ts) in ctx["lbl_ref"]:
        gg = out["lbl", gas, ts][0]
        m["lbl"][gas, ts] = {"olr": gg["clear_olr"][0], "dlr": gg["clear_surface_down"][0],
                             "cooling": [-gg[f"clear_lw_heating_layer{k}"][0] for k in range(1, n + 1)]}
    return m


def residuals(m, ctx):
    """The residual vector and each block's cost."""
    area = ctx["area"]
    present = area > 0
    w = np.sqrt(np.where(present, np.maximum(area, 0.03), 0.0))
    w /= math.sqrt(float((w**2).sum()))
    aim_olr = OLR_SAMPLING + ctx["averaging"]
    blocks = {}
    blocks["olr"] = [w[i] * (m["olr_bins"][i][0] - (m["olr_bins"][i][1] - aim_olr)) / TOLERANCE["olr"]
                     for i in range(len(BINS)) if present[i]]
    blocks["dlr"] = [w[i] * (m["dlr_bins"][i][0] - (m["dlr_bins"][i][1] + DLR_OFFSET)) / TOLERANCE["dlr"]
                     for i in range(len(BINS)) if present[i]]
    blocks["share"] = [(m["share"] - CO2_SHARE) / TOLERANCE["share"]]
    blocks["drop"] = [(m["drop"] - ctx["drop"]) / ctx["drop_tolerance"]]
    blocks["slopes"] = [(s - KC_SLOPE) / TOLERANCE["slopes"] for s in m["slopes"]]
    temps = ctx["lbl_temps"]
    ref = ctx["lbl_ref"]
    blocks["lbl-olr"] = [(m["lbl"]["B0", ts]["olr"] - ref["B0", ts]["olr"]) / TOLERANCE["lbl-olr"] / math.sqrt(len(temps))
                         for ts in temps]
    count = len(temps) * len(LBL_GASES) * ctx["layers"]
    blocks["lbl-cooling"] = [(a - c) / TOLERANCE["lbl-cooling"] / math.sqrt(count)
                             for g in LBL_GASES for ts in temps
                             for a, c in zip(m["lbl"][g, ts]["cooling"], ref[g, ts]["cooling"])]
    scaled = {k: math.sqrt(ctx["weight"][k]) * np.array(r) for k, r in blocks.items()}
    return np.concatenate([scaled[k] for k in BLOCKS]), {k: float(scaled[k] @ scaled[k]) for k in BLOCKS}


def report(v, m, ctx, cost, costs, free):
    area, temp, ref, temps, n = ctx["area"], ctx["temp"], ctx["lbl_ref"], ctx["lbl_temps"], ctx["layers"]
    aim = OLR_SAMPLING + ctx["averaging"]
    L = [f"cost {cost:.3f}: " + ", ".join(f"{k} {costs[k]:.2f}" for k in BLOCKS if ctx["weight"][k] > 0)
         + "".join(f"; {k} left out" for k in BLOCKS if ctx["weight"][k] == 0),
         f"layers {ctx['levels']}; start {ctx['start']}; fitted: {', '.join(free) or 'nothing'}",
         "constants: " + ", ".join(f"{k} {v[k]:.5g}" for k in NAMES),
         "  shares, strongest part first: " + ", ".join(f"{x:.4f}" for x in shares(v))]
    for k in free:
        lo, hi = BOUNDS[k]
        names = ["ratio_1", "ratio_2", "ratio_3"] if k == "share_ratio" else [k]
        for name in names:
            x = v[name]
            edge = (math.log(x / lo) / math.log(hi / lo)) if k not in LINEAR else (x - lo) / (hi - lo)
            if edge < 0.02 or edge > 0.98:
                L.append(f"  {name} = {x:.5g} IS AT A BOUND ({lo:g} to {hi:g}): the fit is compensating")
    L += ["  as overrides: " + " ".join(f"{k}={x}" for k, x in overrides(v).items()),
          f"observed columns: clear-sky outgoing longwave {m['olr']:.2f} (CERES {m['olr_obs']:.2f}, like for like "
          f"{m['olr_obs'] - aim:.2f}); downward at the surface {m['dlr']:.2f} (NCEP {m['dlr_obs']:.2f})",
          "  each layer's cooling, top first: " + " ".join(f"{x:.1f}" for x in m["cooling"]),
          f"CO2's share of the greenhouse effect {m['share']:.2f} W/m2 (aim {CO2_SHARE}); fall for doubled CO2 "
          f"{m['drop']:.2f} (aim {ctx['drop']}); rise per kelvin {m['rise']:.3f}",
          "idealised column, W/m2 per K over 230-250, 250-270, 270-290, 290-300 K: "
          + ", ".join(f"{s:.2f}" for s in m["slopes"]) + f" (aim {KC_SLOPE})",
          "bin  area   t_2m   outgoing: model, minus the like-for-like aim   downward: model, minus NCEP"]
    for i, b in enumerate(BINS):
        if area[i] > 0:
            L.append(f"{b}  {area[i]:.4f} {temp[i]:6.1f}   {m['olr_bins'][i][0]:7.1f} {m['olr_bins'][i][0] - m['olr_bins'][i][1] + aim:+6.1f}"
                     f"                              {m['dlr_bins'][i][0]:7.1f} {m['dlr_bins'][i][0] - m['dlr_bins'][i][1]:+6.1f}")
    errs = []
    for g in LBL_GASES:
        L.append(f"line by line, {g} (model minus line by line): outgoing, downward at the surface, each layer's cooling")
        for ts in temps:
            mm, rr = m["lbl"][g, ts], ref[g, ts]
            d = [a - c for a, c in zip(mm["cooling"], rr["cooling"])]
            errs += d
            L.append(f"  {ts}  {mm['olr'] - rr['olr']:+6.1f} {mm['dlr'] - rr['dlr']:+6.1f}   "
                     + " ".join(f"{x:+6.1f}" for x in d))
    L.append(f"line by line, each layer's cooling: root-mean-square error {math.sqrt(sum(e * e for e in errs) / len(errs)):.2f} W/m2 "
             f"over {len(errs)} values ({n} layers)")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--columns", required=True, help="the observed columns (scripts/build_columns.py)")
    ap.add_argument("--start", required=True, help="a parameter file: the starting constants, and held ones")
    ap.add_argument("--out", required=True, help="prefix of the files written")
    ap.add_argument("--free", default="water_opacity,continuum_opacity,co2_width,co2_wing")
    ap.add_argument("--iterations", type=int, default=12)
    ap.add_argument("--averaging", type=float, default=2.6,
                    help="W/m2 taken off CERES's outgoing longwave for the averaging of the columns: 2.6 as "
                         "measured on the layers 0.125,0.25,0.4,0.6,0.85 (it was 2.1 on 0.25,0.4,0.55,0.7,0.85)")
    ap.add_argument("--rotation-edge", type=float,
                    help="radiation.water_rotation_edge (cm-1); default: --start's, or 350")
    ap.add_argument("--drop", type=float, default=3.805)
    ap.add_argument("--drop-tolerance", type=float, default=0.05)
    ap.add_argument("--weight", action="append", default=[], metavar="BLOCK=W")
    ap.add_argument("--bound", action="append", default=[], metavar="NAME=LOW,HIGH",
                    help="replace a constant's bounds (they are not physical limits: see the report's marks)")
    ap.add_argument("--lbl-temperatures", default="260,270,280,290,300")
    ap.add_argument("--archive", default=os.path.join(ROOT, "docs/sources/M2/goldblatt-model-archive"))
    ap.add_argument("--bin", default=os.path.join(ROOT, "target/release/fms-climate"))
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    free = [k for k in a.free.split(",") if k]
    for k in free:
        if k not in NAMES + ["share_ratio"]:
            raise SystemExit(f"--free: unknown {k}; from {', '.join(NAMES + ['share_ratio'])}")
    if "share_ratio" in free and any(k.startswith("ratio_") for k in free):
        raise SystemExit("--free: share_ratio or ratio_1, ratio_2, ratio_3, not both")
    weight = {k: 1.0 for k in BLOCKS}
    for w in a.weight:
        k, x = w.split("=", 1)
        if k not in weight:
            raise SystemExit(f"--weight: unknown block {k}; from {', '.join(BLOCKS)}")
        weight[k] = float(x)

    for b in a.bound:
        k, x = b.split("=", 1)
        if k not in BOUNDS:
            raise SystemExit(f"--bound: unknown {k}; from {', '.join(BOUNDS)}")
        BOUNDS[k] = tuple(float(t) for t in x.split(","))

    work = a.out + ".work"
    os.makedirs(work, exist_ok=True)
    binned = os.path.join(work, "observed-binned.csv")
    sigma, area, temp = binned_columns(a.columns, binned)
    kc = os.path.join(work, "idealised.csv")
    idealised_columns(kc, sigma)
    temps = [int(t) for t in a.lbl_temperatures.split(",")]
    lbl_paths, lbl_ref = line_by_line_columns(a.archive, work, sigma, temps)
    ctx = {"bin": a.bin, "levels": ",".join(f"{s:g}" for s in sigma), "start": a.start, "binned": binned, "kc": kc,
           "area": area, "temp": temp, "layers": len(sigma) + 1, "averaging": a.averaging, "drop": a.drop,
           "drop_tolerance": a.drop_tolerance, "weight": weight, "lbl_paths": lbl_paths, "lbl_ref": lbl_ref,
           "lbl_temps": temps, "threads": a.threads}

    v = start_values(read_params(a.start))
    if a.rotation_edge is not None:
        v["water_rotation_edge"] = a.rotation_edge
    v["rotation_in_play"] = "water_rotation" in free
    if "share_ratio" in free:
        v["share_ratio"] = (v["ratio_1"] * v["ratio_2"] * v["ratio_3"]) ** (1 / 3)
    fwd = lambda k, x: x if k in LINEAR else math.log(x)  # noqa: E731
    inv = lambda k, x: x if k in LINEAR else math.exp(x)  # noqa: E731
    lo = np.array([fwd(k, BOUNDS[k][0]) for k in free])
    hi = np.array([fwd(k, BOUNDS[k][1]) for k in free])
    x = np.clip(np.array([fwd(k, v[k]) for k in free]), lo, hi)

    def at(xx):
        vv = dict(v)
        vv.update({k: inv(k, xi) for k, xi in zip(free, xx)})
        if "share_ratio" in free:
            vv.update(ratio_1=vv["share_ratio"], ratio_2=vv["share_ratio"], ratio_3=vv["share_ratio"])
        m = evaluate(vv, ctx)
        r, costs = residuals(m, ctx)
        return vv, m, r, float(r @ r), costs

    vv, m, r, cost, costs = at(x)
    print(f"start: cost {cost:.3f}  " + " ".join(f"{k} {costs[k]:.2f}" for k in BLOCKS), flush=True)
    lam = 0.1
    for it in range(a.iterations if free else 0):
        J = np.zeros((len(r), len(x)))
        for j in range(len(x)):
            h = 0.03 * (hi[j] - lo[j])
            h = -h if x[j] + h > hi[j] else h
            xp = x.copy()
            xp[j] += h
            J[:, j] = (at(xp)[2] - r) / h
        improved, gain = False, 0.0
        for _ in range(6):
            A = J.T @ J
            d = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), -J.T @ r)
            xn = np.clip(x + d, lo, hi)
            vn, mn, rn, cn, costn = at(xn)
            if cn < cost:
                gain = (cost - cn) / cost
                x, vv, m, r, cost, costs = xn, vn, mn, rn, cn, costn
                lam = max(lam / 3, 1e-6)
                improved = True
                print(f"iteration {it + 1}: cost {cost:.3f}  " + " ".join(f"{k} {vv[k]:.4g}" for k in free), flush=True)
                break
            lam *= 10
        if not improved or gain < 0.005:
            break
    text = report(vv, m, ctx, cost, costs, free)
    print(text)
    with open(a.out + ".txt", "w") as f:
        f.write(text + "\n")
    with open(a.out + ".params", "w") as f:
        f.write(f"# longwave gas constants anchored outside runs: scripts/anchor_longwave.py --columns {a.columns} "
                f"--start {a.start} --free {a.free} --averaging {a.averaging} --drop {a.drop} "
                f"--drop-tolerance {a.drop_tolerance}"
                + "".join(f" --weight {w}" for w in a.weight) + "".join(f" --bound {b}" for b in a.bound)
                + f"; cost {cost:.3f}\n")
        for k, xv in overrides(vv).items():
            f.write(f"{k} = {xv}\n")


if __name__ == "__main__":
    main()
