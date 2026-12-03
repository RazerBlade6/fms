"""Earth's largest river basins in a drainage network, against Dai & Trenberth (2002).

Reads a `drainage.csv` (written by `fms-climate drainage`: one row per land
terrain cell, with `cell`, `latitude_deg`, `longitude_deg`,
`drainage_area_km2` and `mouth`) and the paper's table of the 50 largest rivers
(`reference/earth/rivers_dai_trenberth_2002.csv`). From the repository root:
    python3 -I scripts/river_basins.py OUT/drainage/drainage.csv
    python3 -I scripts/river_basins.py OUT/drainage/drainage.csv --radius 100
    python3 -I scripts/river_basins.py --self-test

For each river:
  - Station: among the land cells within the radius of the paper's
    farthest-downstream station, the one whose drainage area is nearest the
    station's area in the logarithm of their ratio. Prints the model's area
    there, the paper's and their ratio (model over paper), and the largest
    drainage area within the radius.
  - Mouth: that cell's basin, by its mouth: the mouth's latitude and longitude,
    the basin's area (the drainage area at the mouth), the paper's area at the
    river's mouth and their ratio.
  - Flags: `shared` when another listed river's cell has the same model
    mouth (the groups are listed after the table); `off` when the station's
    ratio is outside 0.67 to 1.5.
Areas are in 1000 km2, as the paper gives them. Distances are on a sphere of
6371 km. Ends with the counts of station ratios, and of mouth ratios, within
20% (0.833 to 1.2) and within 50% (0.667 to 1.5). Nothing here is a threshold
the model must meet."""
import argparse
import csv
import math
import os
import sys
import tempfile
from collections import defaultdict

RADIUS_KM = 6371.0
DEFAULT_REFERENCE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "reference", "earth", "rivers_dai_trenberth_2002.csv"
)
OFF = (0.67, 1.5)


def read_cells(path):
    """`{cell: (lat, lon, area_km2, mouth)}` of a `drainage.csv`."""
    with open(path, newline="") as f:
        rows = csv.DictReader(f)
        for needed in ("cell", "latitude_deg", "longitude_deg", "drainage_area_km2", "mouth"):
            if needed not in rows.fieldnames:
                sys.exit(f"{path} has no column `{needed}`")
        return {
            int(r["cell"]): (
                float(r["latitude_deg"]),
                float(r["longitude_deg"]),
                float(r["drainage_area_km2"]),
                int(r["mouth"]),
            )
            for r in rows
        }


def read_rivers(path):
    """The reference table's rows as dicts, its comment lines skipped."""
    with open(path, newline="") as f:
        lines = [line for line in f if not line.startswith("#")]
    rows = list(csv.DictReader(lines))
    for needed in ("no", "name", "mouth_area", "station_area", "station_lon", "station_lat"):
        if rows and needed not in rows[0]:
            sys.exit(f"{path} has no column `{needed}`")
    return rows


def distance_km(lat1, lon1, lat2, lon2):
    """Great-circle distance by the haversine formula."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    h = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * RADIUS_KM * math.asin(min(1.0, math.sqrt(h)))


class Index:
    """The cells in 1-degree bins, for finding those within a radius."""

    def __init__(self, cells):
        self.cells = cells
        self.bins = defaultdict(list)
        for c, (lat, lon, _, _) in cells.items():
            self.bins[(math.floor(lat), math.floor(lon) % 360)].append(c)

    def within(self, lat, lon, radius_km):
        """Cells within `radius_km` of a point, by increasing index."""
        per_degree = RADIUS_KM * math.pi / 180
        dlat = radius_km / per_degree + 1
        found = []
        for b in range(max(math.floor(lat - dlat), -90), min(math.floor(lat + dlat), 89) + 1):
            # The band's longitudes the radius can reach, at its poleward edge.
            cos = math.cos(math.radians(min(90, max(abs(b), abs(b + 1)))))
            span = 180 if cos * per_degree * 180 <= radius_km else radius_km / (per_degree * cos) + 1
            if span >= 180:
                lons = range(360)
            else:
                lons = {l % 360 for l in range(math.floor(lon - span), math.floor(lon + span) + 1)}
            for l in lons:
                for c in self.bins.get((b, l), ()):
                    clat, clon = self.cells[c][:2]
                    if distance_km(lat, lon, clat, clon) <= radius_km:
                        found.append(c)
        return sorted(found)


def compare(cells, rivers, radius_km):
    """One result per river: a dict of the station's and the mouth's numbers."""
    index = Index(cells)
    results = []
    for r in rivers:
        lat, lon = float(r["station_lat"]), float(r["station_lon"])
        station = 1000.0 * float(r["station_area"])
        mouth_area = 1000.0 * float(r["mouth_area"])
        near = index.within(lat, lon, radius_km)
        result = {"no": int(r["no"]), "name": r["name"], "station": station, "paper_mouth": mouth_area}
        if near:
            best = min(near, key=lambda c: (abs(math.log(max(cells[c][2], 1e-30) / station)), c))
            mouth = cells[best][3]
            result.update(
                cell=best,
                model=cells[best][2],
                largest=max(cells[c][2] for c in near),
                mouth=mouth,
                mouth_lat=cells[mouth][0],
                mouth_lon=cells[mouth][1],
                basin=cells[mouth][2],
            )
        results.append(result)
    by_mouth = defaultdict(list)
    for res in results:
        if "mouth" in res:
            by_mouth[res["mouth"]].append(res["no"])
    for res in results:
        res["shared"] = [n for n in by_mouth.get(res.get("mouth"), []) if n != res["no"]]
    return results, by_mouth


def within(ratio, factor):
    return ratio is not None and 1 / factor <= ratio <= factor


def report(results, by_mouth, radius_km, out=sys.stdout):
    k = lambda a: f"{a / 1000:7.0f}"  # noqa: E731
    print(f"Station within {radius_km:g} km; areas in 1000 km2; ratios model / paper.", file=out)
    print(
        f"{'no':>2} {'river':<15} {'station':>7} {'paper':>7} {'ratio':>5} {'max':>7} "
        f"{'m.lat':>6} {'m.lon':>7} {'basin':>7} {'paper':>7} {'ratio':>5}  flags",
        file=out,
    )
    for res in results:
        if "cell" not in res:
            print(f"{res['no']:>2} {res['name'][:15]:<15} no land cell within the radius", file=out)
            continue
        ratio = res["model"] / res["station"]
        mouth_ratio = res["basin"] / res["paper_mouth"]
        flags = []
        if res["shared"]:
            flags.append("shared " + ",".join(map(str, res["shared"])))
        if not (OFF[0] <= ratio <= OFF[1]):
            flags.append("off")
        print(
            f"{res['no']:>2} {res['name'][:15]:<15} {k(res['model'])} {k(res['station'])} {ratio:5.2f} "
            f"{k(res['largest'])} {res['mouth_lat']:6.1f} {res['mouth_lon']:7.1f} {k(res['basin'])} "
            f"{k(res['paper_mouth'])} {mouth_ratio:5.2f}  {'; '.join(flags)}",
            file=out,
        )
    names = {res["no"]: res["name"] for res in results}
    groups = [(m, ns) for m, ns in by_mouth.items() if len(ns) > 1]
    if groups:
        print("\nRivers that share a model mouth:", file=out)
        for m, ns in sorted(groups, key=lambda g: g[1][0]):
            res = next(r for r in results if r.get("mouth") == m)
            print(
                f"  mouth {m} at {res['mouth_lat']:.1f}, {res['mouth_lon']:.1f}: "
                + ", ".join(names[n] for n in ns),
                file=out,
            )
    ratios = [res["model"] / res["station"] if "cell" in res else None for res in results]
    mouths = [res["basin"] / res["paper_mouth"] if "cell" in res else None for res in results]
    n20 = sum(within(r, 1.2) for r in ratios)
    n50 = sum(within(r, 1.5) for r in ratios)
    m20 = sum(within(r, 1.2) for r in mouths)
    m50 = sum(within(r, 1.5) for r in mouths)
    n = len(results)
    print(f"\nStation ratios within 20%: {n20} of {n}; within 50%: {n50} of {n}.", file=out)
    print(f"Mouth ratios within 20%: {m20} of {n}; within 50%: {m50} of {n}.", file=out)
    return n20, n50, m20, m50


def self_test():
    """A hand-made network: two basins, three rivers, one with no cell near."""
    rows = [
        # cell, lat, lon, drainage area km2, mouth
        (0, 0.0, 0.0, 1000.0, 2),
        (1, 0.0, 0.5, 2000.0, 2),
        (2, 0.0, 1.0, 5000.0, 2),
        (3, 10.0, 179.8, 300.0, 4),
        (4, 10.0, -179.8, 900.0, 4),
    ]
    rivers = [
        # no, name, mouth area and station area (1000 km2), station lon, lat
        (1, "Alpha", 4.0, 1.9, 0.4, 0.0),
        (2, "Beta", 1.0, 0.25, 180.0, 10.0),
        (3, "Gamma", 3.0, 1.2, 0.1, 0.0),
        (4, "Nowhere", 1.0, 1.0, 90.0, 45.0),
    ]
    with tempfile.TemporaryDirectory() as root:
        path = os.path.join(root, "drainage.csv")
        with open(path, "w") as f:
            f.write("cell,latitude_deg,longitude_deg,area_km2,height_m,level_m,downstream,drainage_area_km2,mouth,pit\n")
            for c, lat, lon, area, mouth in rows:
                f.write(f"{c},{lat},{lon},1,0,0,0,{area},{mouth},0\n")
        ref = os.path.join(root, "rivers.csv")
        with open(ref, "w") as f:
            f.write("# a comment\nno,name,mouth_area,station_area,station_lon,station_lat\n")
            for row in rivers:
                f.write(",".join(map(str, row)) + "\n")
        cells, table = read_cells(path), read_rivers(ref)
    results, by_mouth = compare(cells, table, 150.0)
    alpha, beta, gamma, nowhere = results
    # Alpha's station area is 1900 km2: of cells 0 to 2 (all within 150 km of
    # 0, 0.4), cell 1 (2000 km2) is the nearest in the ratio's logarithm.
    assert alpha["cell"] == 1 and alpha["largest"] == 5000.0, alpha
    assert alpha["mouth"] == 2 and alpha["basin"] == 5000.0
    # Gamma (1200 km2) takes cell 0 (1000 km2: |ln 1.2| < |ln 1.67|).
    assert gamma["cell"] == 0 and gamma["shared"] == [1], gamma
    assert alpha["shared"] == [3]
    # Beta's station is on the date line: both cells are 22 km away.
    assert beta["cell"] == 3 and beta["mouth"] == 4 and beta["shared"] == [], beta
    assert "cell" not in nowhere
    lines = []

    class Out:
        def write(self, s):
            lines.append(s)

    counts = report(results, by_mouth, 150.0, out=Out())
    text = "".join(lines)
    # Station ratios: Alpha 2000/1900 = 1.05, Beta 300/250 = 1.2, Gamma
    # 1000/1200 = 0.83. Mouth ratios: Alpha 5000/4000 = 1.25, Beta 900/1000 =
    # 0.9, Gamma 5000/3000 = 1.67.
    assert counts == (3, 3, 1, 2), counts
    assert "Mouth ratios within 20%: 1 of 4; within 50%: 2 of 4." in text, text
    assert "shared 3" in text and "no land cell within the radius" in text, text
    assert "mouth 2 at 0.0, 1.0: Alpha, Gamma" in text, text
    assert max(len(line) for line in text.splitlines()) <= 110
    print("river_basins.py: self-test passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("drainage", nargs="?", help="a drainage.csv from fms-climate drainage")
    parser.add_argument("reference", nargs="?", default=DEFAULT_REFERENCE, help="the rivers' table")
    parser.add_argument("--radius", type=float, default=150.0, metavar="KM", help="search radius (km)")
    parser.add_argument("--self-test", action="store_true", help="check the script on a hand-made network")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.drainage:
        parser.error("give a drainage.csv, or --self-test")
    if not args.radius > 0:
        parser.error("--radius must be positive")
    cells = read_cells(args.drainage)
    results, by_mouth = compare(cells, read_rivers(args.reference), args.radius)
    report(results, by_mouth, args.radius)


if __name__ == "__main__":
    main()
