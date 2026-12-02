"""How far two climates on one terrain grid agree, class by class.

Reads two `land_climate.csv` files (written by `fms-climate run` and by
`fms-climate observed`: one row per land terrain cell, with the columns `cell`,
`area_km2` and a class column) and compares the classes of the cells both hold.
From the repository root:
    python3 -I scripts/koppen_agreement.py A/land_climate.csv B/land_climate.csv
    python3 -I scripts/koppen_agreement.py A.csv B.csv --column biome

The two files must be of one terrain grid (the same `--terrain-frequency`):
cells are matched by index. Shares are of the area of the cells that are land in
both. The agreement of two runs of one model is the noise floor; of the model
and the observed climate, the model's score. Nothing here is a threshold.

Prints: the cells and area compared; the share of area whose class agrees; for
Köppen classes also the agreement of the first letter (the five groups), the
groups' confusion table (rows A, columns B, percent of the common area) and
each group's share in A and in B; then the largest disagreements by class pair
and each class's share in A and in B."""
import argparse
import csv
import sys
from collections import defaultdict


def read(path, column):
    """`{cell: (area, class)}` of a `land_climate.csv`."""
    with open(path, newline="") as f:
        rows = csv.DictReader(f)
        for needed in ("cell", "area_km2", column):
            if needed not in rows.fieldnames:
                sys.exit(f"{path} has no column `{needed}`")
        return {int(r["cell"]): (float(r["area_km2"]), r[column]) for r in rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("a")
    parser.add_argument("b")
    parser.add_argument("--column", default="koppen", help="the class column (koppen or biome)")
    parser.add_argument("--pairs", type=int, default=12, help="disagreeing class pairs to list")
    args = parser.parse_args()
    a, b = read(args.a, args.column), read(args.b, args.column)
    common = sorted(set(a) & set(b))
    if not common:
        sys.exit("the two files share no land cell")
    area = {c: a[c][0] for c in common}
    total = sum(area.values())
    area_a, area_b = sum(v[0] for v in a.values()), sum(v[0] for v in b.values())
    print(f"A: {args.a}: {len(a)} land cells, {area_a / 1e6:.2f} million km²")
    print(f"B: {args.b}: {len(b)} land cells, {area_b / 1e6:.2f} million km²")
    print(f"land in both: {len(common)} cells, {total / 1e6:.2f} million km² "
          f"({100 * total / area_a:.1f}% of A's land, {100 * total / area_b:.1f}% of B's)")

    same = sum(area[c] for c in common if a[c][1] == b[c][1])
    print(f"\n{args.column}: the same class on {100 * same / total:.1f}% of the common area")

    pairs, share_a, share_b = defaultdict(float), defaultdict(float), defaultdict(float)
    for c in common:
        pairs[(a[c][1], b[c][1])] += area[c]
        share_a[a[c][1]] += area[c]
        share_b[b[c][1]] += area[c]

    if args.column == "koppen":
        groups = "ABCDE"
        table = {(x, y): 0.0 for x in groups for y in groups}
        for (x, y), s in pairs.items():
            table[(x[0], y[0])] += s
        same_group = sum(table[(g, g)] for g in groups)
        print(f"the same first letter on {100 * same_group / total:.1f}%")
        print("\nfirst letters, percent of the common area (rows A, columns B):")
        print("        " + "".join(f"{g:>7}" for g in groups) + "    all A")
        for x in groups:
            row = [100 * table[(x, y)] / total for y in groups]
            print(f"    {x}   " + "".join(f"{v:7.1f}" for v in row) + f"{sum(row):9.1f}")
        print("  all B " + "".join(f"{100 * sum(table[(x, y)] for x in groups) / total:7.1f}" for y in groups))

    print(f"\nlargest disagreements (A's class, B's class, percent of the common area):")
    wrong = sorted(((s, x, y) for (x, y), s in pairs.items() if x != y), reverse=True)
    for s, x, y in wrong[:args.pairs]:
        print(f"    {x:>26} -> {y:<26} {100 * s / total:5.1f}")

    print(f"\neach class's share of the common area (A, B, and where both have it):")
    for k in sorted(set(share_a) | set(share_b), key=lambda k: -(share_a[k] + share_b[k])):
        print(f"    {k:>26}  {100 * share_a[k] / total:5.1f}  {100 * share_b[k] / total:5.1f}  "
              f"{100 * pairs[(k, k)] / total:5.1f}")


if __name__ == "__main__":
    main()
