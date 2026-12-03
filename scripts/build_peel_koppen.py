"""Peel et al. (2007)'s world Köppen–Geiger map, put on a terrain grid's land cells.

Reads the 0.1° map of the paper's supplement (an ESRI ArcInfo binary grid, in
`Raster files/world_koppen`) and one or more `land_climate.csv` files, whose
rows name a terrain grid's land cells. Writes a table of the same shape with
Peel et al.'s class in each cell, which `scripts/koppen_agreement.py` scores
any run's `land_climate.csv` against. From the repository root, with the
project virtualenv (numpy):
    .venv/bin/python -I scripts/build_peel_koppen.py --cells RUN/climate/land_climate.csv \\
        [--cells OTHER/land_climate.csv ...] --out output/m3.3.4/peel/land_climate.csv
--raster names the grid's folder (default: under docs/sources/M3/, gitignored;
the supplement is at https://doi.org/10.5194/hess-11-1633-2007).

The map: 1800 × 3600 pixels from 90°N and 180°W, a class number 1 to 30 in the
order of the paper's Table 1 (Af … EF, `fms_climatology::koppen`'s own), and no
value over sea. The supplement's readme: 31 and 32 are the high-elevation ET
and EF the paper dropped, so they are read as 29 and 30.

The reader is checked on every run, and stops if a check fails: the pixels of
each value must number what the grid's own value table (`vat.adf`) says.
Beside that it prints the map's land shares by class, weighted by each pixel's
area, next to the shares the paper prints (never asserted).

Onto the terrain grid: a cell is named by the centre and area its row gives;
when several files name a cell, the first one's row is taken. Each map pixel
goes to the nearest of those cells, if it lies within the circumradius of the
regular hexagon of that cell's area. A cell's class is the one holding the
most pixel area in it (a tie takes the lower number); a cell no pixel reaches
has no row. Also printed: the share of the cells' area that the classes hold
inside their cells, which is the most any one-class-per-cell map can agree
with the 0.1° map, and how often the pixel at the cell's centre has the cell's
class.

Columns written: cell, latitude_deg, longitude_deg, area_km2, koppen, share
(the winning class's share of the cell's pixel area), pixels."""
import argparse
import csv
import os
import struct
import sys

import numpy as np

CODES = ("Af Am Aw BWh BWk BSh BSk Csa Csb Csc Cwa Cwb Cwc Cfa Cfb Cfc "
         "Dsa Dsb Dsc Dsd Dwa Dwb Dwc Dwd Dfa Dfb Dfc Dfd ET EF").split()
NO_DATA = -2147483647
EARTH_RADIUS_KM = 6371.0
# The shares of the land the paper prints (its sections 3 and 4), in percent.
PAPER_SHARES = {"A": 19.0, "B": 30.2, "C": 13.4, "D": 24.6, "E": 12.8, "BWh": 14.2, "Aw": 11.5}

# ITU-T T.4's one-dimensional run-length codes, as far as a row of 256 pixels
# needs them: the terminating codes of runs 0 to 63, then the make-up codes of
# 64, 128, 192 and 256.
WHITE_CODES = (
    "00110101 000111 0111 1000 1011 1100 1110 1111 10011 10100 00111 01000 001000 000011 "
    "110100 110101 101010 101011 0100111 0001100 0001000 0010111 0000011 0000100 0101000 "
    "0101011 0010011 0100100 0011000 00000010 00000011 00011010 00011011 00010010 00010011 "
    "00010100 00010101 00010110 00010111 00101000 00101001 00101010 00101011 00101100 "
    "00101101 00000100 00000101 00001010 00001011 01010010 01010011 01010100 01010101 "
    "00100100 00100101 01011000 01011001 01011010 01011011 01001010 01001011 00110010 "
    "00110011 00110100 11011 10010 010111 0110111").split()
BLACK_CODES = (
    "0000110111 010 11 10 011 0011 0010 00011 000101 000100 0000100 0000101 0000111 "
    "00000100 00000111 000011000 0000010111 0000011000 0000001000 00001100111 00001101000 "
    "00001101100 00000110111 00000101000 00000010111 00000011000 000011001010 000011001011 "
    "000011001100 000011001101 000001101000 000001101001 000001101010 000001101011 "
    "000011010010 000011010011 000011010100 000011010101 000011010110 000011010111 "
    "000001101100 000001101101 000011011010 000011011011 000001010100 000001010101 "
    "000001010110 000001010111 000001100100 000001100101 000001010010 000001010011 "
    "000000100100 000000110111 000000111000 000000100111 000000101000 000001011000 "
    "000001011001 000000101011 000000101100 000001011010 000001100110 000001100111 "
    "0000001111 000011001000 000011001001 000001011011").split()
RUNS = list(range(64)) + [64, 128, 192, 256]
WHITE = dict(zip(WHITE_CODES, RUNS))
BLACK = dict(zip(BLACK_CODES, RUNS))


def fax_rows(data, width, rows):
    """A tile of one-bit pixels packed as TIFF's compression 2 does it (T.4's
    one-dimensional codes, every row starting on a byte with a white run, no
    end-of-line codes): `rows × width` of 0 (white) and 1 (black)."""
    bits = "".join(f"{byte:08b}" for byte in data)
    out = np.zeros((rows, width), dtype=np.int64)
    at = 0
    for row in range(rows):
        at = (at + 7) // 8 * 8
        x, black = 0, False
        while x < width:
            table, run = (BLACK if black else WHITE), 0
            while True:
                code = ""
                while code not in table:
                    if len(code) == 13 or at >= len(bits):
                        raise ValueError("a run-length code the reader does not know")
                    code += bits[at]
                    at += 1
                run += table[code]
                if table[code] < 64:
                    break
            if x + run > width:
                raise ValueError("a row of runs longer than the tile")
            out[row, x:x + run] = int(black)
            x, black = x + run, not black
    return out


def wrap(value):
    """`value` as a signed 32-bit integer, as the grid's own arithmetic has it."""
    return (value + 2**31) % 2**32 - 2**31


def read_tile(raw, width, rows):
    """One compressed integer tile: `rows × width` values, `NO_DATA` where the
    grid has none. `raw` starts at the tile's type byte."""
    kind, min_size = raw[0], raw[1]
    if min_size > 4:
        raise ValueError(f"a tile minimum of {min_size} bytes")
    low = int.from_bytes(raw[2:2 + min_size], "big", signed=True) if min_size else 0
    data = raw[2 + min_size:]
    count = width * rows
    if kind == 0x00:
        return np.full((rows, width), low, dtype=np.int64)
    if kind == 0xFF:
        return fax_rows(data, width, rows) + low
    values = np.empty(count, dtype=np.int64)
    filled, at = 0, 0
    while filled < count:
        marker = data[at]
        at += 1
        if kind == 0xE0:  # runs of a 32-bit value
            run, value = marker, wrap(int.from_bytes(data[at:at + 4], "big", signed=True) + low)
            at += 4
        elif kind in (0xFC, 0xF8):  # runs of an 8-bit value
            run, value = marker, data[at] + low
            at += 1
        elif marker > 127:  # in the two kinds below: a run with no data
            run, value = 256 - marker, NO_DATA
        elif kind == 0xDF:  # runs of the minimum
            run, value = marker, low
        elif kind == 0xD7:  # literal 8-bit values
            values[filled:filled + marker] = np.frombuffer(data, np.uint8, marker, at).astype(np.int64) + low
            filled, at = filled + marker, at + marker
            continue
        else:
            raise ValueError(f"a tile of type {kind:#x}, which the reader does not know")
        values[filled:filled + run] = value
        filled += run
    if filled != count:
        raise ValueError("a tile whose runs overrun it")
    return values.reshape(rows, width)


def read_grid(folder):
    """The ArcInfo binary grid in `folder` as (`rows × columns` of class
    numbers, 0 where there is no data; its pixel size in degrees). The grid
    must be an integer one covering the sphere from 90°N, 180°W."""
    header = open(f"{folder}/hdr.adf", "rb").read()
    if header[:7] != b"GRID1.2" or struct.unpack(">i", header[16:20])[0] != 1:
        sys.exit(f"{folder} is not an integer ArcInfo grid")
    if struct.unpack(">i", header[20:24])[0] != 0:
        sys.exit(f"{folder} is not compressed, which the reader expects")
    pixel = struct.unpack(">d", header[256:264])[0]
    tiles_per_row, _, tile_width, _, tile_rows = struct.unpack(">5i", header[288:308])
    west, south, east, north = struct.unpack(">4d", open(f"{folder}/dblbnd.adf", "rb").read())
    if (west, south, east, north) != (-180.0, -90.0, 180.0, 90.0):
        sys.exit(f"{folder} does not cover the sphere: {west}, {south}, {east}, {north}")
    columns, rows = round(360 / pixel), round(180 / pixel)

    index = open(f"{folder}/w001001x.adf", "rb").read()[100:]
    entries = struct.unpack(f">{len(index) // 4}i", index)
    data = open(f"{folder}/w001001.adf", "rb").read()
    grid = np.full((rows, tiles_per_row * tile_width), NO_DATA, dtype=np.int64)
    for tile, (offset, size) in enumerate(zip(entries[0::2], entries[1::2])):
        top, left = (tile // tiles_per_row) * tile_rows, (tile % tiles_per_row) * tile_width
        if size == 0 or top >= rows:
            continue
        start = 2 * offset
        if int.from_bytes(data[start:start + 2], "big") != size:
            sys.exit(f"tile {tile}: the index and the data disagree on its size")
        grid[top:top + tile_rows, left:left + tile_width] = read_tile(
            data[start + 2:start + 2 + 2 * size], tile_width, tile_rows)
    grid = grid[:, :columns]

    table = open(f"{folder}/vat.adf", "rb").read()
    pairs = struct.unpack(f">{len(table) // 4}i", table)
    expected = dict(zip(pairs[0::2], pairs[1::2]))
    values, counts = np.unique(grid[grid != NO_DATA], return_counts=True)
    found = dict(zip(values.tolist(), counts.tolist()))
    if found != expected:
        sys.exit(f"the grid read does not match its value table:\n  read  {found}\n  table {expected}")
    print(f"{folder}: {rows} x {columns} pixels of {pixel}°, {sum(found.values())} with a class; "
          f"every value's count matches the grid's value table")
    grid[grid == 31] = 29
    grid[grid == 32] = 30
    grid[grid == NO_DATA] = 0
    return grid, pixel


def print_shares(grid, pixel):
    """The map's own land shares by class, beside the paper's."""
    rows = grid.shape[0]
    edges = np.radians(90 - pixel * np.arange(rows + 1))
    weight = np.sin(edges[:-1]) - np.sin(edges[1:])
    area = np.array([(weight[:, None] * (grid == k)).sum() for k in range(31)])
    land = area[1:].sum()
    print("\nPeel et al.'s land shares on their own map, percent (the paper's in brackets):")
    groups = {g: sum(area[k + 1] for k, code in enumerate(CODES) if code[0] == g) for g in "ABCDE"}
    print("  " + ", ".join(f"{g} {100 * groups[g] / land:.1f} ({PAPER_SHARES[g]})" for g in "ABCDE"))
    line = []
    for k, code in enumerate(CODES):
        text = f"{code} {100 * area[k + 1] / land:.2f}"
        line.append(text + (f" ({PAPER_SHARES[code]})" if code in PAPER_SHARES else ""))
    print("  " + ", ".join(line))


def read_cells(paths):
    """`(cell, latitude, longitude, area)` arrays of the land cells the files name."""
    cells = {}
    for path in paths:
        with open(path, newline="") as f:
            rows = csv.DictReader(f)
            for needed in ("cell", "latitude_deg", "longitude_deg", "area_km2"):
                if needed not in rows.fieldnames:
                    sys.exit(f"{path} has no column `{needed}`")
            for r in rows:
                cells.setdefault(int(r["cell"]), (float(r["latitude_deg"]), float(r["longitude_deg"]),
                                                  float(r["area_km2"])))
    order = sorted(cells, key=lambda c: cells[c][0])  # by latitude, for the search below
    table = np.array([cells[c] for c in order])
    return np.array(order), table[:, 0], table[:, 1], table[:, 2]


def unit(latitude, longitude):
    lat, lon = np.radians(latitude), np.radians(longitude)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def onto_cells(grid, pixel, latitude, longitude, area):
    """Each cell's pixel area by class, `cells × 31` (column 0 unused), and the
    class of the pixel at each cell's centre (0 for none). The cells must be
    sorted by latitude."""
    rows, columns = grid.shape
    centres = unit(latitude, longitude)
    # A regular hexagon of area A has the circumradius sqrt(2A / (3 sqrt 3)).
    reach = np.cos(np.sqrt(2 * area / (3 * np.sqrt(3))) / EARTH_RADIUS_KM)
    band = np.degrees(np.arccos(reach.min())) + pixel
    pixel_longitude = -180 + pixel * (np.arange(columns) + 0.5)
    edges = np.radians(90 - pixel * np.arange(rows + 1))
    weight = np.sin(edges[:-1]) - np.sin(edges[1:])
    votes = np.zeros((len(area), 31))
    for row in range(rows):
        here = np.nonzero(grid[row])[0]
        if here.size == 0:
            continue
        pixel_latitude = 90 - pixel * (row + 0.5)
        first, last = np.searchsorted(latitude, [pixel_latitude - band, pixel_latitude + band])
        if first == last:
            continue
        near = unit(np.full(here.size, pixel_latitude), pixel_longitude[here]) @ centres[first:last].T
        nearest = near.argmax(axis=1)
        inside = near[np.arange(here.size), nearest] >= reach[first + nearest]
        np.add.at(votes, (first + nearest[inside], grid[row, here[inside]]), weight[row])
    row_of = np.clip(((90 - latitude) / pixel).astype(int), 0, rows - 1)
    column_of = np.clip(((longitude + 180) / pixel).astype(int), 0, columns - 1)
    return votes, grid[row_of, column_of]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--raster", default="docs/sources/M3/hess-11-1633-2007-supplement/Raster files/world_koppen",
                        help="the folder of the supplement's ArcInfo grid")
    parser.add_argument("--cells", action="append", required=True,
                        help="a land_climate.csv naming the terrain grid's land cells; may be given again")
    parser.add_argument("--out", required=True, help="the table to write")
    args = parser.parse_args()

    grid, pixel = read_grid(args.raster)
    print_shares(grid, pixel)

    cell, latitude, longitude, area = read_cells(args.cells)
    votes, centre = onto_cells(grid, pixel, latitude, longitude, area)
    total = votes.sum(axis=1)
    held = total > 0
    winner = votes.argmax(axis=1)
    share = np.divide(votes.max(axis=1), total, out=np.zeros_like(total), where=held)
    pixels_per_unit = (np.sin(np.radians(latitude + pixel / 2)) - np.sin(np.radians(latitude - pixel / 2)))
    pixels = np.rint(np.divide(total, pixels_per_unit, out=np.zeros_like(total), where=pixels_per_unit > 0))

    print(f"\n{len(cell)} land cells named, {area.sum() / 1e6:.2f} million km²; "
          f"{held.sum()} hold a pixel of the map ({100 * area[held].sum() / area.sum():.1f}% of their area)")
    print(f"the classes hold {100 * (share * area)[held].sum() / area[held].sum():.1f}% of the area "
          f"inside their cells (the most a one-class-per-cell map can agree with the 0.1° map)")
    both = held & (centre > 0)
    print(f"the pixel at the cell's centre has the cell's class on "
          f"{100 * area[both & (centre == winner)].sum() / area[both].sum():.1f}% "
          f"of the area of the {both.sum()} cells whose centre is on the map's land")

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["cell", "latitude_deg", "longitude_deg", "area_km2", "koppen", "share", "pixels"])
        for i in np.argsort(cell):
            if held[i]:
                out.writerow([cell[i], f"{latitude[i]:.5f}", f"{longitude[i]:.5f}", f"{area[i]:.2f}",
                              CODES[winner[i] - 1], f"{share[i]:.3f}", int(pixels[i])])
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
