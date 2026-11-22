"""Write a copy of a prescribed-sea file (scripts/build_prescribed_sea.py) with every sea
temperature raised by a number of kelvin and the ice cover unchanged: the sea of a uniform-warming
experiment, as scripts/tune_earth.py's feedback target uses (4 K). Plain Python, from the root:
    python3 scripts/offset_prescribed_sea.py data/reference/prescribed_sea.bin data/reference/prescribed_sea_plus4.bin 4"""
import array
import sys


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    src, dst, kelvin = sys.argv[1], sys.argv[2], float(sys.argv[3])
    data = open(src, "rb").read()
    end = data.index(b"\n") + 1
    head = data[:end].decode().split()
    if head[:2] != ["FMSSEA", "1"] or len(head) != 5:
        sys.exit(f"{src}: not a prescribed-sea file")
    count = int(head[2]) * int(head[3]) * int(head[4])
    if len(data) != end + 8 * count:
        sys.exit(f"{src}: expected {end + 8 * count} bytes, found {len(data)}")
    temperature = array.array("f")
    temperature.frombytes(data[end:end + 4 * count])
    if sys.byteorder != "little":
        temperature.byteswap()
    warmed = array.array("f", (t + kelvin for t in temperature))
    if sys.byteorder != "little":
        warmed.byteswap()
    with open(dst, "wb") as f:
        f.write(data[:end] + warmed.tobytes() + data[end + 4 * count:])
    print(f"wrote {dst}: sea temperature {kelvin:+g} K, ice unchanged")


if __name__ == "__main__":
    main()
