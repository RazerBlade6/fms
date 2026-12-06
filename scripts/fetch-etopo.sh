#!/bin/sh
# Download the ETOPO 2022 global relief model (60 arc-second) into data/: the
# ice surface, for `fms-climate --heightmap` and the Earth benchmark, and the
# bedrock under the ice sheets, for `--bedrock`. About 470 MB each.
#
# Source: NOAA NCEI, https://www.ncei.noaa.gov/products/etopo-global-relief-model
# (public domain). Re-running is safe: an existing complete file is kept.
set -eu

BASE="https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO2022/data/60s"

cd "$(dirname "$0")/.."
mkdir -p data

fetch() { # URL, then its size in bytes
    URL=$1
    SIZE=$2
    OUT="data/$(basename "$URL")"
    if [ -f "$OUT" ] && [ "$(wc -c < "$OUT" | tr -d ' ')" = "$SIZE" ]; then
        echo "$OUT is already complete"
        return 0
    fi
    echo "downloading $URL"
    curl --fail --location --continue-at - --output "$OUT" "$URL"
    if [ "$(wc -c < "$OUT" | tr -d ' ')" != "$SIZE" ]; then
        echo "error: $OUT is not the expected $SIZE bytes" >&2
        exit 1
    fi
    echo "saved $OUT"
}

fetch "$BASE/60s_surface_elev_gtif/ETOPO_2022_v1_60s_N90W180_surface.tif" 465969062
fetch "$BASE/60s_bed_elev_gtif/ETOPO_2022_v1_60s_N90W180_bed.tif" 478386633
