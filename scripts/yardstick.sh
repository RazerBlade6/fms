#!/usr/bin/env bash
# The yardstick for a change to the model (M2.15.11): default Earth climate
# runs (`fms-climate run`, twelve years from rest) that differ only by a
# negligible change, and the comparison of any other run against them.
# Everything goes under output/m2.15/yardstick/ (or $OUT), one folder per run,
# every command in RUNS.txt there.
#
#   scripts/yardstick.sh member  <cells> <n>             # member n of the unchanged model -> y<cells>-<n>
#   scripts/yardstick.sh trial   <cells> <label> [n] [-- options…]
#                                                        # a run with other options (as member n, default 0)
#   scripts/yardstick.sh compare <label>… [-- options…]  # those runs against the (other) members on their grid
#
# <cells> is 642, 2562, 10242 or 20252. Member 0 is the model as it is;
# member n has n × 0.0001 ppm more CO₂ than the default 420 (a forcing of
# about a millionth of a watt per square metre for each), which is enough to
# send the weather down another path. Options after `--` go to
# `fms-climate run`, or for `compare` to scripts/compare_runs.py.
#
# Environment:
#   OUT=DIR   where everything goes (default output/m2.15/yardstick)
set -euo pipefail

cd "$(dirname "$0")/.."
OUT=${OUT:-output/m2.15/yardstick}
BIN=target/release/fms-climate
HEIGHTMAP=data/ETOPO_2022_v1_60s_N90W180_surface.tif

die() { echo "yardstick.sh: $*" >&2; exit 1; }
usage() { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

# The climate grid frequency for a number of cells (10·f² + 2).
frequency() {
    case "$1" in
        642) echo 8 ;;
        2562) echo 16 ;;
        10242) echo 32 ;;
        20252) echo 45 ;;
        *) die "cells must be 642, 2562, 10242 or 20252, not '$1'" ;;
    esac
}

# The option that makes a run member N: nothing for 0.
member_args() {
    case "$1" in
        '' | *[!0-9]*) die "a member is a whole number, not '$1'" ;;
        0) ;;
        *) echo "--co2 $(awk -v n="$1" 'BEGIN { printf "%.4f", 420 + n * 0.0001 }')" ;;
    esac
}

# run_one CELLS LABEL [options…]: the default Earth run with these options.
run_one() {
    local cells=$1 label=$2
    shift 2
    [ -f "$HEIGHTMAP" ] || die "$HEIGHTMAP is missing; run scripts/fetch-etopo.sh"
    local frequency dir=$OUT/$label
    frequency=$(frequency "$cells")
    local cmd=("$BIN" run --climate-frequency "$frequency" --heightmap "$HEIGHTMAP" "$@" --out-dir "$dir")
    mkdir -p "$dir"
    echo "$(date '+%Y-%m-%d %H:%M') $(git rev-parse --short HEAD)$(git diff --quiet HEAD || echo +changes) $label: ${cmd[*]}" >>"$OUT/RUNS.txt"
    echo "$label: ${cmd[*]}" >&2
    local status=0
    caffeinate -i /usr/bin/time -l "${cmd[@]}" >"$dir/run.log" 2>"$dir/run.err" || status=$?
    [ "$status" = 0 ] || { tail -20 "$dir/run.err" >&2; die "$label failed; see $dir/run.err"; }
    grep -m1 'ran in' "$dir/run.err" | sed "s/^/$label: /" >&2
}

[ $# -ge 1 ] || usage 1
action=$1
shift
case "$action" in
    member)
        [ $# -eq 2 ] || usage 1
        cargo build --release --bin fms-climate
        # shellcheck disable=SC2046
        run_one "$1" "y$1-$2" $(member_args "$2")
        ;;
    trial)
        [ $# -ge 2 ] || usage 1
        cells=$1 label=$2 member=0
        shift 2
        if [ $# -ge 1 ] && [ "$1" != -- ]; then
            member=$1
            shift
        fi
        [ $# -eq 0 ] || { [ "$1" = -- ] && shift; }
        cargo build --release --bin fms-climate
        # shellcheck disable=SC2046
        run_one "$cells" "$label" $(member_args "$member") "$@"
        ;;
    compare)
        runs=()
        while [ $# -ge 1 ] && [ "$1" != -- ]; do
            [ -d "$OUT/$1/climate" ] || die "no run $OUT/$1"
            runs+=("$OUT/$1/climate")
            shift
        done
        [ ${#runs[@]} -ge 1 ] || usage 1
        [ $# -eq 0 ] || shift
        cells=$(($(wc -l <"${runs[0]}/annual_cells.csv") - 1))
        members=()
        for dir in "$OUT/y$cells"-*/climate; do
            [ -f "$dir/summary.txt" ] || continue
            # A member under comparison is not one of its own yardsticks.
            for run in "${runs[@]}"; do
                [ "$run" = "$dir" ] && continue 2
            done
            members+=("$dir")
        done
        [ ${#members[@]} -ge 2 ] || die "fewer than two members at $cells cells in $OUT"
        python3 scripts/compare_runs.py "${runs[@]}" --against "${members[@]}" "$@"
        ;;
    -h | --help | help) usage ;;
    *) usage 1 ;;
esac
