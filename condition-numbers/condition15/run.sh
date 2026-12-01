#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 ]]; then
    echo "Usage: $0 /path/to/nauty2_9_1" >&2
    exit 2
fi

base=$(cd "$(dirname "$0")" && pwd)
nauty=$(cd "$1" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/condition15.XXXXXX")
trap 'rm -r "$scratch"' EXIT

# Build stock geng first to obtain the corresponding precompiled WORDSIZE=32 objects.
make -C "$nauty" geng
(
    cd "$nauty"
    "${CC:-cc}" -O3 -DWORDSIZE=32 -DMAXN=WORDSIZE -DPREPRUNE=prune_induced_square \
        -I. geng.c "$base/prune_induced_square.c" gtoolsW.o nautyW1.o nautilW1.o \
        naugraphW1.o schreierW.o naurng.o -o "$scratch/geng_order15"
)
"${CXX:-c++}" -O3 -std=c++17 "$base/screen_order15.cpp" -o "$scratch/screen_order15"

{
    "$scratch/geng_order15" -kF 15 0:27 |
        "$scratch/screen_order15" > "$scratch/clawfree-survivors.txt" 2>> "$scratch/scan-counts.txt"
    "$nauty/geng" -tfD3 15 0:27 |
        "$scratch/screen_order15" > "$scratch/trianglefree-survivors.txt" 2>> "$scratch/scan-counts.txt"
    python3 "$base/emit_clusters.py" |
        "$scratch/screen_order15" > "$scratch/cluster-survivors.txt" 2>> "$scratch/scan-counts.txt"
}
cat "$scratch/scan-counts.txt"
cmp "$base/expected-scan-counts.txt" "$scratch/scan-counts.txt"
python3 "$base/verify_order15.py" "$scratch"
