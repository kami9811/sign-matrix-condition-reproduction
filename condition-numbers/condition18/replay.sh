#!/bin/sh
set -eu
source_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/condition18.XXXXXX")
trap 'rm -rf "$work"' EXIT
generator=${1:-geng}
cd "$work"
export PYTHONDONTWRITEBYTECODE=1
c++ -std=c++17 -O3 -Wall -Wextra "$source_dir/scan.cpp" -o scan
for n in 8 9 10; do
    "$generator" -q "$((n-1))" > "input$n.g6"
    ./scan "$n" < "input$n.g6" > "$n.g6"
done
python3 "$source_dir/analyse.py" grow 10.g6 > 11-input.g6
./scan 11 < 11-input.g6 > 11.g6
python3 "$source_dir/check.py" "$work" "$source_dir/witness.txt"
