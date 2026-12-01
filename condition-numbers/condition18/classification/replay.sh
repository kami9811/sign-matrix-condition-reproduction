#!/bin/sh
set -eu

cd "$(dirname "$0")"
tmp="$(mktemp -d "${TMPDIR:-/tmp}/condition18-classification.XXXXXXXX")"
trap 'rm -rf "$tmp"' EXIT HUP INT TERM

for stage in blocks join orbits; do
    "${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra -pedantic "$stage.cpp" -o "$tmp/$stage"
done
"$tmp/blocks" > "$tmp/blocks.txt" 2> "$tmp/blocks.log"
"$tmp/join" < "$tmp/blocks.txt" > "$tmp/solutions.txt" 2> "$tmp/join.log"
"${PYTHON:-python3}" -B witness_blocks.py ../witness.txt > "$tmp/queries.txt"
"$tmp/orbits" "$tmp/blocks.txt" "$tmp/solutions.txt" "$tmp/queries.txt" > "$tmp/orbits.log"
cat "$tmp/blocks.log" "$tmp/join.log" "$tmp/orbits.log" > "$tmp/replay.txt"
cat "$tmp/replay.txt"
if [ -f expected.txt ]; then
    diff -u expected.txt "$tmp/replay.txt"
fi
