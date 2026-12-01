#!/bin/sh
set -eu
source_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/condition9.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT
python3 "$source_dir/six_vertex_certificate.py"
python3 "$source_dir/enumerate_factorizations.py"
c++ -std=c++17 -O3 -Wall -Wextra "$source_dir/check.cpp" -o "$build_dir/check"
"$build_dir/check" --labelled > "$build_dir/labelled.txt"
diff -u "$source_dir/labelled.txt" "$build_dir/labelled.txt"
cat "$build_dir/labelled.txt"
if [ "$#" -gt 0 ]; then
    "$1" -q 9 > "$build_dir/graphs9.g6"
    "$build_dir/check" < "$build_dir/graphs9.g6" > "$build_dir/candidates.txt"
    diff -u "$source_dir/candidates.txt" "$build_dir/candidates.txt"
    cat "$build_dir/candidates.txt"
fi
