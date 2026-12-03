#!/usr/bin/env bash
set -euo pipefail

verification_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
check_dir=$(mktemp -d "${TMPDIR:-/tmp}/nine-odd.XXXXXX")
trap 'rm -rf -- "$check_dir"' EXIT

"${PYTHON_BIN:-python3}" "$verification_dir/nine_radical_geometry.py" "$check_dir/geometries.txt"
"${CXX:-c++}" -O3 -std=c++17 "$verification_dir/nine_radical_jet.cpp" -o "$check_dir/nine_radical_jet"
"$check_dir/nine_radical_jet" "$check_dir/geometries.txt"
