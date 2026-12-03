#!/bin/sh
set -eu
D=$(dirname "$0")
T=${1:-/tmp/clifton10-eight-repeat5}
mkdir -p "$T"
"${CXX:-g++}" -std=c++17 -O3 "$D/ten_eight_repeat_quotient.cpp" -o "$T/quotient"
"${CXX:-g++}" -std=c++17 -O3 "$D/ten_eight_repeat5_physical.cpp" -o "$T/physical"
"$T/quotient" 2 >"$T/q2224.txt"
test "$(wc -l <"$T/q2224.txt")" = 2224
"${PYTHON:-python3}" "$D/ten_eight_repeat5_geometries.py" >"$T/geometry1196.txt"
"$T/physical" "$T/q2224.txt" <"$T/geometry1196.txt" >"$T/verify.txt"
cat "$T/verify.txt"
grep -q 'TOTAL 0 2000 179433 129271 143515 0 0' "$T/verify.txt"
