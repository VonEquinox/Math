#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=$(mktemp -d "${TMPDIR:-/tmp}/q13-replay-XXXXXXXX")
printf 'Fresh output directory: %s\n' "$out"
cxx=${CXX:-c++}
"$cxx" -O3 -std=c++17 "$here/q13_high.cpp" -o "$out/hi"
"$cxx" -O3 -std=c++17 "$here/q13_orbit_check.cpp" -o "$out/oc"
"$cxx" -O3 -std=c++17 "$here/q22_low_check.cpp" -o "$out/lo"
"$out/hi" "$out/a" > "$out/a.log"
"$out/oc" "$out/a-patterns.txt" > "$out/orbits.txt"
python3 "$here/q13_counts.py" "$out/orbits.txt"
"$out/lo" "$out/a-lower.txt" | tee "$out/lo.log"
grep -q 'instances=4 .*complete_fourth_Walsh_allocations=1 .*pass_second_Walsh_mod4=0$' "$out/lo.log"
if [ -d "$here/../astra_cube6/extra22" ];then
 other="$here/../astra_cube6"
 "$cxx" -O3 -std=c++17 "$here/q13_high_secondary.cpp" -o "$out/hi2"
 "$cxx" -O3 -std=c++17 "$other/extra22/compare.cpp" -o "$out/cmp"
 "$cxx" -O3 -std=c++17 "$other/lower_relax_independent.cpp" -o "$out/lo2"
 "$out/hi2" "$out/b" "$out/a-patterns.txt" > "$out/b.log"
 "$out/cmp" "$out/a-patterns.txt" "$out/a-high.txt" "$out/a-patterns.txt" "$out/b-high.txt"
 "$out/lo2" "$out/b-lower.txt" | tee "$out/lo2.log"
 grep -q 'INDEPENDENT 4 .*quartic-completions 1 parity-survivors 0$' "$out/lo2.log"
fi
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-13-plus1.json"
printf 'PASS: no 32-plane system; explicit 33-plane system.\n'
