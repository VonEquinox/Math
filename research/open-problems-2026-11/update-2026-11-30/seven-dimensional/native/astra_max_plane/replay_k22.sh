#!/bin/sh
# Secure fresh temporary output; source paths relative to this script. No external dependencies beyond C++17/Python3.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=$(mktemp -d "${TMPDIR:-/tmp}/q22-replay-XXXXXXXX")
printf 'Fresh output directory: %s\n' "$out"
compiler=${CXX:-c++}
"$compiler" -std=c++17 -O3 "$here/q22_high.cpp" -o "$out/upper"
"$compiler" -std=c++17 -O3 "$here/q22_orbit_check.cpp" -o "$out/orbits"
"$compiler" -std=c++17 -O3 "$here/q22_low_check.cpp" -o "$out/lower"
"$out/upper" "$out/pair" > "$out/pair.log"
"$out/orbits" "$out/pair-patterns.txt" | tee "$out/orbits.log"
"$out/lower" "$out/pair-lower.txt" | tee "$out/low.log"
grep -q 'instances=2594 .*complete_fourth_Walsh_allocations=4 .*pass_second_Walsh_mod4=0$' "$out/low.log"
if [ -d "$here/../astra_cube6/extra22" ]; then
 other="$here/../astra_cube6"
 "$compiler" -std=c++17 -O3 "$other/extra22/quartic22.cpp" -o "$out/upper2"
 "$compiler" -std=c++17 -O3 "$other/extra22/compare.cpp" -o "$out/compare"
 "$compiler" -std=c++17 -O3 "$other/lower_relax_independent.cpp" -o "$out/lower2"
 "$out/upper2" "$out/quartic" > "$out/quartic.log"
 "$out/compare" "$out/pair-patterns.txt" "$out/pair-high.txt" "$out/quartic-defects.txt" "$out/quartic-high.txt"
 "$out/lower2" "$out/quartic-lower.txt" | tee "$out/low2.log"
 grep -q 'INDEPENDENT 2594 .*quartic-completions 4 parity-survivors 0$' "$out/low2.log"
fi
python3 "$here/verify_k22_signatures.py"
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-22-plus1.json"
printf 'PASS: no 54-plane system; explicit 55-plane system.\n'
