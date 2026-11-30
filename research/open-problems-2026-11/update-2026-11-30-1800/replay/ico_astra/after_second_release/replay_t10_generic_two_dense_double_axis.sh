#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"; trap 'rm -r -- "$tmp"' EXIT
prefix=t10_generic_two_dense_double_axis_
node t10_m2_unit_panels.js
node verify_t10_m2_unit_bands.js
g++ -O3 -std=c++17 t10_generic_two_dense_double_axis_signs.cpp -o "$tmp/enum"
for mode in pos neg wall zero add;do
  "$tmp/enum" "$mode" t10_m2_unit_panels.dat > "$prefix$mode.json"
done
python3 summarize_t10_generic_two_dense_double_axis.py
python3 t10_generic_two_dense_double_axis_saturated8.py
for n in 19 20 21 22 23 24 25;do
  for suffix in '' '_cold';do
    k="$prefix"mid"$suffix"
    python3 -u "$k.py" --circuits "$n" 2>&1 | tee "$tmp/h$suffix"
    LC_ALL=C sort "$k"_N"$n"_candidates.dat > "$tmp/result$suffix"
  done
  cmp -s "$tmp/result" "$tmp/result_cold"
  [[ "$(grep 'final physical spectra' "$tmp/h")" == "$(grep 'final physical spectra' "$tmp/h_cold")" ]]
  if [[ "$n" -eq 25 ]];then [[ ! -s "$tmp/result" ]];continue;fi
  for suffix in '' '_cold';do
    python3 -u "$prefix"mid_rows"$suffix.py" --circuits "$n" 2>&1 | tee "$tmp/check"
    grep -q 'live terminal 0' "$tmp/check"
  done
done
echo 'PASS: two common raw slots, all true generic four-kernel unary or unary/path'
