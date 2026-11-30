#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -r -- "$tmp"' EXIT
prefix=t10_generic_two_dense_one_intersection_
g++ -O3 -std=c++17 t10_generic_two_dense_one_intersection.cpp -o "$tmp/chart"
"$tmp/chart" > t10_generic_two_dense_one_intersection_roles.json
python3 summarize_t10_generic_two_dense_one_intersection.py
python3 t10_generic_two_dense_one_intersection_saturated8.py
for n in 19 20 21 22 23 24 25 26; do
  if [[ "$n" -le 22 ]]; then phase=mid; rows=mid_rows;
  else phase=physical; rows=exact_rows; fi
  for suffix in '' '_cold'; do
    k="$prefix$phase$suffix"
    python3 -u "$k.py" --circuits "$n" 2>&1 | tee "$tmp/$phase$suffix"
    LC_ALL=C sort "$k"_N"$n"_candidates.dat > "$tmp/q$suffix"
  done
  cmp -s "$tmp/q" "$tmp/q_cold"
  [[ "$(grep 'final physical spectra' "$tmp/$phase")" == "$(grep 'final physical spectra' "$tmp/$phase"_cold)" ]]
  if [[ "$n" -eq 26 ]]; then [[ ! -s "$tmp/q" ]]; continue; fi
  for suffix in '' '_cold'; do
    python3 -u "$prefix$rows$suffix.py" --circuits "$n" 2>&1 | tee "$tmp/rows"
    grep -q 'live terminal 0' "$tmp/rows"
  done
done
echo 'PASS: two dense generic H with exactly one common raw and unary+unary/pair'
