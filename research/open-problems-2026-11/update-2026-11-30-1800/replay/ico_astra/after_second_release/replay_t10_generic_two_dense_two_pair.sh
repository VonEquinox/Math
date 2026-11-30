#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -r -- "$tmp"' EXIT
python3 verify_t10_generic_2dense_2pair_10root.py
python3 run_t10_generic_two_dense_two_pair_charts.py
python3 t10_generic_two_dense_two_pair_cap_catalog.py
python3 verify_t10_generic_2dense_2pair_total8.py
python3 verify_t10_generic_two_dense_six_budget.py
python3 verify_t10_two_dense_saturation_independent.py
python3 summarize_t10_generic_2dense_2pair.py
python3 t10_generic_two_dense_two_pair_canon_role.py
for c in 19 20 21; do
  for suffix in '' '_cold'; do
    name="t10_generic_two_dense_two_pair_physical${suffix}"
    python3 -u "$name.py" --circuits "$c" 2>&1 | tee "$tmp/$name"
    sort "${name}_N${c}_candidates.dat" > "$tmp/${name}_N${c}"
  done
  cmp -s "$tmp/t10_generic_two_dense_two_pair_physical_N${c}" "$tmp/t10_generic_two_dense_two_pair_physical_cold_N${c}"
  awk '/final physical spectra/' "$tmp/t10_generic_two_dense_two_pair_physical" > "$tmp/a"
  awk '/final physical spectra/' "$tmp/t10_generic_two_dense_two_pair_physical_cold" > "$tmp/b"
  cmp -s "$tmp/a" "$tmp/b"
  file="$tmp/t10_generic_two_dense_two_pair_physical_N${c}"
  if [[ "$c" == "21" ]]; then
    [[ "$(wc -l < "$file")" == 320 ]]
    [[ "$(sha256sum < "$file" | cut -c1-64)" == 2c67d29cb900dea5729bb9c78584ff9fbe43f8765ac8a631dbc8c8af2aaeb966 ]]
  else
    [[ ! -s "$file" ]]
  fi
done
for suffix in '' '_cold'; do
  python3 -u "t10_generic_two_dense_two_pair_exact_rows${suffix}.py" --circuits 21 2>&1 | tee "$tmp/rank"
  grep -q 'live terminal 0' "$tmp/rank"
done
echo 'PASS: both dense + both true-two-column classes with four generic directions excluded'
