#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd "$(dirname "$0")" && pwd)"
catalogue="${1:?supply the regenerated dimension-eight signed catalogue}"
output_dir="${2:-$(mktemp -d)}"
mkdir -p "$output_dir"
compiler="${CXX:-g++}"
python="${PYTHON:-python3}"

for name in nine_contraction_profiles nine_regular_profiles nine_regular_high nine_small_flats; do
    "$compiler" -std=c++17 -O3 "$source_dir/$name.cpp" -o "$output_dir/$name"
done
for input in n9_contraction_certificate_8.json n9_rank67_fragile_fixed_certificate_7.json \
             n9_b7_patterns20.json n9_b7_split_witnesses.json; do
    cp "$source_dir/$input" "$output_dir/$input"
done

"$output_dir/nine_contraction_profiles" <"$catalogue" >"$output_dir/n9_contraction_profiles.txt"
"$python" "$source_dir/verify_n9_contraction.py" "$output_dir"
"$output_dir/nine_regular_profiles" <"$catalogue" >"$output_dir/n9_regular_profiles.txt"
"$python" "$source_dir/nine_rank7_functions.py" \
    "$source_dir/../../dimension7/seven_augmented_orbits.tsv" "$output_dir"
"$output_dir/nine_small_flats" "$output_dir/n9_rank7_function_orbits.txt" \
    >"$output_dir/n9_rank67_big_profiles.txt"
"$output_dir/nine_regular_high" <"$catalogue" >"$output_dir/n9_regular_high.txt"
"$python" "$source_dir/nine_high_summary.py" "$output_dir"
"$python" "$source_dir/verify_n9_b7_types.py" "$output_dir"
