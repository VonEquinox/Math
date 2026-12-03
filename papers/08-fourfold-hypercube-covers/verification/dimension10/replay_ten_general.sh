#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd "$(dirname "$0")" && pwd)"
output_dir="${1:-$(mktemp -d)}"
mkdir -p "$output_dir"
compiler="${CXX:-g++}"

"$compiler" -std=c++17 -O3 "$source_dir/ten_high_mods_b10.cpp" -o "$output_dir/gen"
"$compiler" -std=c++17 -O3 "$source_dir/ten_high_crt_b10.cpp" -o "$output_dir/crt"
for u in $(seq 0 9); do
    for q in $(seq 0 "$((9-u))"); do
        for p in 11 13 17 19 23; do
            "$output_dir/gen" "$q" "$u" "$p" 87001 >"$output_dir/r_${q}_${u}_${p}.txt"
        done
        "$output_dir/crt" "$output_dir" "$q" "$u" >"$output_dir/high_${q}_${u}.txt" \
            2>"$output_dir/c_${q}_${u}.log"
    done
done
"${PYTHON:-python3}" "$source_dir/verify_ten_refine.py" "$output_dir" general
