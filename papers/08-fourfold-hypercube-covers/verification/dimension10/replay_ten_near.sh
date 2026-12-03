#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd "$(dirname "$0")" && pwd)"
modular_dir="${1:?supply the general subdirectory from the star replay}"
output_dir="${2:-$(mktemp -d)}"
mkdir -p "$output_dir"
compiler="${CXX:-g++}"

"$compiler" -std=c++17 -O3 "$source_dir/ten_near_star_crt.cpp" -o "$output_dir/near"
log="$output_dir/full.log"
: >"$log"
for k in $(seq 0 9); do
    for q in $(seq 0 "$k"); do
        u=$((k-q))
        for p in 11 13 17 19 23; do
            test -f "$modular_dir/r_${q}_${u}_${p}.txt"
        done
        "$output_dir/near" "$modular_dir" "$q" "$u" 1722 1 >"$output_dir/o_${q}_${u}.txt" 2>>"$log"
    done
done
"${PYTHON:-python3}" "$source_dir/verify_ten_near_odd.py" "$output_dir"
