#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd "$(dirname "$0")" && pwd)"
output_dir="${1:-$(mktemp -d)}"
mkdir -p "$output_dir"
python="${PYTHON:-python3}"
compiler="${CXX:-g++}"

"$python" "$source_dir/ten_two_models.py" "$output_dir/n10_two_bad_codes_raw.txt"
"$python" "$source_dir/ten_two_untrimmed.py" "$output_dir"
"$compiler" -std=c++17 -O3 "$source_dir/ten_two_common.cpp" -o "$output_dir/two"
"$output_dir/two" "$output_dir/n10_two_models_untrimmed.txt" >"$output_dir/check.log" 2>&1
result='ALL frames 8183136 lifts 16048320 cores 3456 full physical bases 0'
grep -Fx -- "$result" "$output_dir/check.log"
