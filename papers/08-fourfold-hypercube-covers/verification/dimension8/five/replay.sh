#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 || ! -f "$1" ]]; then
    printf 'Usage: %s HIGH_MASS_TABLE\n' "$0" >&2
    exit 2
fi

source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scratch="$(mktemp -d)"
trap 'rm -rf -- "$scratch"' EXIT
compiler="${CXX:-g++}"
python_bin="${PYTHON_BIN:-python3}"

"$compiler" -std=c++17 -O3 "$source_dir/eight_five_top4.cpp" -o "$scratch/collect"
"$scratch/collect" "$1" >"$scratch/n8_five_top4.txt"
cp "$source_dir/verify_eight_five.py" "$scratch/"
"$python_bin" "$scratch/verify_eight_five.py"
