#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scratch="$(mktemp -d)"
trap 'rm -rf -- "$scratch"' EXIT
python_bin="${PYTHON_BIN:-python3}"
compiler="${CXX:-g++}"

cd "$scratch"
cp "$source_dir"/eight_odd_{model,seeds}.py .
"$compiler" -std=c++17 -O3 "$source_dir/eight_odd_high.cpp" -o make_seeds
"$compiler" -std=c++17 -O3 "$source_dir/eight_odd_solve.cpp" -o check_bases
"$python_bin" eight_odd_model.py
./make_seeds n8_odd_model.txt n8_odd_high.txt
"$python_bin" eight_odd_seeds.py

for modulus in 3 1009; do
    args=(n8_odd_model.txt n8_odd_seeds.txt)
    if [[ "$modulus" == 1009 ]]; then
        args+=(independent)
    fi
    ./check_bases "${args[@]}" 2>stats.txt
    cat stats.txt
    grep -Fx "anchors 130 all 43848808 eleven-six 40435 rank survivors 0 mod $modulus" stats.txt >/dev/null
done
