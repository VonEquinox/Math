#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 t11_pair_grids_inputs.py
python3 t11_six_shared_saturated_all.py
[ ! -s t11_six_shared_saturated_all.dat ]
for a in t11_pair_grid24 t11_pair_grid24_wildcard t11_pair_grid33 t11_pair_grid33_wildcard; do
  g++ -O3 -march=native "$a.cpp" -o "$tmp/$a"
  "$tmp/$a" < t11_grid_inputs.dat > "$tmp/$a.dat"
  [ ! -s "$tmp/$a.dat" ]
done
python3 t11_grid_attain.py
echo PASS exact paired-axis additive capacity bounds including unused forms
