#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=$(mktemp -d);trap 'rm -rf "$t"' EXIT
python3 t11_pair_grids_inputs.py
python3 q16_theta_ray_lift.py
python3 t11_triangle_gamma_data.py
g++ -O3 -march=native t11_pair_grid24_sat8_all.cpp -o "$t/paired"
"$t/paired" < t11_grid_inputs.dat > t11_pair_grid24_sat8_all_candidates.dat
python3 t11_821_n19_metadata.py
python3 t11_821_n19_live_broad.py
python3 t11_821_n19_wildcards.py
python3 t11_821_n19_wild_verify.py
[ ! -s t11_821_n19_live_broad_survivors.dat ]
[ ! -s t11_821_n19_wildcard_ordinary_candidates.dat ]
grep 'exact equal sums 0' t11_821_n19_wild_verify_result.log
echo PASS all active and inactive cases of q16 t11 8,2,1 N19
