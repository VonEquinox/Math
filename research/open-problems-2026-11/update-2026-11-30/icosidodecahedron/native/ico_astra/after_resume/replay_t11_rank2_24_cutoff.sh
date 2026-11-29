#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 t10_s3_pure_coplanar_sets.py
bash replay_grid33_failure_chart_reduction.sh --local
bash replay_t11_rank2_pure_8plus3.sh
python3 t11_grid_all_direct_six_pure.py
python3 t11_rank2_pure_56_facet.py
python3 t11_grid_6_direct_gauge.py
python3 verify_t11_rank2_pure_56.py
python3 t11_grid_8_native_geometry_any.py
python3 verify_t11_grid_8_physical.py
python3 t11_rank2_mixed821_proper.py
python3 verify_t11_rank2_mixed821.py
python3 finish_t11_rank2_24_cutoff.py
if [[ $# -gt 0 && "$1" == "--include-8plus4-primary" ]]; then
 python3 t11_small4_exact_gauge.py
 python3 t11_grid_8_plane_last_lift.py
 test "$(cat t11_grid_8_plane_last_lift_candidates.json)" = '[]'
fi
