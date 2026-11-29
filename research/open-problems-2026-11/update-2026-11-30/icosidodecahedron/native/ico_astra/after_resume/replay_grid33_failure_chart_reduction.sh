#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then
 python3 t10_s3_pure_coplanar_sets.py
 python3 t11_planar_chart.py
 python3 t11_apply_certified_caps.py
fi
python3 verify_grid33_slice_cop9.py
python3 t11_grid33_all_native_projective.py
python3 verify_grid33_native_rectangles.py
python3 t11_grid33_pure_gauge_audit.py
python3 verify_t11_grid33_exact_nine.py --pure
python3 verify_grid33_pure_gauge_hamming.py 4 4
python3 verify_grid33_two_small_topology.py
python3 verify_grid33_failure_chart_reduction.py
test "$(cat t11_grid33_pure_gauge_survivors.json)" = '[]'
printf '%s\n' 'PASS exact rank-independent two-direction exclusions; 198 -> 90 necessary angular charts'
