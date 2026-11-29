#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 t10_s3_pure_coplanar_sets.py
python3 t11_grid_8_native_geometry.py
python3 t11_grid_8_slice_type_compare.py
python3 t11_grid_8_pure_common_axis.py
python3 t11_grid_8_pure_axes_critical.py
python3 t11_grid_8_pure_facet_linear.py
python3 verify_t11_grid_8_pure_facet.py
