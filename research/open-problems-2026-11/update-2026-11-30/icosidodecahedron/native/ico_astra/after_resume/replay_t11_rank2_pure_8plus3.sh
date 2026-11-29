#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
bash replay_t11_proper_eight_facet.sh
python3 t11_grid_8_pure_plane.py
python3 verify_t11_grid_8_pure_plane.py
python3 finish_t11_rank2_pure_8plus3.py
