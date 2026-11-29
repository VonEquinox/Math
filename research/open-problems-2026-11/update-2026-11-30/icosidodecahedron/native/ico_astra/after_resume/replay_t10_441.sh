#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_t9_rank2.py
python3 replay_t9_rank3.py --graph-atlas
python3 t10_planar_chart.py
python3 t10_graph44.py
python3 t10_grid_terminal.py
python3 t10_44_exact_grid.py
python3 t10_44_actual_residual.py
python3 t10_44_global_coverage.py
python3 t10_44_joint_orbits.py --check
