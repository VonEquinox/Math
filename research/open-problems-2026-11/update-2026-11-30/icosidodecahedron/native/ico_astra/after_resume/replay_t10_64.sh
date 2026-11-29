#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_t9_rank2.py
python3 t10_planar_chart.py
python3 q16_theta_ray_lift.py
python3 q16_nearopt_cover.py
python3 q16_nearopt_verify.py
python3 q16_raw_circuits.py
python3 t10_64_three_grids_exact2.py
python3 t10_64_coherent_sources.py
python3 t10_64_coherent_verify.py
python3 - <<'PY'
from pathlib import Path
assert not Path("t10_64_coherent_sources_candidates.dat").read_text().strip()
assert not Path("t10_64_coherent_verify_candidates.dat").read_text().strip()
print("PASS no t=10 rank2 physical factorization (last 6,4)")
PY
