#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_t9_rank2.py
python3 q16_theta_ray_lift.py
python3 q16_nearopt_cover.py
python3 q16_nearopt_verify.py
python3 q16_raw_circuits.py
python3 t11_66_n16.py
python3 t11_84_n16.py
python3 t11_83_n17_inputs.py
python3 t11_q16_anchors19.py 14
[ ! -s t11_q16_anchor_budget_17_survivors.dat ]
python3 q16_near18_cover.py
python3 q16_near18_verify.py
python3 t11_66_n18.py
python3 - <<'PY'
from pathlib import Path
import json
for i in ('t11_66_n16','t11_84_n16','t11_66_n18'):
 assert not Path(i+'_candidates.dat').read_text().strip()
assert json.loads(Path('t11_83_n17_inputs.json').read_text())['T']==[]
print('PASS four further q16 branches excluded')
PY
