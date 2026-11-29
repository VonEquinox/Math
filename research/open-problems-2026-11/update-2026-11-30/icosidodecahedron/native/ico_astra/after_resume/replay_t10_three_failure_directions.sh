#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_t9_rank3.py --graph-atlas
python3 t10_s3_direction_six.py
python3 t10_s3_direction_six_verify.py
python3 t10_s3_pure_plane_capacity.py
python3 t10_s3_root_pentagons.py
python3 t10_s3_mixed3_threedir.py
python3 t10_s3_mixed3_threedir_broad.py
python3 t10_s3_three_direction_budgets.py
python3 t10_s3_three_direction_refined.py
python3 t10_s3_pure_coplanar_sets.py
python3 t10_s3_three_native_match.py
python3 t10_s3_three_gale_log.py
python3 t10_s3_three_gale_outside.py
python3 t10_s3_three_gale_counts.py
python3 t10_s3_three_gale_counts.py t10_s3_three_gale_outside_detwork.dat
python3 t10_s3_three_w26_saturated.py
python3 t10_s3_three_w26_strong.py
python3 t10_s3_three_w26_reverse.py
python3 - <<'PY'
from pathlib import Path
import json
for a in ('t10_s3_direction_six_survivors','t10_s3_mixed3_threedir_survivors','t10_s3_mixed3_threedir_broad_survivors'):
 assert json.loads(Path(a+'.json').read_text())==[]
O=[]
for p in ('inside','outside'):
 O+=json.loads(Path(f't10_s3_three_gale_{p}_circuits.json').read_text())
assert max(len(a)+len(b)+len(c)for i,t,a,b,c,x in O)==25
for p in ('strong','reverse'):
 assert not Path(f't10_s3_three_w26_{p}_candidates.dat').read_text().strip()
print('PASS exactly-three directions width26/28 excluded; width20/22 not decided')
PY
