#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then bash replay_t10_three_failure_directions.sh; fi
python3 t10_s3_three_w22_saturated.py
python3 t10_s3_three_w22_strong.py 0
python3 t10_s3_three_w22_reverse.py
python3 - <<'PY'
from pathlib import Path
assert len(Path('t10_s3_three_w22_saturated_candidates.dat').read_text().splitlines())==16602
for p in ['strong','reverse']:
 assert not Path(f't10_s3_three_w22_{p}_candidates.dat').stat().st_size
print('PASS entire exact-three-direction W22 slope N=21 excluded; N22–25 remain unrestricted here')
PY
