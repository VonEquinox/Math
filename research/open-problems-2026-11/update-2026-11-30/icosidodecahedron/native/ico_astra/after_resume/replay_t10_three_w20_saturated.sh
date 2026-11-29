#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then bash replay_t10_three_failure_directions.sh; fi
python3 t10_s3_three_w20_saturated.py
python3 t10_s3_three_w20_strong.py 0
python3 t10_s3_three_w20_reverse.py
python3 - <<'PY'
from pathlib import Path
assert len(Path('t10_s3_three_w20_saturated_candidates.dat').read_text().splitlines())==2754
for p in ['strong','reverse']:
 assert not Path(f't10_s3_three_w20_{p}_candidates.dat').stat().st_size
print('PASS entire exact-three-direction W20 slope N=19 excluded; N20–25 remain unrestricted here')
PY
