#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
if [ "${ICO_REBUILD_ATLAS:-0}" = 1 ]; then python3 replay_t9_rank3.py --graph-atlas; fi
python3 t10_rank3_w28_m9_flow.py
python3 t10_rank3_w28_m9_planes.py
python3 t10_rank3_w28_m9_raw.py
python3 t10_rank3_w28_m9_slots.py
python3 t10_rank3_w28_m9_local_verify.py
python3 - <<'PY'
from pathlib import Path
import json
for a in ('heavy','slots'): assert json.loads(Path(f't10_rank3_w28_m9_{a}.json').read_text())==[]
print('PASS all width28, M=9 actual residual branches')
PY
