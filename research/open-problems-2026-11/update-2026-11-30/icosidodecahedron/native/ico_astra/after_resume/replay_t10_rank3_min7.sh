#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
if [ "${ICO_REBUILD_ATLAS:-0}" = 1 ]; then python3 replay_t9_rank3.py --graph-atlas; fi
python3 t10_rank3_seven_shorts.py
python3 t10_rank3_seven_l2_flow.py
python3 t10_rank3_m7_axis_flow.py
python3 t10_rank3_m7_raw.py
python3 t10_rank3_m7_actual_slots.py
python3 t10_rank3_m7_verify_slots.py
python3 - <<'PY'
from pathlib import Path
import json
p=Path('.')
assert json.loads((p/'t10_rank3_m7_actual_slots.json').read_text()) == []
print("PASS every exact width20 or22 at the minimal seven-short branch eliminated")
PY
