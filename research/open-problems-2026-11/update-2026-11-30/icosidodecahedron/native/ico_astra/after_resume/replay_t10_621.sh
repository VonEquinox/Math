#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 replay_t9_rank2.py
python3 replay_t9_rank3.py --graph-atlas
python3 t10_rank5_big9.py
python3 cop_decagon_cover.py 8
python3 cop_decagon_cover.py 9
python3 t10_rank5_big8.py
python3 t10_triangle_necessary.py
python3 t10_colored_receiver.py coplanar
python3 t10_triangle_noncoplanar8.py
python3 t10_colored_receiver.py noncoplanar
python3 t10_last8_truegrid.py
python3 t10_last8_balanced_grid.py
python3 t10_last8_exact_pencil.py
python3 t10_last8_compact_pencil_verify.py
python3 t10_last8_pencil_roots.py
python3 t10_last8_uncal_split.py
python3 t10_last8_physical_five.py
python3 - <<'PY'
from pathlib import Path
import json
assert not json.loads(Path("t10_last8_fixed_five.json").read_text())
print("PASS all physical (6,2,1) widths")
PY
