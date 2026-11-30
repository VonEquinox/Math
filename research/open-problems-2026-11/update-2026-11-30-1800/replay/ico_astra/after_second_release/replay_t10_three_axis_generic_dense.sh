#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"; trap 'rm -r -- "$tmp"' EXIT
python3 verify_t10_generic_two_dense_triple_axis_mixed.py
python3 verify_t10_generic_two_dense_triple_axis_mixed_cold.py
python3 verify_t10_generic_two_dense_triple_axis_mixed_ge8.py
python3 verify_t10_triple_axis_dense_w26_eight.py
python3 verify_t10_triple_axis_dense_eight_all_shared.py
python3 t10_dense_eight_cases_with_pairs.py
python3 t10_w26_dense_eight_support.py
python3 t10_w26_dense_eight_support_cold.py
python3 verify_t10_three_axis_mixed_private_eighth.py
python3 verify_t10_three_axis_mixed_private_eighth_cold.py
python3 verify_t10_three_axis_same_sign_eight.py
node t10_three_same_sign_W26_abstract.js
python3 t10_three_same_sign_W26_build.py
for suffix in '' '_cold';do
  python3 -u "t10_three_same_sign_W26_mid$suffix.py" --circuits 25 --width 26 2>&1 | tee "$tmp/m3$suffix"
  grep -q '8448 -- 8448 -- 8448 -- 0' "$tmp/m3$suffix"
done
python3 - <<'PY'
import json
from pathlib import Path
for f in ['t10_generic_two_dense_triple_axis_mixed_survivors.json','t10_generic_two_dense_triple_axis_mixed_cold_survivors.json','t10_w26_dense_eight_support_survivors.json','t10_w26_dense_eight_support_cold_survivors.json','t10_three_axis_mixed_private_eighth_survivors.json','t10_three_axis_mixed_private_eighth_cold_survivors.json']:
    assert json.loads(Path(f).read_text())==[], f
PY
echo 'PASS: three common raw slots, both generic small-size profiles excluded'
