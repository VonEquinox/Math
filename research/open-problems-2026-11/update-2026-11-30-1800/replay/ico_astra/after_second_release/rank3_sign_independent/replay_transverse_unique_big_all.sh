#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
bash replay_concurrent_m1_transverse.sh
python3 -u concurrent_m2_transverse_profiles.py
python3 -u concurrent_m2_small_chords.py
python3 derive_concurrent_m2_physical.py
for n in 19 20 22 23 24; do
 python3 -u concurrent_m2_transverse_physical.py --circuits "$n"
 test ! -s "concurrent_m2_transverse_physical_N${n}_candidates.dat"
done
node concurrent_m3_transverse_circuits.js
if [[ "${1:-}" == --cold ]]; then
 python3 derive_concurrent_m2_cold.py
 for n in 19 20 22 23 24; do
   python3 -u concurrent_m2_transverse_cold.py --circuits "$n"
   test ! -s "concurrent_m2_transverse_cold_N${n}_candidates.dat"
 done
fi
