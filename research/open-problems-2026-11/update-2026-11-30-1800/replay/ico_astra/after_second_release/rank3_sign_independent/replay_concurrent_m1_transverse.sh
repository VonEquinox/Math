#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -u concurrent_m1_chords.py
python3 -u concurrent_m1_transverse_heights.py
python3 derive_concurrent_m1_physical.py
for n in 19 20 23 24; do
 python3 -u concurrent_m1_transverse_physical.py --circuits "$n"
 if [[ "$n" != 24 ]]; then test ! -s "concurrent_m1_transverse_physical_N${n}_candidates.dat"; fi
done
python3 derive_concurrent_m1_deep.py
python3 -u concurrent_m1_transverse_deep.py --circuits 24
test ! -s concurrent_m1_transverse_deep_N24_candidates.dat
