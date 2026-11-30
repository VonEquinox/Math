#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -u generic_one_big_sweep.py
python3 -u generic_one_big_dedup.py
python3 -u generic_one_big_N19_physical.py
test ! -s generic_one_big_N19_physical_remaining.dat
python3 -u generic_one_big_N20_physical.py
test ! -s generic_one_big_N20_physical_remaining.dat
python3 -u one_big_physical_copflow.py
if [[ "${1:-}" == --all ]]; then
 for n in 19 20 21 22 23 24; do
  python3 -u generic_one_big_wide_physical.py --circuits "$n"
  if [[ "$n" != 21 && "$n" != 24 ]]; then test ! -s "generic_one_big_wide_physical_N${n}_candidates.dat"; fi
 done
 python3 derive_generic_deep.py
 for n in 21 24; do
  python3 -u generic_one_big_wide_deep.py --circuits "$n"
  test ! -s "generic_one_big_wide_deep_N${n}_candidates.dat"
 done
fi
