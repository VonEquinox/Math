#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 nontransverse_m2_walls.py
python3 -u catalog_nontransverse_exact_v8.py
python3 derive_nontransverse_one_big.py
# Generated primary driver accepts --catalog and --tag; see frozen source.
for n in 19 20 21 22 23 24 25; do
 python3 -u nontransverse_one_big_physical.py --circuits "$n" --catalog nontransverse_all_exact_v8_profiles.json --tag _all
 if [[ "$n" != 21 && "$n" != 25 ]]; then test ! -s "nontransverse_one_big_physical_all_N${n}_candidates.dat"; fi
done
python3 derive_nontransverse_one_big_deep.py
for n in 21 25; do
 python3 -u nontransverse_one_big_deep.py --circuits "$n" --catalog nontransverse_all_exact_v8_profiles.json --tag _all
 test ! -s "nontransverse_one_big_deep_all_N${n}_candidates.dat"
done
