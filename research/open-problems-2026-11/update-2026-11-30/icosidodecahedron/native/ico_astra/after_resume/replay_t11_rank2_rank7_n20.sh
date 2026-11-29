#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then
 python3 replay_t9_rank3.py --graph-atlas
 python3 t10_s3_pure_coplanar_sets.py
fi
python3 t11_rank2_rank7_n20.py
python3 t11_rank2_rank7_n20_small.py
python3 t11_rank2_rank7_n20_singleton.py
python3 t11_rank2_rank7_n20_broad.py
python3 t11_rank2_rank7_n20_verify.py
test ! -s t11_rank2_rank7_n20_singleton_candidates.dat
printf '%s\n' 'PASS rank-two fully uncalibrated left-rank7 N20 excluded'
