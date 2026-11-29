#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then
  bash replay_t10_three_failure_directions.sh
  bash replay_t10_three_w20_saturated.sh --local
  bash replay_t10_three_w22_saturated.sh --local
  bash replay_t10_three_one_spare.sh --local
fi
python3 t10_s3_verify_physical_orbits.py
for w in 20 22; do
 for n in $(seq "$((w+1))" 25); do
  if [[ "$w" == 20 && "$n" -le 22 ]]; then
   python3 t10_s3_three_local_orbit.py "$w" "$n" 0
   test ! -s "t10_s3_three_w${w}_n${n}_orbit_candidates.dat"
  else
   python3 t10_s3_three_local_complete.py "$w" "$n" 0
   test ! -s "t10_s3_three_w${w}_n${n}_complete_candidates.dat"
  fi
  python3 t10_s3_three_local_complete.py "$w" "$n" 0 --reverse
  test ! -s "t10_s3_three_w${w}_n${n}_complete_reverse_candidates.dat"
 done
done
printf '%s\n' 'PASS all calibrated-slope budgets for exactly three real failed-row directions'
