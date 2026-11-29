#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then bash replay_t10_three_failure_directions.sh; fi
for w in 20 22; do
  python3 t10_s3_three_spare.py "$w" 0
  python3 t10_s3_three_spare.py "$w" --reverse
  test ! -s "t10_s3_three_w${w}_spare_candidates.dat"
  test ! -s "t10_s3_three_w${w}_spare_reverse_candidates.dat"
done
printf '%s\n' 'PASS exactly-three-direction one-spare layers W20 N20 and W22 N22 fully excluded'
