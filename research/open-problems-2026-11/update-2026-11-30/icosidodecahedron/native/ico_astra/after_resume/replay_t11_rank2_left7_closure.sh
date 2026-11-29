#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != "--local" ]]; then
 python3 replay_t9_rank3.py --graph-atlas
 python3 t10_s3_pure_coplanar_sets.py
 python3 t11_planar_chart.py
 python3 t11_apply_certified_caps.py
fi
bash replay_t11_rank2_rank7_n20.sh --local
for suffix in "" _reverse; do
 for t in 0 1 2; do
  python3 "t11_rank2_rank7_n21_twogrid${suffix}.py" 9 3 "$t"
  test ! -s "t11_rank2_rank7_n21_93_${t}${suffix}_candidates.dat"
 done
 for t in 0 1; do python3 "t11_rank2_rank7_n21_twogrid${suffix}.py" 6 6 "$t"; done
 python3 "t11_rank2_rank7_n21_66_join${suffix}.py" 1
 test ! -s "t11_rank2_rank7_n21_66_join${suffix}_candidates.dat"
 for pair in '8 2' '6 4'; do
  set -- $pair
  python3 "t11_rank2_rank7_n21_threegrid${suffix}.py" "$1" "$2"
  test ! -s "t11_rank2_rank7_n21_$1$2""1${suffix}_candidates.dat"
 done
 for t in 0 1 2; do
  python3 "t11_rank2_rank7_n21_921${suffix}.py" "$t"
  if [[ "$suffix" == _reverse || "$t" != 1 ]]; then test ! -s "t11_rank2_rank7_n21_921_${t}${suffix}_candidates.dat"; fi
 done
 if [[ -z "$suffix" ]]; then
  python3 t11_rank2_rank7_n21_921_mid.py
  grep -qx '\[\]' t11_rank2_rank7_n21_921_1_mid_survivors.json
 fi
done
for w in 20 22; do
 python3 t11_rank2_rank7_n23_83.py "$w"
 test ! -s "t11_rank2_rank7_n23_83_w${w}_candidates.dat"
 for n in 23 24 25; do
  python3 t11_rank2_rank7_n23_92_pre.py "$w" "$n"
  test ! -s "t11_rank2_rank7_n23_92_pre_w${w}_n${n}_candidates.dat"
 done
 python3 t11_rank2_rank7_n24_911_hall.py "$w"
 test ! -s "t11_rank2_rank7_n24_911_hall_w${w}_n24_candidates.dat"
done
python3 verify_t11_rank2_left7_83.py
python3 verify_t11_rank2_left7_92.py
python3 verify_t11_rank2_left7_911.py
printf '%s\n' 'PASS all width11 fully uncalibrated residual-rank2 ordinary left-rank7'
