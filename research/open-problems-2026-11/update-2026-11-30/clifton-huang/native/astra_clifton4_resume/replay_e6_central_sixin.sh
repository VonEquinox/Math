#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1" && pwd)
O=${2:-$(mktemp -d)}
mkdir -p "$O"
python3 "$W/export_rank7_twodark.py" "$R/evidence/central/small_tables/central_host_orbits.bin.gz" 82c 6 > "$O/graph6" 2>"$O/graph6.log"
python3 "$W/filter_e6_c_internal.py" "$O/graph6" > "$O/hosts"
c++ -std=c++17 -O2 "$W/twodark_graph6_six_optimized.cpp" -o "$O/check"
pool=()
for m in 1 4; do
 "$O/check" "$O/hosts" 0 20 82c "$m" >"$O/sixinopt_m${m}_0.log" &
 pool+=("$!")
 for i in 0 1 2 3; do
  j=$((20+i*35));k=$((j+35))
  "$O/check" "$O/hosts" "$j" "$k" 82c "$m" >"$O/sixin_exact_m${m}_${i}.log" &
  pool+=("$!")
 done
done
for p in "${pool[@]}";do wait "$p";done
(cd "$O";python3 "$W/verify_e6_sixin_logs.py" hosts 1 4)
