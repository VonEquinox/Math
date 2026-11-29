#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1"&& pwd)
if (($#>=2)); then O=$2; else O=$(mktemp -d); fi
mkdir -p "$O"
c++ -O3 -std=c++17 "$W/twodark_low_ranks_actual_lows_price.cpp" -o "$O/exact"
for c in 82c c0c c28; do
 python3 "$W/low_rank_twodark_hosts.py" "$c" 4 >"$O/host_$c" 2>"$O/host_$c.log"
 for m in 1 4; do
  "$O/exact" "$O/host_$c" 0 100000 "$c" "$m" "$R/evidence/central/templates/lo" >"$O/r4_$c-m$m.log" &
 done
done
wait
for c in 82c c0c c28; do python3 "$W/verify_nested_rank4.py" "$c" "$O/host_$c" "$O/r4_$c-m1.log" "$O/r4_$c-m4.log"; done
