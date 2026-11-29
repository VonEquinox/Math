#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1" && pwd)
O=${2:-$(mktemp -d)}
mkdir -p "$O"
python3 "$W/export_rank7_twodark.py" "$R/evidence/central/small_tables/central_host_orbits.bin.gz" 82c 6 > "$O/graph6" 2>"$O/host.log"
python3 "$W/filter_e6_c_internal.py" "$O/graph6" > "$O/in"
c++ -O2 -std=c++17 "$W/twodark_e6_cin_s4.cpp" -o "$O/check"
for m in 1 4; do "$O/check" "$O/in" 0 10000 82c "$m" > "$O/check-m$m.log"; done
python3 "$W/verify_e6_cin_s4.py" "$O/in" "$O/check-m1.log" "$O/check-m4.log"
