#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1" && pwd)
O=${2:-$(mktemp -d)}
mkdir -p "$O"
python3 "$W/graph_twodark_blocktypes.py" 5 > "$O/blocks"
c++ -O2 -std=c++17 "$W/graph5_twodark_charts.cpp" -o "$O/charts"
"$O/charts" "$O/blocks" > "$O/chart.log"
python3 "$W/verify_graph5_twodark_log.py" "$O/chart.log"
python3 "$W/test_four_active_contraction.py" "$O/chart.log" > "$O/contractions.log"
python3 "$W/export_rank7_twodark.py" "$R/evidence/central/small_tables/central_host_orbits.bin.gz" 82c 5 > "$O/graph5" 2>"$O/graph5.log"
python3 "$W/export_graph5_four_active.py" "$O/graph5" > "$O/quad" 2>"$O/quad.log"
c++ -O2 -std=c++17 "$W/twodark_e5_four_active.cpp" -o "$O/true"
"$O/true" "$O/quad" 0 10000 82c 1 > "$O/m1.log" &
a=$!
"$O/true" "$O/quad" 0 10000 82c 4 > "$O/m4.log" &
b=$!
wait "$a"
wait "$b"
python3 "$W/verify_e5_quad_log.py" "$O/quad" "$O/m1.log" "$O/m4.log"
