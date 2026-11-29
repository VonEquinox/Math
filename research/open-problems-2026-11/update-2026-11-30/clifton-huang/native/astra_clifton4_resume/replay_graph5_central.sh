#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1" && pwd)
O=${2:-$(mktemp -d)}
mkdir -p "$O"
# Optional but included in full proof: closed chart subcase with 4 constrained rows.
bash "$W/replay_e5_quad_central.sh" "$R" "$O/quad"
python3 "$W/graph_twodark_blocktypes.py" 5 > "$O/blocks"
c++ -O2 -std=c++17 "$W/graph5_true_free_charts.cpp" -o "$O/charts"
"$O/charts" "$O/blocks" > "$O/true-free.log"
python3 "$W/verify_graph5_true_free.py" "$O/true-free.log"
python3 "$W/export_rank7_twodark.py" "$R/evidence/central/small_tables/central_host_orbits.bin.gz" 82c 5 > "$O/graph5" 2>"$O/graph5.log"
python3 "$W/export_graph5_active_packets.py" "$O/true-free.log" "$O/graph5" > "$O/packets" 2>"$O/packets.log"
c++ -O2 -std=c++17 "$W/twodark_graph5_packet_check.cpp" -o "$O/true"
pool=()
for m in 1 4; do
 if [[ "$m" == 1 ]]; then step=354;n=3;else step=213;n=5;fi
 for ((i=0;i<n;i++));do
  "$O/true" "$O/packets" $((i*step)) $(((i+1)*step)) 82c "$m" >"$O/packet_m${m}_${i}.log" &
  pool+=("$!")
 done
done
for p in "${pool[@]}";do wait "$p";done
python3 "$W/verify_e5_all_packets.py" "$O/packets" "$O"/packet_m?_*.log
echo "Evidence files: $O"
