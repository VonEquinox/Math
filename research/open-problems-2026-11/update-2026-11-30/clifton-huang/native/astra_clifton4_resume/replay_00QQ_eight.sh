#!/usr/bin/env bash
# Deterministic 12-label finite check of the c28 (eight actual labels) case.
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
O=${1:-$(mktemp -d)}
mkdir -p "$O"
CXX=${CXX:-c++}
"$CXX" -O2 -std=c++17 "$W/qfivepool_rebuild.cpp" -o "$O/host"
"$O/host" f 3f c28 0 "$O/all" 2>"$O/generator.log"
python3 "$W/export_00QQ_fullrank_param.py" "$O/all" c28 >"$O/high" 2>"$O/high-hosts.log"
python3 "$W/low_rank_00QQ_hosts_param.py" c28 >"$O/low" 2>"$O/low-hosts.log"
"$CXX" -O2 -std=c++17 -DC_MASK=0xc28 "$W/fullrank_00QQ_dark_param.cpp" -o "$O/check-full"
"$CXX" -O2 -std=c++17 -DC_MASK=0xc28 "$W/low_00QQ_dark_param.cpp" -o "$O/check-low"
pids=()
for i in 0 1; do
 x=$((i*102)); y=$(((i+1)*102))
 "$O/check-full" "$O/high" "$x" "$y" >"$O/high-$i.log" &
 pids+=("$!")
done
for i in 0 1 2 3 4 5; do
 x=$((i*285)); y=$(((i+1)*285)); if [[ "$i" == 5 ]]; then y=1711; fi
 "$O/check-low" "$O/low" "$x" "$y" >"$O/low-$i.log" &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
python3 "$W/verify_00QQ_eight_logs.py" "$O/high" "$O/low" "$O"/high-[01].log -- "$O"/low-[0-5].log
echo "Proof replay files: $O"
