#!/usr/bin/env bash
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$1" && pwd)
if (($#>=2));then O=$2;else O=$(mktemp -d);fi
mkdir -p "$O"
c++ -O2 -std=c++17 "$W/qfivepool_rebuild.cpp" -o "$O/pool"
"$O/pool" f 3f c28 0 "$O/host.bin" 2>"$O/pool.log"
python3 "$W/export_rank7_twodark.py" "$O/host.bin" c28 6 >"$O/graph6" 2>"$O/graph6.log"
python3 "$W/export_c28_last_rank7.py" "$O/graph6" >"$O/last" 2>"$O/last.log"
c++ -O2 -std=c++17 "$W/twodark_graph6_c28_last.cpp" -o "$O/check"
for m in 1 4; do
  for s in 2 3; do
    for t in 0 1 2 3; do
      "$O/check" "$O/last" "$((180*t))" "$((180*(t+1)))" c28 "$m" "$s" >"$O/last_c28_m"$m"_s"$s"_p$t.log" &
    done
    wait
  done
done
(cd "$O";python3 "$W/verify_c28_last.py" last)
