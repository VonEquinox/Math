#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O="${1:-$(mktemp -d)}"; mkdir -p "$O"
"${CXX:-g++}" -std=c++17 -O3 "$D/ten_high_mods_b10.cpp" -o "$O/gen"
"${CXX:-g++}" -std=c++17 -O3 "$D/ten_high_crt_b9fast.cpp" -o "$O/crt"
"${CXX:-g++}" -std=c++17 -O3 "$D/ten_high_six_outsiders.cpp" -o "$O/six"
for u in $(seq 0 5); do for q in $(seq 0 $((5-u))); do
 if (( q+u == 5 )); then "$O/six" "$q" "$u" 68001 >"$O/high_${q}_${u}.txt" 2>"$O/c_${q}_${u}.log"
 else
  for p in 11 13 17 19 23; do "$O/gen" "$q" "$u" "$p" 68001 >"$O/r_${q}_${u}_${p}.txt"; done
  "$O/crt" "$O" "$q" "$u" > "$O/high_${q}_${u}.txt" 2>"$O/c_${q}_${u}.log"
 fi
done; done
"${PYTHON:-python3}" "$D/verify_ten_refine.py" "$O" high
