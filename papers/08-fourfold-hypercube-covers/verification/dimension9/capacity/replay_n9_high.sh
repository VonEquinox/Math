#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
O="${1:-$(mktemp -d)}"; mkdir -p "$O/non-two"
"${CXX:-g++}" -std=c++17 -O3 "$D/nine_high_all_mods.cpp" -o "$O/generate"
"${CXX:-g++}" -std=c++17 -O3 "$D/nine_high_all_crt.cpp" -o "$O/lift"
for u in {0..4}; do for ((q=0; q<=4-u; q++)); do
 for p in 13 17 19 23; do "$O/generate" "$q" "$u" "$p" 29637 > "$O/n9_allmod_${q}_${u}_${p}.txt"; done
 "$O/lift" "$O" "$q" "$u" 29637 > "$O/high_${q}_${u}.txt" 2> "$O/c_${q}_${u}.log"
 "$O/lift" "$O" "$q" "$u" 32834 all-even > "$O/non-two/high_${q}_${u}.txt" 2> "$O/non-two/c_${q}_${u}.log"
done; done
"${PYTHON:-python3}" "$D/verify_n9_high_endpoint.py" "$O"
"${PYTHON:-python3}" "$D/verify_n9_high_endpoint.py" "$O/non-two" --all-even
