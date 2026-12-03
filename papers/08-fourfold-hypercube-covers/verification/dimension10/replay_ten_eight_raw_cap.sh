#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)";O="${1:-$(mktemp -d)}";mkdir -p "$O"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_high_raw_card.cpp" -o "$O/replay"
for k in 0 1 2 3;do for q in $(seq 0 "$k");do u=$((k-q));for p in 11 13;do "$O/replay" "$q" "$u" "$p" 769 8 >"$O/r_${q}_${u}_${p}.out";test ! -s "$O/r_${q}_${u}_${p}.out";done;done;done
echo 'PASS: all 20 single-prime/raw-cardinality/true-rank suites empty at 769.'
