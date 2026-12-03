#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O="${1:-$(mktemp -d)}"; mkdir -p "$O"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_star_deep_mod8rank.cpp" -o "$O/eight"
for k in 0 1 2 3 4; do for q in $(seq 0 "$k"); do u=$((k-q)); for p in 11 13; do "$O/eight" "$q" "$u" "$p" 612 >"$O/r_${q}_${u}_${p}.txt"; test ! -s "$O/r_${q}_${u}_${p}.txt";done;done;done
for t in verify_six_four_common_split.py verify_six_four_true_pivot.py verify_six_hasse_cross_coefficients.py verify_six_shared_pair_repair.py; do "${PYTHON:-python3}" "$D/$t";done
echo 'PASS 30 empty residue strata above 611 and four exact lower-height checks'
