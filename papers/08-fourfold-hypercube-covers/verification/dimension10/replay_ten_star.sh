#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O="${1:-$(mktemp -d)}"; mkdir -p "$O/general" "$O/high"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_star_mods.cpp" -o "$O/gen"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_star_crt.cpp" -o "$O/crt"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_star_high_mod4rank.cpp" -o "$O/four"
"${CXX:-g++}" -O3 -std=c++17 "$D/ten_star_high_six.cpp" -o "$O/six"
for u in $(seq 0 9);do for q in $(seq 0 $((9-u)));do
 for p in 11 13 17 19 23;do "$O/gen" "$q" "$u" "$p" 1269 >"$O/general/r_${q}_${u}_${p}.txt";done
 "$O/crt" "$O/general" "$q" "$u" >"$O/general/high_${q}_${u}.txt" 2>"$O/general/c_${q}_${u}.log"
done;done
"${PYTHON:-python3}" "$D/verify_ten_weight_family.py" "$O/general" star
for k in 0 1 2 3 4 5;do for q in $(seq 0 "$k");do u=$((k-q))
 if ((k==5));then "$O/six" "$q" "$u" 821 >"$O/high/s_${q}_${u}.txt"; test ! -s "$O/high/s_${q}_${u}.txt"
 else for p in 11 13;do "$O/four" "$q" "$u" "$p" 821 >"$O/high/r_${q}_${u}_${p}.txt";test ! -s "$O/high/r_${q}_${u}_${p}.txt";done;fi
done;done
echo 'PASS all 21 four-divisible strata; all 30 joint residue catalogs empty'
