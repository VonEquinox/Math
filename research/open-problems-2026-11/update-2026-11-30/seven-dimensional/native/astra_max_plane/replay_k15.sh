#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
# Outputs are ~1 GiB; choose a regular disk location with CHECK_OUTPUT_ROOT when /tmp is small.
root=${CHECK_OUTPUT_ROOT:-${TMPDIR:-/tmp}}
mkdir -p "$root"
out=$(mktemp -d "$root/q15-replay-XXXXXXXX")
printf 'Fresh output: %s\n' "$out"
cxx=${CXX:-c++}
for def in 'q15_sparse_replay.cpp gen' 'q15_packing.cpp upper' 'q22_low_check.cpp lower' 'one_nonunit_high.cpp mix2' 'one_nonunit_secondary.cpp mix4'; do
 set -- $def; "$cxx" -O3 -std=c++17 "$here/$1" -o "$out/$2";done
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-15-plus1.json"
python3 "$here/verify_k22_signatures.py"
python3 "$here/verify_k15_packing.py"
python3 "$here/one_nonunit_types.py" 15 > "$out/types"
[ "$(wc -l < "$out/types")" -eq 5 ]
for z in mix2 mix4;do "$out/$z" 15 "$out/types" "$out/$z" > "$out/$z.log";"$out/lower" "$out/$z-lower.txt" | tee "$out/$z-low.log";grep -q 'instances=9 .*complete_fourth_Walsh_allocations=0 ' "$out/$z-low.log";done
for pair in 1-0 1-1 1-2 0-7 0-6 0-5 0-4 0-3 0-2 0-1 0-0;do
 s=${pair%-*};d=${pair#*-};pre=$out/s${s}d${d}
 # Only generate every candidate orbit here. High/low work is delegated to separate executables.
 "$out/gen" "$pre" "$s" "$d" 0 0 > "$pre-orbit.log" 2> "$pre-stream.log"
 "$out/upper" "$pre-p" "$s" "$d" "$pre-patterns.txt" 0 2000000000 > "$pre-upper.log" 2> "$pre-upper-meta.log"
 "$out/lower" "$pre-p-lower.txt" > "$pre-low.log"
 gen=$(wc -l < "$pre-patterns.txt"); checked=$(sed 's/^checked=//' "$pre-upper-meta.log")
 case "$pair" in
  1-0|1-1) expected=0;; 1-2) expected=2;; 0-7) expected=1;; 0-6) expected=203;;
  0-5) expected=1007;; 0-4) expected=101999;; 0-3) expected=103598;;
  0-2) expected=888112;; 0-1) expected=373579;; 0-0) expected=880772;;
 esac
 [ "$gen" -eq "$expected" ];[ "$gen" -eq "$checked" ];grep -q 'pass_second_Walsh_mod4=0$' "$pre-low.log"
 printf 'singleton=%s pair=%s %s %s\n' "$s" "$d" "$(head -1 "$pre-orbit.log")" "$(cat "$pre-low.log")"
done
if [ "${CHECK_BOTH_HIGH:-0}" = 1 ];then
  "$out/gen" "$out/second-s0d0" 0 0 0 2000000000 > "$out/second-high.log" 2> "$out/second-stream.log"
  "$out/lower" "$out/second-s0d0-lower.txt" | tee "$out/second-low.log"
  grep -q 'instances=1734981 recursion_nodes=2984333 complete_fourth_Walsh_allocations=0 pass_second_Walsh_mod2=0 pass_second_Walsh_mod4=0' "$out/second-low.log"
fi
printf 'All cases independently regenerated in a fresh directory; no 37-plane candidate survives; direct 38-plane upper verified.\n'
