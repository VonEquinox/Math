#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -r -- "$tmp"' EXIT
python3 t10_concurrent_large_m2_projective_walls.py
node t10_concurrent_large_m3_exact_charts.js
g++ -O3 -std=c++17 t10_concurrent_transverse_large_cold.cpp -o "$tmp/lift"
g++ -O3 -std=c++17 t10_concurrent_transverse_large_tangent.cpp -o "$tmp/tangent"
"$tmp/lift" 3 > t10_concurrent_large_m3_cold_charts.json
"$tmp/lift" 2 > t10_concurrent_large_m2_cold_charts.json
"$tmp/tangent" 2 > t10_concurrent_large_m2_tangent_charts.json
python3 - <<'PY'
import json
def z(f):
    return {tuple(x[:5])+tuple(sorted(x[5:])) for x in json.load(open(f))}
for m,end,i in [(2,'tangent',44872),(3,'exact',4512)]:
    a=z(f't10_concurrent_large_m{m}_cold_charts.json')
    b=z(f't10_concurrent_large_m{m}_{end}_charts.json')
    assert a==b and len(a)==i
print('PASS exactly equal literal orientation catalogs 44872/4512')
PY
for m in 2 3; do python3 "t10_concurrent_large_m${m}_canonical.py"; done
python3 t10_concurrent_large_m3_saturations.py
python3 t10_concurrent_large_m2_saturation.py
for c in 19 20 21; do
  python3 -u t10_concurrent_large_m3_physical.py --circuits "$c" 2>&1 | tee "$tmp/p3-$c"
done
grep -q ' -- 168$' "$tmp/p3-19"
grep -q ' -- 0$' "$tmp/p3-20"
grep -q ' -- 0$' "$tmp/p3-21"
for suffix in '' '_cold'; do
  python3 -u "t10_concurrent_large_m3_exact_rows${suffix}.py" --circuits 19 2>&1 | tee "$tmp/m3rank"
  grep -q 'live terminal 0' "$tmp/m3rank"
done
for c in 19 20 21 22 23; do
  for suffix in '' '_cold'; do
    python3 -u "t10_concurrent_large_m2_physical${suffix}.py" --circuits "$c" 2>&1 | tee "$tmp/p2-$c$suffix"
  done
  primary="$(grep 'final physical spectra' "$tmp/p2-$c")"
  [[ "$primary" == *' -- 0' ]]
  [[ "$primary" == "$(grep 'final physical spectra' "$tmp/p2-${c}_cold")" ]]
done
echo 'PASS: two concurrent dense, small concurrent, and dense transverse completely excluded'
