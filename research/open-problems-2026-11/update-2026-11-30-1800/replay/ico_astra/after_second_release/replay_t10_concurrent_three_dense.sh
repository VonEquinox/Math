#!/usr/bin/env bash
# Local cold proof for exactly three dense concurrent kernels + one transverse
# actual reverse pair, not an unconditional nonnegative-rank computation.
set -euo pipefail
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -r -- "$work"' EXIT
run(){ python3 -u "$@" 2>&1 | tee "$work/run.log"; }
run t10_s3_concurrent_dense_transverse_charts.py
grep -q 'total 528' "$work/run.log"
run t10_s3_concurrent_dense_transverse_refined.py
run t10_concurrent_w20_additive_rectangles.py
run verify_t10_concurrent_physical_inventory.py
grep -q 'PASS: all 12' "$work/run.log"
run t10_concurrent_dense_pairbudget.py --circuits 19
grep -q 'physical wildcard Hall survivors 0' "$work/run.log"
run t10_concurrent_dense_pairbudget.py --circuits 20
grep -q 'physical wildcard Hall survivors 0' "$work/run.log"
run t10_concurrent_dense_dual_cold.py --circuits 20
grep -q 'physical wildcard Hall survivors 0' "$work/run.log"
if [[ "${1:-}" == "--extra" ]]; then
  run t10_concurrent_dense_dual_loose.py --circuits 19
  grep -q 'physical wildcard Hall survivors 0' "$work/run.log"
  run t10_concurrent_dense_dual_loose.py --circuits 20
  grep -q 'physical wildcard Hall survivors 0' "$work/run.log"
fi
echo 'PASS: concurrent dense transverse-pair branch empty at N=19 and 20'
