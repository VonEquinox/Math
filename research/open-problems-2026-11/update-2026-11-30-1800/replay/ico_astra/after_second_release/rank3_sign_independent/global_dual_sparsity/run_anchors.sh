#!/bin/bash
set -euo pipefail
ru=$1;rv=$2; mode=$3; obj=$4
T=$(mktemp -d /tmp/ico_global_min.XXXXXX);trap 'rm -rf "$T"' EXIT
export PYTHONPATH="$I" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ARGS=();if [ "$mode" != 0 ];then ARGS=(--private --gates /tmp/root_rank10_minimal_gates.json);fi
python3 "$P/global_dual_primitive_anchors.py" "$R/ico_mining/ico_exact.json" "$AR/ten_nine/k6Native.json" "$T/fixture.cnf" "$ru" "$rv" --objective "$obj" --raw-hall "${ARGS[@]}"
ulimit -f 262144
err=0
"$R/ico_mining/external/Cadical/build/cadical" -q -t 280 "$T/fixture.cnf" "$T/proof.drat" >"$T/log" || err=$?
if [ "$err" = 20 ];then
 /tmp/euler_ico_triple_drattrim "$T/fixture.cnf" "$T/proof.drat" >"$T/d.log"
 grep -Fxq 's VERIFIED' "$T/d.log"
 printf '%s %s %s ' "$ru" "$rv" "$mode"; echo "$(sha256sum "$T/fixture.cnf" "$T/proof.drat"|awk '{print $1}'|xargs) VERIFIED";tail -6 "$T/d.log"
elif [ "$err" = 10 ];then cp "$T/log" "$P/min_${ru}_${rv}_${mode}.model"; echo "$ru $rv $mode SAT_SUPPORT_RELAXATION"; else echo "$ru $rv $mode OPEN $err"; fi
