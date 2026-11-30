#!/bin/bash
set -euo pipefail
D=$1; A=$2; R=$3; id=$4; till=${5:-20}; mode=${6:-0}
export PYTHONPATH="$A" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
T=$(mktemp -d /tmp/ico_m5.XXXXXX); trap 'rm -rf "$T"' EXIT
args=();if [ "$mode" = "1" ];then args=(refined);fi
python3 "$D/right7_m5_native_cnf.py" "$D/right7_m5_shapes.json" "$id" "$T/fixture.cnf" "${args[@]}"
code=0; "$R/ico_mining/external/Cadical/build/cadical" -q -t "$till" "$T/fixture.cnf" "$T/proof.drat" >"$T/c.log" || code=$?
if [ "$code" = 20 ];then
 /tmp/euler_ico_triple_drattrim "$T/fixture.cnf" "$T/proof.drat" > "$T/d.log"
 grep -Fxq 's VERIFIED' "$T/d.log"
 echo "$id" "$(sha256sum "$T/fixture.cnf" "$T/proof.drat"|awk '{print $1}'|xargs)" VERIFIED
else echo "$id $code OPEN";fi
