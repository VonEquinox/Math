#!/bin/bash
set -euo pipefail
D=$1; R=$2; id=$3
T=$(mktemp -d /tmp/ico_m6_shape.XXXXXX); trap 'rm -rf "$T"' EXIT
python3 "$D/pick.py" "$D/right7_m5_shapes.json" "$id" "$T/test.cnf"
n=0;"$R/ico_mining/external/Cadical/build/cadical" -q -t 6 "$T/test.cnf" "$T/out.drat" >"$T/s.log"||n=$?
if [ "$n" -eq 20 ];then
 /tmp/euler_ico_triple_drattrim "$T/test.cnf" "$T/out.drat" >"$T/c.log"
 grep -Fxq 's VERIFIED' "$T/c.log"
 echo "$id" "$(sha256sum "$T/test.cnf" "$T/out.drat"|awk '{print $1}'|xargs)" VERIFIED
else echo "$id $n OPEN";fi
