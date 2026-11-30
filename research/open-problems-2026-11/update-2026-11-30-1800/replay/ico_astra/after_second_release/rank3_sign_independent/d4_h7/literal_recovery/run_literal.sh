
#!/bin/bash
set -euo pipefail
D=$1; A=$2; R=$3; id=$4; till=$5
export PYTHONPATH="$A" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
T=$(mktemp -d /tmp/ico_D6_prim.XXXXXX); trap 'rm -rf "$T"' EXIT
python3 "$D/d6_true_face_swap.py" "$D/original_remaining_shapes.dat" "$id" "$R/ico_mining/ico_exact.json" "$T/fixture.cnf" --kind 6 --physical-root
code=0; "$R/ico_mining/external/Cadical/build/cadical" -q -t "$till" "$T/fixture.cnf" "$T/proof.drat" >"$T/c.log" || code=$?
if [ "$code" = 20 ];then
 /tmp/euler_ico_triple_drattrim "$T/fixture.cnf" "$T/proof.drat" > "$T/d.log"
 grep -Fxq 's VERIFIED' "$T/d.log"
 echo "$id" "$(sha256sum "$T/fixture.cnf" "$T/proof.drat"|awk '{print $1}'|xargs)" VERIFIED
else echo "$id $code OPEN";fi
