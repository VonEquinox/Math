set -eu
T=$(mktemp -d /tmp/d6_pair_anon.XXXXXX);trap 'rm -rf "$T"' EXIT
num=$1
python3 "$D/anonymous_pair.py" "$D" "$num" "$T/fixture.cnf"
rc=0; "$R/ico_mining/external/Cadical/build/cadical" -q -t 55 "$T/fixture.cnf" "$T/proof.drat" >"$T/c.log" || rc=$?
if [ "$rc" = 20 ];then
 /tmp/euler_ico_triple_drattrim "$T/fixture.cnf" "$T/proof.drat" >"$T/d.log"
 grep -Fxq 's VERIFIED' "$T/d.log"
 echo "$num $(sha256sum "$T/fixture.cnf" "$T/proof.drat"|awk '{print $1}'|xargs) VERIFIED"
else echo "$num $rc OPEN";fi
