#!/bin/bash
# independent discovery jobs; success/failure only recorded after exact dual replay.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
one(){
 local k=$1
 set -- ${k//_/ }
 python3 -u polar_value_capacity.py "$@" >"polar_value_capacity_${k}.log" 2>&1 || return
 python3 -u verify_polar_value_capacity.py "$@" table >"polar_value_exact_${k}.log" 2>&1 || return
 python3 -u polar_capacity_coverage.py "/tmp/ico_polar_quota_${k}.dat" "$@" >"polar_integer_build_${k}.log" 2>&1 || return
 if grep -q 'over 11? True' "polar_value_exact_${k}.log"; then return; fi
 /tmp/ico_polar_quotacover 90 <"/tmp/ico_polar_quota_${k}.dat" >"polar_integer_${k}.log" 2>&1 || true
}
(one 0_2_16; one 0_2_8; one 0_2_4)&
(one 0_4_12; one 0_2_18)&
wait
