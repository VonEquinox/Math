#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -u verify_t10_s3_four_9root_forest.py
python3 -u verify_t10_four_singleton_9root_all_forest.py
python3 -u verify_t10_s3_four_singleton_10root.py
python3 -u t10_s3_four_singleton_9root.py > t10_s3_four_singleton_9root.log 2>&1
python3 -u t10_s3_four_singleton_8root.py > t10_s3_four_singleton_8root.log 2>&1
python3 -u t10_s3_four_singleton_8root_external.py > t10_s3_four_singleton_8root_external.log 2>&1
! grep -q '^C ' t10_s3_four_singleton_8root_external_candidates.dat
python3 -u t10_s3_four_singleton_7root.py > t10_s3_four_singleton_7root.log 2>&1
python3 -u t10_four_singleton_w20_saturated.py
python3 -u t10_four_singleton_w20_w22_joint.py
python3 -u t10_four_singleton_all_exact_deep.py
python3 -u verify_t10_four_singleton_first_hall.py
python3 -u verify_t10_four_singleton_all_exact_reverse.py
python3 -u verify_t10_four_singleton_reconcile.py
if [[ "${1:-}" == "--independent-signs" ]]; then
  python3 rank3_sign_independent/audit_7root_cad.py
  python3 rank3_sign_independent/audit_8_external_vertical.py
  python3 rank3_sign_independent/audit_8root_two_single_cad.py
fi
echo 'PASS four generic true normals with three actual dense receivers, t10,s3'
