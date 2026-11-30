#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 verify_t11_pure8_plus4_independent.py
python3 verify_t11_seven_carriers_all.py
python3 verify_t11_seven_carriers_terminal.py
python3 verify_t11_seven_earlier_certificates.py
python3 verify_t11_seven_terminal_farkas.py
if [[ $# -gt 0 && "$1" == "--also-primary" ]]; then
  python3 t11_seven_source_charts.py
  python3 t11_seven_proper_carriers.py
  python3 t11_seven_survivor_small4.py
  python3 t11_seven_physical_extra.py
  python3 t11_seven_joint_exact.py
  test "$(cat t11_seven_joint_exact_candidates.json)" = '[]'
fi
echo "PASS genuine 8+4 and 7+4 both excluded, completing the scoped t=11 s=2 branch"
