#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../replay/ico_astra"
export PYTHONPATH="$PWD:$PWD/../ico_mining${PYTHONPATH:+:$PYTHONPATH}"
cxx="${CXX:-c++}"
mkdir -p /tmp/ico9sixpure
"$cxx" -std=c++17 -O2 original_gamma_rays_coords.cpp -o /tmp/ico9sixpure/elevenCoords
"$cxx" -std=c++17 -O2 gamma_extreme_rank.cpp -o /tmp/ico_gam_dd_rank
"$cxx" -std=c++17 -O2 gamma_extreme_dd.cpp -o /tmp/ico_gam_dd
"$cxx" -std=c++17 -O3 native_global_balance_capacity_verify.cpp -o /tmp/ico9sixpure/globalBalancedCapB
for f in ico_gall30.dat ico_grid.dat ico_sixP_balances.dat; do
  [ ! -f "../runtime-inputs/$f" ] || { [ ! -e "/tmp/$f" ] && cp "../runtime-inputs/$f" "/tmp/$f" || cmp "../runtime-inputs/$f" "/tmp/$f"; }
done
python - "$PWD/../../proof-objects" "$PWD/.." <<'PY'
from pathlib import Path
import sys,base64
src,dst=map(Path,sys.argv[1:])
for f in src.rglob('*.b64'):
 p=dst/str(f.relative_to(src))[:-4];p.parent.mkdir(parents=True,exist_ok=True);raw=base64.b64decode(f.read_text().strip(),validate=True)
 if p.exists():assert p.read_bytes()==raw
 else:p.write_bytes(raw)
PY
printf '%s\n' 'Core inputs and four native kernels ready. No search was launched.' 'For later commands: export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:../ico_mining'
