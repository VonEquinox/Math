#!/bin/sh
set -eu
W=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
R=$(CDPATH= cd -- "$1"&& pwd)
O=${2:-$(mktemp -d)}
mkdir -p "$O"
python "$W/verify_odd_pair_projection.py" "$R/astra_clifton4/four_dim_true_catalog/all4_reps.txt" "$R/astra_clifton4/five_dim_true_reps.txt"
python - "$R" "$W" <<'PY'
from pathlib import Path
import sys
R=Path(sys.argv[1]);W=Path(sys.argv[2])
def normal(s,b):
 return [(int(i),int(m),tuple(int(x,b)for x in q))for i,m,*q in map(str.split,s.read_text().splitlines())]
assert normal(R/'evidence/central/small_tables/host5b.txt',10)==normal(W/'central_346_sixblocks.tsv',16)
PY
cp "$W/central_346_sixblocks.tsv" "$O/"
python "$W/rank6_projected_forms.py" "$R/astra_clifton4/five_dim_true_reps.txt" "$O"
cmp "$O/r56dirs.txt" "$R/evidence/central/unconfirmed/r56dirs.txt"
c++ -std=c++17 -O1 "$R/evidence/central/unconfirmed/pmax5.cpp" -o "$O/proj"
c++ -std=c++17 -O1 "$W/rank6_true_assignment.cpp" -o "$O/cap"
c++ -std=c++17 -O1 "$W/central_ordinary_phase.cpp" -o "$O/good"
c++ -std=c++17 -O1 "$W/central_six_exterior_lock.cpp" -o "$O/final"
"$O/proj" "$R/evidence/central/templates" "$R/evidence/central/small_tables/host5b.txt" "$O/caps" "$O/r56dirs.txt"
"$O/cap" "$O/caps" "$O/r56raw.txt" > "$O/rank6_all_weight.log"
for m in 1 4; do
 "$O/good" "$O/central_346_sixblocks.tsv" "$m" >"$O/central_phase_$m.log"
 "$O/final" "$O/central_346_sixblocks.tsv" "$m" >"$O/central_locked_$m.log"
done
python "$W/verify_rank_six_closed.py" "$O"
