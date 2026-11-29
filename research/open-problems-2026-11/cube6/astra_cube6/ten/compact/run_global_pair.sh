#!/usr/bin/env bash
# Stream complete high geometry through reverse ternary count without storing millions of proof intermediates.
# Requires original whole weight/real geometry prefix hypotheses; reports COMPLETE only when both exit0 and counts agree.
set -euo pipefail
p=${1:?cut count (10 or 11)}; [[ $p == 10 || $p == 11 ]] || exit 2
D=$(cd "$(dirname "$0")" && pwd); RAW=${CUBE6_NONEDGE:-$D/../check-final-full-20261128/rawsmall/nonedge.bin}; OUT=${2:-$D/global-pair-$p}; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
TMP=$(mktemp -d); trap 'rm -f "$TMP/stream" "$TMP/high" "$TMP/pair"; rmdir "$TMP"' EXIT
c++ -O3 -std=c++17 "$D/../short_sparse/strong.cpp" -o "$TMP/high"; c++ -O3 -std=c++17 "$D/high_pair.cpp" -o "$TMP/pair"
mkfifo "$TMP/stream"
"$TMP/pair" "$p" "$RAW" "$TMP/stream" 1 >"$OUT/terminal.log" 2>"$OUT/progress.log" & TERM_PID=$!
(cd "$(dirname "$RAW")" && "$TMP/high" "$p" "$TMP/stream") >"$OUT/prefix.log"
wait "$TERM_PID"
python - "$OUT" <<'PY'
import re,sys
from pathlib import Path
p=Path(sys.argv[1]);a=(p/'prefix.log').read_text();b=(p/'terminal.log').read_text();u=int(re.search('moment-admissible strata (\\d+) subgroup',a).group(1));v=int(re.search('TOTAL roots (\\d+)',b).group(1));assert u==v and 'truncated input records 0'in b;print('COMPLETE full high-to-low stream, input records',u,'= output records',v);print(b.splitlines()[-1]);
PY
