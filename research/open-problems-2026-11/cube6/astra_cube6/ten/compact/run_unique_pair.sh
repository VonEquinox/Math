#!/usr/bin/env bash
# Run full unordered canonical high placement followed by reverse triangle residue quotas.
# Zero permission is certified only after both complete and the record counts reconcile.
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd); RAW=${CUBE6_NONEDGE:-$D/../check-final-full-20261128/rawsmall/nonedge.bin}; p=${1:?cut count}; [[ $p == 8 || $p == 9 || $p == 10 || $p == 11 ]] || exit 2
OUT=${2:-$D/unique-pair-$p}; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd); fd=$OUT/strata.fifo; test ! -e "$fd"; mkfifo "$fd"; trap 'rm -f "$fd"' EXIT
"$D/high_pair" "$p" "$RAW" "$fd" 1 >"$OUT/terminal.log" 2>"$OUT/progress.log" & TERM_PID=$!
(cd "$(dirname "$RAW")" && "$D/unordered_strong" "$p" "$fd") >"$OUT/prefix.log"
wait "$TERM_PID"
python - "$OUT" <<'PY'
import re,sys
from pathlib import Path
p=Path(sys.argv[1]);a=(p/'prefix.log').read_text();b=(p/'terminal.log').read_text();u=int(re.search('moment-admissible strata (\\d+) subgroup',a).group(1));v=int(re.search('TOTAL roots (\\d+)',b).group(1));assert u==v and 'truncated input records 0'in b;z='COMPLETE full unordered high-to-low stream, '+str(u)+' reconciled.\n'+b.splitlines()[-1]+'\n';(p/'complete.log').write_text(z);print(z,end='')
PY
