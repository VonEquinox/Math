#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mode="${1:-primary}"
case "$mode" in primary) core=t10_concurrent_twodense_transverse_small_physical;; cold) core=t10_concurrent_twodense_transverse_small_physical_cold;; row_primary) core=t10_concurrent_twodense_transverse_small_rows;; row_cold) core=t10_concurrent_twodense_transverse_small_rows_cold;; *) exit 2;; esac
marker="final physical spectra"; [[ "$mode" == row_* ]] && marker="live terminal" || :
shift || :
# Individual m,N jobs are atomic; never treat a missing final marker as zero.
run() {
 local m="$1" n="$2" p; p="t10_concurrent_twodense_transverse_small_${mode}_m${m}_N${n}.log"
 if tail -1 "$p" 2>/dev/null | grep -q "$marker"; then return; fi
 python -u "$core.py" --axis "$m" --circuits "$n" > "$p.partial" 2>&1
 tail -1 "$p.partial" | grep "$marker"
 mv "$p.partial" "$p"
}
export -f run; export mode core marker
if [ "$#" -eq 2 ]; then run "$1" "$2"; exit; fi
printf '3 19\n3 20\n3 21\n3 22\n3 23\n3 24\n3 25\n3 26\n2 25\n2 26\n2 27\n2 28\n2 19\n2 20\n2 21\n2 22\n2 23\n2 24\n' | xargs -P "${JOBS:-3}" -n2 bash -c 'run "$@"' _
