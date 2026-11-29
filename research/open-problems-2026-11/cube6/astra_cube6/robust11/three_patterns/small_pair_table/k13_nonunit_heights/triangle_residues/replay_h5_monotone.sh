#!/bin/sh
set -eu
D=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
for f in h5_fractional_elementary.py audit_monotone_h5_targets.py audit_monotone_upper_9_14.py monotone_upper_targets.py monotone_upper_quartic.py monotone_upper_final17.py monotone_upper_physical_control.py; do
 python3 -B "$D/$f"
done
