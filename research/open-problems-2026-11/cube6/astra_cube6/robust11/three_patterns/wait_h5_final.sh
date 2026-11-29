#!/bin/bash
set -eu
cd "$(dirname "$0")"
while :; do
 if test -s h5slots/b0-a0w4c2e0-merged.log && test -s h5slots/b0-a2w5c0e0-merged.log && test -s h5slots/b1-a0w5c1e1-merged.log; then
  if python -B audit_h5_slot_all.py >h5slots/h5-complete-final.log.tmp; then mv h5slots/h5-complete-final.log.tmp h5slots/h5-complete-final.log;tail -2 h5slots/h5-complete-final.log;break; fi
 fi
 sleep 2
done
