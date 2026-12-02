#!/bin/bash
# R8C3 cloud loop with claims: several loops may share one list.  A job is taken by mkdir <job>.claim (atomic) and
# skipped when the claim exists.  Stop a loop by killing its PID (printed at start) and its crun child by PID.
L=$1
echo "cloop2 $$ start $(date +%H:%M:%S) list $L"
while read -r j; do
  [ -z "$j" ] && continue
  mkdir "$j.claim" 2>/dev/null || continue
  b=$(basename "$j" .json)
  if python3 @QCAT_ROOT@/studies/R8C_confirm/code/crun.py "$j" "${j%.json}.log"; then touch "$j.done"; echo "done $b $(date +%H:%M:%S)"; else echo "FAILED $b $(date +%H:%M:%S)"; fi
done < "$L"
echo "cloop2 $$ end $(date +%H:%M:%S)"
