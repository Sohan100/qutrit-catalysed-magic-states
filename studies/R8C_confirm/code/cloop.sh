#!/bin/bash
# R8C3 cloud loop: run the job JSONs listed in $1 one after another with crun.py; a job is skipped when <job>.done exists.
# Stop it by killing its PID (printed at start) and the crun child by PID.
L=$1
echo "cloop $$ start $(date +%H:%M:%S) list $L"
while read -r j; do
  [ -z "$j" ] && continue
  [ -e "$j.done" ] && continue
  b=$(basename "$j" .json)
  if python3 @QCAT_ROOT@/studies/R8C_confirm/code/crun.py "$j" "${j%.json}.log"; then touch "$j.done"; echo "done $b $(date +%H:%M:%S)"; else echo "FAILED $b $(date +%H:%M:%S)"; fi
done < "$L"
echo "cloop $$ end $(date +%H:%M:%S)"
