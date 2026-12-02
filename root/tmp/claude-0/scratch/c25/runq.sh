#!/bin/bash
# runq.sh queuefile : run job lines in order (re-reads the file after every job, so lines can be appended)
Q=$1
i=0
while true; do
  line=$(sed -n "$((i+1))p" $Q)
  [ -z "$line" ] && { sleep 60; line=$(sed -n "$((i+1))p" $Q); [ -z "$line" ] && break; }
  i=$((i+1))
  [[ "$line" =~ ^# ]] && continue
  nice -n 19 bash @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/runjob.sh $line
done
echo "QUEUE $Q DONE $(date +%H:%M:%S)"
