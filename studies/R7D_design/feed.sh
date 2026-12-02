#!/bin/bash
# move R7D jobs into the queue until 12 R7D jobs are queued: staging_hi/ first (name order), then staging/
Q=$HOME/mnt/qcat/jobs/queue
B=$HOME/mnt/qcat/studies/R7D_design
n=$(ls $Q | grep -c R7D)
for S in $B/staging_hi $B/staging; do
  for f in $(ls $S | sort); do
    [ $n -ge 12 ] && break 2
    mv $S/$f $Q/ && n=$((n+1)) && echo queued $f
  done
done
echo "R7D queued: $n, staging_hi left: $(ls $B/staging_hi | wc -l), staging left: $(ls $B/staging | wc -l)"
