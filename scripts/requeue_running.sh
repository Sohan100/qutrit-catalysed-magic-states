#!/bin/bash
# Move the jobs a killed worker left in RUN/jobs/running back to RUN/jobs/queue. A worker renames queue/<job>.json to
# running/<host>__<job>.json when it starts a job, so a worker that dies (a SLURM time limit, a node failure) leaves
# its jobs there. Run this only when no worker is running on the queue; a running worker's jobs would be run twice.
#   bash scripts/requeue_running.sh <run dir> [--dry]
set -eu
RUN=${1:?usage: requeue_running.sh <run dir> [--dry]}
J=$RUN/jobs
n=0
for f in "$J"/running/*__*.json; do
  [ -e "$f" ] || continue
  job=${f##*/}; job=${job#*__}
  echo "requeue $job"
  [ "${2:-}" = --dry ] || mv "$f" "$J/queue/$job"
  n=$((n + 1))
done
echo "$n jobs"
