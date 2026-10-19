#!/bin/bash
# Start one qcat worker on the current node. It takes jobs from BASE/jobs/queue (shared by all nodes), runs up to
# THREADS of them at once, and exits after IDLE_EXIT seconds with nothing left to run.
#     BASE=~/LBL/qcat THREADS=32 bash run_worker_node.sh
# Under SLURM, call it from a batch script (one task per node). Create BASE/jobs/STOP to make every worker finish its
# running jobs and exit.
set -eu
BASE=${BASE:-$(cd "$(dirname "$0")" && pwd)}
THREADS=${THREADS:-${SLURM_CPUS_ON_NODE:-$(nproc)}}
IDLE_EXIT=${IDLE_EXIT:-900}
cd "$BASE"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
echo "qcat worker on $(hostname): $THREADS threads, base $BASE"
exec venv/bin/python worker_cluster.py run --home "$BASE" --code "$BASE" --threads "$THREADS" --idle-exit "$IDLE_EXIT"
