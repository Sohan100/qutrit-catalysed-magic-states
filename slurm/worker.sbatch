#!/bin/bash
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --job-name=qcat-worker
#SBATCH --output=%x-%j.out
# One queue worker per Perlmutter CPU node, all sharing RUN/jobs/queue. Each worker runs one job per thread and exits
# once the queue has been empty for IDLE seconds.
#   sbatch --account=<project> [--nodes=N] [--qos=debug --time=00:30:00] slurm/worker.sbatch <run dir> [threads] [idle]
# A chunk peaks at 1.3 to 4 GB, so 90 to 100 threads stay inside a node's 512 GB. Jobs still running when the job
# hits its time limit stay in RUN/jobs/running; scripts/requeue_running.sh moves them back once no worker is left.
set -eu
RUN=${1:?usage: sbatch --account=<project> slurm/worker.sbatch <run dir> [threads] [idle seconds]}
THREADS=${2:-100}
IDLE=${3:-600}
source "$RUN/venv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
# Without an explicit task count srun starts one task on one node of a multi-node allocation.
N=$SLURM_JOB_NUM_NODES
srun --nodes=$N --ntasks=$N --ntasks-per-node=1 --cpus-per-task=256 --cpu-bind=none \
  python "$RUN/scripts/worker.py" run --home "$RUN" --code "$RUN" --threads "$THREADS" --idle-exit "$IDLE"
