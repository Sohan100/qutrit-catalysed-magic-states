#!/bin/bash
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --job-name=qcat-worker
#SBATCH --output=%x-%j.out
# One queue worker on a whole Perlmutter CPU node. It runs the job files of RUN/jobs/queue, one per thread, and
# exits once the queue has been empty for IDLE seconds.
#   sbatch --account=<project> slurm/worker.sbatch <run dir> [threads] [idle seconds]
# A chunk peaks at 1.3 to 4 GB, so 100 threads stay inside a node's 512 GB.
set -eu
RUN=${1:?usage: sbatch --account=<project> slurm/worker.sbatch <run dir> [threads] [idle seconds]}
THREADS=${2:-100}
IDLE=${3:-600}
source "$RUN/venv/bin/activate"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=256 --cpu-bind=none \
  python "$RUN/scripts/worker.py" run --home "$RUN" --code "$RUN" --threads "$THREADS" --idle-exit "$IDLE"
