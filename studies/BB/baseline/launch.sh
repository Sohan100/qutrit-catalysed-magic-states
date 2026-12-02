#!/bin/bash
# usage: bash launch.sh NAME cmd args...   (runs in studies/BB/baseline, 1 thread, nice 19, detached)
cd @QCAT_ROOT@ && source venv/bin/activate && cd studies/BB/baseline || exit 1
name=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p logs
nohup setsid nice -n 19 "$@" > logs/$name.log 2>&1 < /dev/null &
echo "$name PID $! $(hostname) $(date '+%F %T')" | tee -a logs/pids.txt
