#!/bin/bash
# usage: start_workers.sh N   (run on the node itself); appends "host pid" lines to logs/pids.txt
D=@QCAT_ROOT@/studies/BB/decoders
cd $D/code
for i in $(seq 1 $1); do
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nohup setsid nice -n 19 $D/venv/bin/python run_block.py worker $D/tasks_v2.txt > $D/logs/worker_$(hostname)_$i_$(date +%H%M%S)_$RANDOM.log 2>&1 < /dev/null &
  echo "$(hostname) $! $(date '+%F %T')" >> $D/logs/pids.txt
  sleep 1
done
