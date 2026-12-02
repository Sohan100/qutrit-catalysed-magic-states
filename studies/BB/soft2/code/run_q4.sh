#!/bin/bash
# fourth queue on the decoder core, after run_q3.sh: the held-out 1e6-attempt chunks at 1e-3 with mosd4 and the
# cluster score (the production decoder is too slow for them; mosd4+W20 stands in for the strict rule)
# run_q4.sh <pid to wait for>
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
while kill -0 $1 2>/dev/null; do sleep 30; done
run() { python $S/code/run_dec.py "$@" 2>&1 | grep -v -i "warn"; }
run SD6 0.001 170011 mosd4,clu2b
run SI1000 0.001 170012 mosd4,clu2b
echo "$(date +%T) run_q4 finished"
