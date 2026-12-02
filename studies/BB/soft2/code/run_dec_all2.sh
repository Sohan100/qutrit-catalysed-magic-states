#!/bin/bash
# second decoder queue (replaces run_dec_all.sh after its first chunk): adds the multi-ordering OSD (mosd4)
# run_dec_all2.sh <pid to wait for>
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
while kill -0 $1 2>/dev/null; do sleep 20; done
run() { python $S/code/run_dec.py "$@" 2>&1 | grep -v -i "warn"; }
run SD6 0.001 170001 mosd4
run SI1000 0.001 170002 mosd4,osd10_ms,osd0_ms,lsd0_ms,clu2,osd20_ms,osde7_ms,lsd10_ms,osd7_ms,osd10_ps
run SD6 0.0005 170003 mosd4,osd10_ms,osd0_ms,lsd0_ms,clu2
run SI1000 0.0005 170004 mosd4,osd10_ms,osd0_ms,lsd0_ms,clu2
run SD6 0.0001 170005 mosd4,osd10_ms,clu2
run SI1000 0.0001 170006 mosd4,osd10_ms,clu2
echo "$(date +%T) run_dec_all2 finished"
