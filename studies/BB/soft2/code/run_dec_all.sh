#!/bin/bash
# plug-in decoders on every OK row of the regenerated chunks, one process at a time, nice 19
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
run() { python $S/code/run_dec.py "$@" 2>&1 | grep -v -i "warn"; }
ALL=osd10_ms,osd0_ms,lsd0_ms,clu2,osd20_ms,osde7_ms,lsd10_ms,osd7_ms,osd10_ps
run SD6 0.001 170001 $ALL
run SI1000 0.001 170002 $ALL
run SD6 0.0005 170003 osd10_ms,osd0_ms,lsd0_ms,clu2,osd20_ms
run SI1000 0.0005 170004 osd10_ms,osd0_ms,lsd0_ms,clu2,osd20_ms
run SD6 0.0001 170005 osd10_ms,lsd0_ms,clu2
run SI1000 0.0001 170006 osd10_ms,lsd0_ms,clu2
echo "$(date +%T) run_dec_all finished"
