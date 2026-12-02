#!/bin/bash
# third hertz core, after the single-fault tests: pair tests (SD6 1e-3 and SI1000 1e-3 PIRs), the screening log, then
# the stage queue
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
while kill -0 $1 2>/dev/null; do sleep 30; done
mkdir -p $P72/out/pairs
python pairs72.py $P72/pir/p72_SD6_0.001.pir 9e-5 $P72/out/pairs/pairs.SD6.0.001.json 20000 1 2 > $P72/logs/pairs.SD6.0.001.log 2>&1
python pairs72.py $P72/pir/p72_SI1000_0.001.pir 1.4e-5 $P72/out/pairs/pairs.SI1000.0.001.json 20000 1 2 > $P72/logs/pairs.SI1000.0.001.log 2>&1
./screen_all.sh > $P72/logs/screen_all.log 2>&1
./runq72.sh $P72/code/queue_stage.txt
