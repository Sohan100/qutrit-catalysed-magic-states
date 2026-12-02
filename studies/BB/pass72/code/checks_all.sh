#!/bin/bash
# noiseless checks of the four PIRs (noiseless72.py) and a bounded search for the lightest undetectable logical of
# the SD6 joint mirror (circdist72.py, event sets and mechanism degrees up to 4, one hour, 6 GB)
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
for x in "SD6 0.0005" "SD6 0.001" "SI1000 0.0005" "SI1000 0.001"; do set -- $x
  q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
  python noiseless72.py $P72/pir/p72_$1_$2.pir $q 2000 >> $P72/logs/noiseless.log 2>&1
done
( ulimit -v 6000000; timeout 3600 python circdist72.py $P72/pir/p72_SD6_0.001.pir 9e-5 4 > $P72/logs/circdist.SD6.0.001.log 2>&1 )
