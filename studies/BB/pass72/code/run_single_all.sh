#!/bin/bash
# single-fault tests of the four PIRs, one after another (one core)
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
P72=@QCAT_ROOT@/studies/BB/pass72
cd $P72/code
for np in "SD6 0.0005" "SD6 0.001" "SI1000 0.0005" "SI1000 0.001"; do
  set -- $np
  q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
  [ -f $P72/out/single/sf.$1.$2.npz ] || python single72.py $P72/pir/p72_$1_$2.pir $q $P72/out/single/sf.$1.$2 > $P72/logs/single.$1.$2.log 2>&1
done
