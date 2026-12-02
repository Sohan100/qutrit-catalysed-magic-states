#!/bin/bash
# Reviewer: sigcheck.py over every location of one 1e-3 production PIR, task t of n (location blocks of 1000).
#   run_sig.sh <noise> <seed> <t> <n>
R=@QCAT_ROOT@/studies/BB/pass72b/review
cd $R
source ../../decoders/venv/bin/activate
noise=$1; seed=$2; t=$3; n=$4
pir=../pir/p72b_${noise}_0.001.pir
q=$(cd ../code && python -c "import qrule72; print(qrule72.q0('$noise', 0.001))")
nloc=$(python -c "import json; print(json.load(open('${pir%.pir}.meta.json'))['nloc'])")
i=0
for lo in $(seq 0 1000 $((nloc-1))); do
  if [ $((i % n)) -eq $t ]; then
    hi=$((lo+1000)); [ $hi -gt $nloc ] && hi=$nloc
    [ -f tmp/sig/$noise.$lo.npz ] || nice -n 10 python sigcheck.py $pir $q $lo $hi $seed tmp/sig/$noise.$lo.npz
  fi
  i=$((i+1))
done
echo "task $t done"
