#!/bin/bash
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
noise=$1; seed=$2; t=$3; n=$4
SF_NODEC=1 nice -n 10 python single72.py ../tmp/var/dev2_${noise}_0.001.pir 0 ../out/devcensus/dev2_${noise} 1 $seed $t $n > ../logs/devcensus_${noise}_t$t.log 2>&1
