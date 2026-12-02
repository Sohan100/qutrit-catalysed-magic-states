#!/bin/bash
# Exhaustive single-fault test (single72.py, three outcome draws per fault, joint GARI-NMS-8 on every accepted shot)
# of one production PIR, one task of a split over locations.
#   run_single.sh <noise> <p> <seed> <task> <ntasks>
# Output: out/single/sf.<noise>.<p>.t<task>.npz, log logs/single.<noise>.<p>.t<task>.log
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
noise=$1; p=$2; seed=$3; t=$4; n=$5
mkdir -p ../out/single
q=$(python -c "import qrule72; print(qrule72.q0('$noise', $p))")
nice -n 10 python single72.py ../pir/p72b_${noise}_$p.pir $q ../out/single/sf.$noise.$p 3 $seed $t $n > ../logs/single.$noise.$p.t$t.log 2>&1
