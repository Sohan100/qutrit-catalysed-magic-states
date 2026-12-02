#!/bin/bash
# Noiseless check (noiseless72.py, engine zero mode, 2,000 shots) of the four production PIRs.
#   run_noiseless.sh <seed>      -> checks/noiseless.jsonl
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
mkdir -p ../checks
for np_ in "SD6 0.0005" "SD6 0.001" "SI1000 0.0005" "SI1000 0.001"; do
  set -- $np_ $1
  q=$(python -c "import qrule72; print(qrule72.q0('$1', $2))")
  nice -n 10 python noiseless72.py ../pir/p72b_$1_$2.pir $q 2000 $3 >> ../checks/noiseless.jsonl 2>> ../logs/noiseless.log
  shift 2
done
