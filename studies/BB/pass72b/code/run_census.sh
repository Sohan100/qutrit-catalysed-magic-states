#!/bin/bash
# Yield census and single-fault verdict of both noise models from the single-fault files (census72.py).
#   run_census.sh   -> checks/census.<noise>.txt and .json
cd ~/LBL/handoff/qcat/studies/BB/pass72b/code
source ../../decoders/venv/bin/activate
for n in SD6 SI1000; do
  python census72.py ../pir/p72b_${n}_0.001.pir 0.001 ../out/single/sf.$n.0.001 ../checks/census.$n.json > ../checks/census.$n.txt 2>&1
done
cat ../checks/census.SD6.txt ../checks/census.SI1000.txt
