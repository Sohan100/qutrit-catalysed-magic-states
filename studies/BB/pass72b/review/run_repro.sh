#!/bin/bash
# Reviewer: repro.py on the 1e-3 production chunks (same seeds, logf=1), one after the other.
R=@QCAT_ROOT@/studies/BB/pass72b/review
cd $R
source ../../decoders/venv/bin/activate
for x in "SD6 220105" "SD6 220106" "SD6 220107" "SD6 220108" "SI1000 220113" "SI1000 220114" "SI1000 220115" "SI1000 220116"; do
  set -- $x
  f=tmp/repro/$1.0.001.s$2.json.gz
  [ -f $f ] || nice -n 10 python repro.py $1 0.001 $2 $f
done
echo "repro done"
