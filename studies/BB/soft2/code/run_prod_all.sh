#!/bin/bash
# production decoder (a) on every regenerated chunk, one process, nice 19
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
grep -v '^#' $S/seeds.txt | while read name noise p n seed; do
  [ -z "$name" ] && continue
  python $S/code/run_prod.py $noise $p $seed 2>&1 | grep -v -i "warn\|slice table"
done
echo "$(date +%T) run_prod_all finished"
