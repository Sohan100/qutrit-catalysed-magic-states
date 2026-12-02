#!/bin/bash
# production decoder (a) on the regenerated chunks after SD6 1e-3, with attempt caps (about 0.5 s per OK shot)
S=@QCAT_ROOT@/studies/BB/soft2
cd @QCAT_ROOT@ && source venv/bin/activate
for job in "SI1000 0.001 170002 100000" "SD6 0.0001 170005 30000" "SI1000 0.0001 170006 30000" \
           "SD6 0.0005 170003 50000" "SI1000 0.0005 170004 50000"; do
  python -u $S/code/run_prod.py $job 2>&1 | grep --line-buffered -v -i "warn\|slice table"
done
echo "$(date +%T) run_prod_all2 finished"
