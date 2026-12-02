#!/bin/bash
# Reviewer: single-fault test with 3 new outcome draws per fault, SD6 1e-3 then SI1000 1e-3. glaser, one core.
B=@QCAT_ROOT@
R=$B/studies/BB/pass72/review
PY=$B/studies/BB/decoders/venv/bin/python
cd $R
$PY single_resample.py $B/studies/BB/pass72/pir/p72_SD6_0.001.pir 9e-05 3 777 2500 > out_single_resample_SD6_0.001.txt 2>&1
$PY single_resample.py $B/studies/BB/pass72/pir/p72_SI1000_0.001.pir 1.4e-05 3 777 2500 > out_single_resample_SI1000_0.001.txt 2>&1
echo done_single >> $R/run_brk.done
