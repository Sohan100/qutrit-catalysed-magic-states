cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "== assemble3_cc siP3 $(date)"
nice -n 10 bash data/ORCH/cc/assemble3_cc.sh siP3 data/R12R_rtcorr/data/histSF0cap53_P_1e3.json 2>&1
echo "BOARD DONE $(date)"
