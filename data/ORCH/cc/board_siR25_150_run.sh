cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "== SI1000 assemble5_cc $(date)"
nice -n 10 bash data/ORCH/cc/assemble5_cc.sh siR25 data/R12R_rtcorr/data/histSF0c53_R2_5.json 2>&1
echo "BOARD DONE $(date)"
