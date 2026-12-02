cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "== SD6 board5_cc $(date)"
ONECAP_DB=33 nice -n 10 bash studies/ORCH/cc/board5_cc.sh sd6RA5 studies/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json 2>&1
echo "== score_now $(date)"
bash ~/LBL/handoff_tools/score_now.sh 2>&1
echo "FINAL BOARDS DONE $(date)"
