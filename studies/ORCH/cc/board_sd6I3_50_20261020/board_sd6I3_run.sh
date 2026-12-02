cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B=$PWD; CC=$B/studies/ORCH/cc; OLD=$B/studies/R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json
echo "== board5_cc sd6I3 $(date)"
nice -n 10 bash studies/ORCH/cc/board5_cc.sh sd6I3 $OLD 2>&1
cat $CC/board_sd6I3_PIG0.txt
echo "== score10 alone"
python3 studies/R10A_si1000g/code/score10.py 'grow:ZM+C' $CC/hist_sd6I3_PIG0_SF0c53.json
echo "== score10 pooled"
python3 studies/R10A_si1000g/code/score10.py 'grow:ZM+C' $CC/hist_sd6I3_PIG0_SF0c53.json $OLD
echo "== score10 old alone"
python3 studies/R10A_si1000g/code/score10.py 'grow:ZM+C' $OLD
echo "BOARD DONE $(date)"
