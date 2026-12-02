cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B=$PWD; C8=$B/data/R8C_confirm; CC=$B/data/ORCH/cc; OLD=$B/data/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json
echo "== SD6 board5_cc $(date)"
ONECAP_DB=33 nice -n 10 bash data/ORCH/cc/board5_cc.sh sd6RA5 $OLD 2>&1
SD6C="--c3 $C8/data/cult/c3_uniform_d3_p0.0005.json --c5 $C8/data/cult/c3_uniform_d5_p0.0005.json --finj3 0.0934 --finj5 0.0936"
G=0.6424,0.6539,0.6561,0.6596,0.6752,0.69,0.70,0.7126
cd root/home/claude/work/protosim
echo "######## SD6 5e-4 new pool alone (SF0 cap 53)"
python3 $C8/code/score8c.py --ours $CC/hist_sd6RA5_PIG0_SF0c53.json $SD6C --grid $G --json $CC/hist_sd6RA5_PIG0_SF0c53.score.json
echo "######## SD6 5e-4 pooled with the old 6.0M"
python3 $C8/code/score8c.py --ours $CC/hist_sd6RA5_PIG0_SF0c53.json,$OLD $SD6C --grid $G --json $CC/hist_sd6RA5_PIG0_SF0c53_pooled.score.json
echo "BOARD DONE $(date)"
