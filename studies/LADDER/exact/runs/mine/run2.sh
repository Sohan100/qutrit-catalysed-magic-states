B=@QCAT_ROOT@; X=$B/studies/LADDER/exact
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/mine
P5=$B/studies/LADDER/pir/o5c33/o5c33_SD6_0.001.pir; P7=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
[ -f $X/runs/f1_o5c33_SD6_0.001.json ] || nice -n 10 python3 $X/code/dec.py fit $P5 9e-05 $B/studies/LADDER/out/o5c33_SD6_0.001/o5c33_SD6_0.001.s200003.jsonl.gz $X/runs/f1_o5c33_SD6_0.001.json
nice -n 10 python3 $X/code/minimize.py $P5 9e-05 $X/runs/f1_o5c33_SD6_0.001.json o5c33_SD6_0.001.json min_o5c33_SD6_0.001.json 30 64
nice -n 10 python3 $X/code/minimize.py $P7 9e-05 $X/runs/f1_o7c33_SD6_0.001.json o7c33_SD6_0.001.json min_o7c33_SD6_0.001.json 30 64
