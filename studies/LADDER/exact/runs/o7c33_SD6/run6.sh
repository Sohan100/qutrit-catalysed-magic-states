source @QCAT_ROOT@/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd @QCAT_ROOT@/studies/LADDER/exact/runs/o7c33_SD6
STORE=1 nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/cands3.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir singles.idx.json c3 singles.jsonl qt16.jsonl
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/c2stat.py c3.cands3.json singles.sig.json
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/pairs_py.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir 9e-05 @QCAT_ROOT@/studies/LADDER/exact/runs/f1_o7c33_SD6_0.001.json singles.idx.json singles.jsonl qt16.jsonl py
