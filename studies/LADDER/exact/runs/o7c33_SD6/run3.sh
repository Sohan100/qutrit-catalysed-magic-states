source @QCAT_ROOT@/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd @QCAT_ROOT@/studies/LADDER/exact/runs/o7c33_SD6
python3 @QCAT_ROOT@/studies/LADDER/exact/code/subset.py make singles.lists singles.sig.json qt.lists qt.map.json
nice -n 10 @QCAT_ROOT@/studies/LADDER/exact/engine/protosim_x @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir multi lists=qt.lists per=16 seed=2 foot=1 recf=1 out=qt16.raw.jsonl > qt16.engine.json
python3 @QCAT_ROOT@/studies/LADDER/exact/code/subset.py remap qt.map.json qt16.raw.jsonl qt16.jsonl && rm qt16.raw.jsonl
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/cands.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir singles.idx.json cnt singles.jsonl qt16.jsonl
