source @QCAT_ROOT@/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd @QCAT_ROOT@/studies/LADDER/exact/engine && nice -n 10 g++ -O3 -march=native -std=c++17 -o protosim_x protosim_x.cpp
cd @QCAT_ROOT@/studies/LADDER/exact/runs/o7c33_SD6
nice -n 10 @QCAT_ROOT@/studies/LADDER/exact/engine/protosim_x @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir multi lists=singles.lists per=4 seed=1 foot=1 recf=1 out=singles.jsonl > singles.engine.json
nice -n 10 @QCAT_ROOT@/studies/LADDER/exact/engine/protosim_x @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir multi lists=qt.lists per=16 seed=2 foot=1 recf=1 out=qt16.raw.jsonl > qt16.engine.json
python3 @QCAT_ROOT@/studies/LADDER/exact/code/subset.py remap qt.map.json qt16.raw.jsonl qt16.jsonl && rm qt16.raw.jsonl
STORE=1 nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/cands2.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir singles.idx.json c2 singles.jsonl qt16.jsonl
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/pairs_py.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir 9e-05 @QCAT_ROOT@/studies/LADDER/exact/runs/f1_o7c33_SD6_0.001.json singles.idx.json singles.jsonl qt16.jsonl py
