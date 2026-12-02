source @QCAT_ROOT@/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd @QCAT_ROOT@/studies/LADDER/exact/engine && cp protosim_x.cpp protosim_x.v1.cpp && cp src/sim.h src/sim.v1.h && cp protosim_x_new.cpp protosim_x.cpp && cp sim_new.h src/sim.h && nice -n 10 g++ -O3 -march=native -std=c++17 -o protosim_x protosim_x.cpp && echo compiled
cd @QCAT_ROOT@/studies/LADDER/exact/runs/o7c33_SD6
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/pairs_py.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir 9e-05 @QCAT_ROOT@/studies/LADDER/exact/runs/f1_o7c33_SD6_0.001.json singles.idx.json singles.jsonl qt16.jsonl py
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/cands4.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir c3.cands3.json c4 singles.jsonl qt16.jsonl
nice -n 10 python3 @QCAT_ROOT@/studies/LADDER/exact/code/val_lemma.py @QCAT_ROOT@/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir singles.idx.json singles.jsonl qt16.jsonl 300 64 val_lemma.json
