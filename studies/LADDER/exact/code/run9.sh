#!/bin/bash
# LADDER exact, o7c33 SD6: triples (1QT+2QF exact, class 1 and 2 importance-sampled), strat k=2, engine pairs sampled
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact; P=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
F1=$X/runs/f1_o7c33_SD6_0.001.json
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/o7c33_SD6
echo "=== triples 1QT+2QF"
MAXC=300 nice -n 10 python3 $X/code/triples_py.py $P 9e-05 $F1 singles.idx.json singles.jsonl qt16.jsonl t3
echo "=== class 1 triples, importance sample"
SAMPLE=60000 SAMPLE_SEED=11 nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json xl.json xls 8 30000 64
echo "=== class 2 triples"
nice -n 10 python3 $X/code/c2_triples.py $P c3.cands3.json c2t.json 36 53 12 singles.jsonl qt16.jsonl
SAMPLE=20000 SAMPLE_SEED=12 nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json c2t.json c2ts 128 10000 512
echo "=== strat k=2 on catalyst-side locations"
python3 $X/code/mklocs.py $P catlocs.txt
nice -n 10 python3 $X/code/strat_run.py $P 9e-05 $F1 catlocs.txt 2 2000000 31 s2cat 85
nice -n 10 python3 $X/code/strat_check.py s2cat.strat.json singles.idx.json c4.cands4.json singles.sig.json
echo "=== engine pairs, importance sample"
SAMPLE=150000 SAMPLE_SEED=13 nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json c4.cands4.json engs 8 30000 256
echo run9 done
