#!/bin/bash
# LADDER exact, o7c33 SD6: lemma validation, triples (three families), strat k=2 cross-check, then the engine pairs
B=@QCAT_ROOT@; X=$B/studies/LADDER/exact; P=$B/studies/LADDER/pir/o7c33/o7c33_SD6_0.001.pir
F1=$X/runs/f1_o7c33_SD6_0.001.json
source $B/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd $X/runs/o7c33_SD6
echo "=== lemma validation (same engine streams)"
nice -n 10 python3 $X/code/val_lemma.py $P singles.idx.json singles.jsonl qt16.jsonl 400 32 val_lemma.json
echo "=== triples 1QT+2QF"
nice -n 10 python3 $X/code/triples_py.py $P 9e-05 $F1 singles.idx.json singles.jsonl qt16.jsonl t3
echo "=== class 1 triples"
nice -n 10 python3 $X/code/xl_triples.py $P singles.idx.json xl.json 25 53 12 singles.jsonl qt16.jsonl
nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json xl.json xl 4 50000 64
echo "=== class 2 triples"
nice -n 10 python3 $X/code/c2_triples.py $P c3.cands3.json c2t.json 36 53 12 singles.jsonl qt16.jsonl
nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json c2t.json c2t 128 20000 512
echo "=== strat k=2 on catalyst-side locations"
python3 $X/code/mklocs.py $P catlocs.txt
nice -n 10 python3 $X/code/strat_run.py $P 9e-05 $F1 catlocs.txt 2 2000000 31 s2cat 85
nice -n 10 python3 $X/code/strat_check.py s2cat.strat.json singles.idx.json c4.cands4.json singles.sig.json
echo "=== engine pairs (per 4)"
nice -n 10 python3 $X/code/pairs_eng.py $P 9e-05 $F1 singles.idx.json c4.cands4.json eng 4 50000 256
nice -n 10 python3 $X/code/sumpairs.py singles.idx.json 0.001 --py py.pairs_py.json --eng eng.eng.json --out pairs.sum.json | head -40
echo run8 done
