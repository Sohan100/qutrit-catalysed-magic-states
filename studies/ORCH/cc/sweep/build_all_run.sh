cd @QCAT_ROOT@/studies/ORCH/cc/sweep && source ../../../../venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one() { nice -n 10 python3 build_sweep.py $1 $2 > logs/build_$1_$2.log 2>&1 && echo "built $1 $2" || echo "FAILED $1 $2"; }
export -f one; mkdir -p logs
echo "== validation p $(date)"
for p in 0.0005 0.001; do for n in SD6 SI1000; do one $n $p; done; done
echo "VALIDATION BUILT $(date)"
for p in $(python3 -c 'import swplan as S; print(" ".join(x for x in S.P_GRID if x not in ("0.0005", "0.001")))'); do for n in SD6 SI1000; do echo "$n $p"; done; done | xargs -P 4 -n 2 bash -c 'one "$0" "$1"'
echo "ALL BUILT $(date)"
