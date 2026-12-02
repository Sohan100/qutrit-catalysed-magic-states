cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SW=studies/ORCH/cc/sweep; fam=$1; p=$2
for q in $(cd $SW && python3 -c "import swplan as S; print(' '.join(S.q_grid('$fam','$p')))"); do
  echo "== q $q"; nice -n 10 bash $SW/swboard.sh train $fam $p $q 2>&1 | tail -3
done
cd $SW && python3 qtune.py $fam $p
