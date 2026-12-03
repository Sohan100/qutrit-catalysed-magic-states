#!/bin/bash
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --time=00:30:00
#SBATCH --job-name=qcat-stboards
#SBATCH --output=%x-%j.out
# Build every strat board (one per family, p and K found under R12R_rtcorr/out/sw/strat) in parallel, then score
# each (family, p) of the Dec 2 grid with stratscore.py. Logs and score tables go to sweep/strat/boards_<date>.
#   sbatch --account=<project> stratboards.sbatch <run dir>
# On Dec 2 2026 the 74 boards of the 268-chunk campaign took 1 minute 22 seconds on one Perlmutter node.
set -u
RUN=${1:?usage: sbatch --account=<project> stratboards.sbatch <run dir>}
source $RUN/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
SW=$RUN/studies/ORCH/cc/sweep
OUT=$SW/strat/boards_$(date +%Y%m%d)
mkdir -p $OUT
one() {  # <k dir> <family_p dir>
  k=${1##*/}; fp=${2##*/}; fam=${fp%%_*}; p=${fp#*_}
  q=$(ls -d $2/q* | grep -v -e 'f$' -e '_hoF$' | head -1); q=${q##*/q}
  bash $SW/swboard.sh strat/$k $fam $p $q > $OUT/$k.$fp.log 2>&1
  echo "$k $fam $p q$q exit $? $(grep chunks $OUT/$k.$fp.log)"
}
export -f one; export SW OUT
for kd in $RUN/studies/R12R_rtcorr/out/sw/strat/k*; do
  for d in $kd/*_*; do echo "$kd $d"; done
done | xargs -P 64 -n 2 bash -c 'one "$0" "$1"' | sort
for fam in sd6P siP; do
  for p in 0.0000001 0.000001 0.00001 0.00003 0.0001 0.0002; do
    python $SW/strat/stratscore.py $fam $p > $OUT/score.$fam.$p.txt 2>&1 &
  done
done
wait
cat $OUT/score.*.txt
