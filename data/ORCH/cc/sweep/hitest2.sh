cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=$PWD/data/R12R_rtcorr; SW=$PWD/data/ORCH/cc/sweep; T=$R/out/sw/timetest2; mkdir -p $T
cd root/home/claude/work/protosim
for fam in sd6P siP; do case $fam in sd6P) n=SD6; st=s8frx; fl=none; q0=0.09;; siP) n=SI1000; st=s10qrx; fl=x; q0=0.014;; esac
 for p in 0.01 0.02 0.03 0.05 0.1; do q=$(python3 -c "print('%.3g' % ($q0*$p))")
  s=$(date +%s); timeout 3600 bash $R/code/rcrun.sh $SW/pir/${fam}_$p/${st}_${n}_$p.pir $st $n $p $q $T/${fam}_$p 7 $fl 20000 growth > /dev/null 2>&1
  e=$(date +%s); sp=$(cat $T/${fam}_$p/*.split.log 2>/dev/null | head -1); acc=$(grep -h "accept\|kept\|n_acc" $T/${fam}_$p/*.r2iC.log 2>/dev/null | head -1 | cut -c1-80)
  echo "$fam p=$p: $((e-s)) s, split [$sp], pass [$acc], err $(ls $T/${fam}_$p*/*.err 2>/dev/null | wc -l)"
 done; done
echo HITEST2 DONE
