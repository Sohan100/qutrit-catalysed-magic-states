cd @QCAT_ROOT@ && source venv/bin/activate && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=$PWD/data/R12R_rtcorr; SW=$PWD/data/ORCH/cc/sweep; T=$R/out/sw/timetest; mkdir -p $T
cd root/home/claude/work/protosim
for spec in 0.03:0.00042 0.1:0.0014; do p=${spec%%:*}; q=${spec##*:}
  s=$(date +%s); timeout 7200 bash $R/code/rcrun.sh $SW/pir/siP_$p/s10qrx_SI1000_$p.pir s10qrx SI1000 $p $q $T/siP_$p 1 x 2000 growth > $T/siP_$p.out 2>&1
  e=$(date +%s); echo "siP p=$p: $((e-s)) s for 2000 attempts, exit $?"; ls $T/siP_$p $T/siP_${p}f 2>/dev/null | head -12
done
