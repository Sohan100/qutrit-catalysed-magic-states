# Volume runs for cultivation at every p of swplan.P_GRID, both noise models, d1 = 3 and 5. Two lanes in parallel.
B=@QCAT_ROOT@; O=$B/studies/ORCH/cc/sweep/cultvol
cd $B && source venv/bin/activate
lane() {
  s=$1; shift
  for job in "$@"; do
    set -- $job; noise=$1; d1=$2; p=$3
    echo "$s $noise $d1 $p $(date '+%F %T')" >> $O/seeds.txt
    nice -n 19 python3 $O/cv_one.py --noise $noise --d1 $d1 --p $p --seed $s --shots 400000 --max_seconds 900 --out_dir $O >> $O/lane.log 2>&1
    s=$((s+2))
  done
}
J=(); for p in 0.0001 0.0002 0.0003 0.0005 0.0007 0.001 0.0015 0.002 0.003 0.005 0.01; do for n in uniform SI1000; do for d in 3 5; do J+=("$n $d $p"); done; done; done
A=(); Bv=(); i=0; for j in "${J[@]}"; do if [ $((i%2)) = 0 ]; then A+=("$j"); else Bv+=("$j"); fi; i=$((i+1)); done
lane 190001 "${A[@]}" & lane 190002 "${Bv[@]}" & wait
echo CV_ALL_DONE >> $O/lane.log
