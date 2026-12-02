B=@QCAT_ROOT@; SW=$B/studies/ORCH/cc/sweep
cd $B && source venv/bin/activate
for d in $SW/cult/*_d*_p*/; do
  n=$(basename $d); noise=${n%%_d*}; r=${n#*_d}; d1=${r%%_p*}; p=${r#*_p}
  out=$SW/cult/c3_${noise}_d${d1}_p${p}.json
  [ -e $out ] && continue
  case $p in 0.0002|0.0007|0.001|0.0015|0.003|0.005|0.01) want=$([ $d1 = 3 ] && echo 3 || echo 2);; *) want=1;; esac
  files=$(ls $d*.npz 2>/dev/null | grep -v partial)
  have=$(echo "$files" | grep -c npz)
  if [ "$have" -lt "$want" ]; then echo "SKIP $n have $have of $want"; continue; fi
  echo "$(python3 studies/R8C_confirm/code/c3_hist_files.py $noise $d1 $p $out $files 2>&1 | tail -1)"
done
echo C3ALL_DONE
