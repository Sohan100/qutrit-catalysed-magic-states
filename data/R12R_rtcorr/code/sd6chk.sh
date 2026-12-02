#!/bin/bash
# R12R2: SD6 check run of an s8f-family design (RC aware): census (single) or pairs (strat k=2, optional locs), pass
# level and growth into 11x11 without growth noise, SF0 rows, failures classified by preparation rule (sd6cls.py).
#   sd6chk.sh <pir> <out dir> <single|strat> <shots> <seed> [locs file|-] [p] [q] [design]
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
DP=$1; C=$2; mode=$3; shots=$4; seed=$5; locs=${6:--}; p=${7:-0.0005}; q=${8:-2.1e-05}; des=${9:-s8frx}
mkdir -p $C ${C}f $C/u $C/uf; T=$C/$des.SD6.$p.s$seed
cd $P
if [ ! -f $T.engine.json ]; then
  if [ $mode = single ]; then
    $R/engine/protosim_r12 $DP single samples=2 dump=1 out=$C/raw.jsonl > $C/single.json
    python3 @QCAT_ROOT@/data/R7D_design/code/conv_single.py $C/raw.jsonl $C/rows > $C/conv.log && rm -f $C/raw.jsonl
  else
    LK=""; [ "$locs" != - ] && LK="locs=$locs"
    $R/engine/protosim_r12 $DP strat k=2 shots=$shots seed=$seed abort=0 $LK logf=1 out=$C/rows.jsonl > $C/raw.engine.json
  fi
  python3 $R/code/splitsd6.py $DP $C/rows.jsonl $T.jsonl $T.flag.jsonl > $C/split.log
  n=$(wc -l < $C/rows.jsonl); nb=$(wc -l < $T.jsonl)
  echo '{"agg":{"shots":'$n',"counts":{"accepted":0,"completed":'$nb',"aborted":'$((n-nb))'},"abort_hist":{"1000000":'$((n-nb))'}}}' > $T.engine.json
  grep -q 'RTDEC LUT3 95' $DP && python3 $R/code/rcfilter.py $T $DP >> $C/split.log
  rm -f $C/rows.jsonl
fi
n=$(python3 -c "import json; print(json.load(open('$T.engine.json'))['agg']['shots'])")
[ -f $T.jsonl.q$q.npz ] || python3 $R/code/rc_run.py @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $DP $T.jsonl $n layers $q q$q > $T.t60t.log 2>&1
[ -f $T.r2iC.npz ] || R2I_NOVOL=1 python3 $R/code/rc_run.py $S/stage.py pass $T $DP $q $des SD6
[ -f $T.rcest.npz ] || python3 $R/code/rcest.py $DP $T > $T.rcest.log 2>&1
[ -f ${C}f/$(basename $T).r2iG.npz ] || R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 9000 env STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1= python3 $R/code/rc_run.py $S/stage.py growth "$T::${C}f/$(basename $T)" $DP $q $des SD6 p=$p
python3 $R/code/pairfails.py $T ${C}f/$(basename $T) > $C/fails.log
U=$C/u/$(basename $T)
[ -f $U.added.json ] || python3 $Y/code/mkunion.py $DP $T.jsonl $T.flag.jsonl $n $U SF0 > $U.mk.log 2>&1
[ -f $U.t60s.npz ] || python3 $R/code/rc_run.py $Y/code/t60s.py $DP $U.jsonl $n $U.added.json $U.t60s.npz $q > $U.t60s.log 2>&1
[ -f $C/uf/$(basename $U).r2iG.npz ] || R11Y_SUBSET=$U.added.json R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 7200 env STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1= python3 $R/code/rc_run.py $S/stage.py growth "$U::$C/uf/$(basename $U)" $DP $q $des SD6 p=$p
python3 $Y/code/chkcount.py $U $C/uf/$(basename $U) > $C/sf0check.json
python3 $R/code/sd6cls.py $DP $T $C > $C/summary.log 2>&1
echo "$(date +%T) sd6chk done $C" >> $R/out/sd6/log
