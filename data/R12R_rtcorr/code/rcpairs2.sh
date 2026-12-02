#!/bin/bash
# R12R: pair test (engine strat k=2, optional location set) of a design at pass level with the RC pipeline, then growth
# without growth noise for the production and C rows.  rcpairs.sh <pir> <out dir> <shots> <seed> [locs file] [q]
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
DP=$1; C=$2; shots=$3; seed=$4; locs=$5; q=${6:-1.4e-05}; mkdir -p $C ${C}f; T=$C/s10qcrx.SI1000.0.001.s$seed
LK=""; [ -n "$locs" ] && LK="locs=$locs"
cd $P
if [ ! -f $T.jsonl ]; then
  $R/engine/protosim_r12 $DP strat k=2 shots=$shots seed=$seed abort=0 $LK out=$C/raw.jsonl > $C/raw.engine.json
  python3 $Y/code/splitj.py $DP $C/raw.jsonl $T.jsonl $C/flag.jsonl > $C/split.log && rm -f $C/raw.jsonl $C/flag.jsonl
  n=$(wc -l < $T.jsonl); echo '{"agg":{"shots":'$shots',"counts":{"accepted":0,"completed":'$n',"aborted":'$((shots-n))'},"abort_hist":{"156":'$((shots-n))'}}}' > $T.engine.json
  grep -q 'RTDEC LUT3 95' $DP && python3 $R/code/rcfilter.py $T $DP >> $C/split.log
fi
[ -f $T.jsonl.q$q.npz ] || python3 $R/code/rc_run.py @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $DP $T.jsonl $shots layers $q q$q > $T.t60t.log 2>&1
[ -f $T.r2iC.npz ] || R2I_NOVOL=1 python3 $R/code/rc_run.py $S/stage.py pass $T $DP $q s10qcrx SI1000
python3 $R/code/rcest.py $DP $T > $T.rcest.log 2>&1
[ "$NOGROW" = 1 ] || [ -f ${C}f/$(basename $T).r2iG.npz ] || R2I_ZERO_NOISE=1 G3BLOCK=4000 timeout 9000 env STACK_GROWTH=off2d STACK_GROWTH_D=11 STACK_FLIP1=x python3 $R/code/rc_run.py $S/stage.py growth "$T::${C}f/$(basename $T)" $DP $q s10qcrx SI1000 p=0.001
python3 $R/code/pairfails.py $T ${C}f/$(basename $T) > $C/fails.json
echo "$(date +%T) rcpairs done $C" >> $R/out/rcrun.log
