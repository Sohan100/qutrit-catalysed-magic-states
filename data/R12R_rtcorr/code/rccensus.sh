#!/bin/bash
# R12R: single-fault census of an RC design at pass level (production with RC acceptance + C), all rows.
#   rccensus.sh <pir> <out dir> <q>
R=@QCAT_ROOT@/data/R12R_rtcorr; Y=@QCAT_ROOT@/data/R11Y_yield; S=$Y/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim
DP=$1; C=$2; q=${3:-1.4e-05}; mkdir -p $C; T=$C/s10qcrx.SI1000.0.001.s0
cd $P
if [ ! -f $T.jsonl ]; then
  [ -f $C/raw.jsonl ] || $R/engine/protosim_r12 $DP single samples=2 dump=1 out=$C/raw.jsonl > $C/single.json
  python3 @QCAT_ROOT@/data/R7D_design/code/conv_single.py $C/raw.jsonl $C/rows > $C/conv.log && rm -f $C/raw.jsonl
  python3 $Y/code/splitj.py $DP $C/rows.jsonl $T.jsonl $C/flag.jsonl > $C/split.log
  n=$(wc -l < $T.jsonl); echo '{"agg":{"shots":'$n',"counts":{"accepted":0,"completed":'$n',"aborted":0},"abort_hist":{}}}' > $T.engine.json
  grep -q 'RTDEC LUT3 95' $DP && python3 $R/code/rcfilter.py $T $DP >> $C/split.log
fi
n=$(python3 -c "import json; print(json.load(open('$T.engine.json'))['agg']['shots'])")
[ -f $T.jsonl.q$q.npz ] || python3 $R/code/rc_run.py @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $DP $T.jsonl $n layers $q q$q > $T.t60t.log 2>&1
[ -f $T.r2iC.npz ] || R2I_NOVOL=1 python3 $R/code/rc_run.py $S/stage.py pass $T $DP $q s10qcrx SI1000
python3 $R/code/rcest.py $DP $T > $T.rcest.log 2>&1
python3 - $T <<'PY'
import sys, numpy as np, glob, json
T = sys.argv[1]
z = np.load(glob.glob(T + '.jsonl.q*.npz')[0]); cz = np.load(T + '.r2iC.npz'); r = np.load(T + '.rcest.npz')
bad = 1 - z['F'] > 1e-6
out = dict(pass_prod=dict(n=int(len(z['F'])), fail=int(bad.sum()), rc_rows=int(r['act'].sum()), rc_fail=int((bad & r['act']).sum())))
if 'F' in cz.files:
    out['pass_C'] = dict(n=int(len(cz['F'])), fail=int((1 - cz['F'] > 1e-6).sum()))
print(json.dumps(out)); json.dump(out, open(T + '.census_pass.json', 'w'))
PY
echo "$(date +%T) rccensus done $C" >> $R/out/rcrun.log
