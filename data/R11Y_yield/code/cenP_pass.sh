#!/bin/bash
# R11Y: full single-fault census of the PC design at the pass level (t60t production + C on every row; SF0 rows from
# out/chkP/cen), counting accepted rows with 1 - F > 1e-6 (growth stage for the PC rows was checked in out/chkP)
R=@QCAT_ROOT@/data/R11Y_yield; S=$R/code/stack10; P=@QCAT_ROOT@/root/home/claude/work/protosim; C=$R/out/chkP/cenfull
mkdir -p $C; DP=$R/pir/s10qP2/s10qcrx_SI1000_0.001.pir
cd $P
T=$C/s10qcrx.SI1000.0.001.s0
if [ ! -f $T.jsonl ]; then
  python3 $R/code/splitj.py $DP $R/out/chkP/cen/rows.jsonl $T.jsonl $C/flag.jsonl > $C/split.log
  n=$(wc -l < $T.jsonl); echo '{"agg":{"shots":'$n',"counts":{},"abort_hist":{}}}' > $T.engine.json
fi
n=$(python3 -c "import json; print(json.load(open('$T.engine.json'))['agg']['shots'])")
[ -f $T.jsonl.q1.4e-05.npz ] || python3 @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py $DP $T.jsonl $n layers 1.4e-05 q1.4e-05 > $T.t60t.log 2>&1
[ -f $T.r2iC.npz ] || R2I_NOVOL=1 python3 $S/stage.py pass $T $DP 1.4e-05 s10qcrx SI1000
python3 - $T <<'PY'
import sys, numpy as np, glob, json
T = sys.argv[1]
z = np.load(glob.glob(T + '.jsonl.q*.npz')[0]); cz = np.load(T + '.r2iC.npz')
out = dict(pass_prod=dict(n=int(len(z['F'])), fail=int((1 - z['F'] > 1e-6).sum())))
if 'F' in cz.files:
    out['pass_C'] = dict(n=int(len(cz['F'])), fail=int((1 - cz['F'] > 1e-6).sum()))
print(json.dumps(out)); json.dump(out, open(T + '.census_pass.json', 'w'))
PY
echo "$(date +%T) cenP_pass done" >> $R/out/cand11.log
