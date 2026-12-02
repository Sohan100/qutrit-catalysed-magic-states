#!/bin/bash
# usage: cc_chain.sh STEM DECS NRAND NREF  -- case-control chain for one point, run in one slot
D=@QCAT_ROOT@/studies/BB/decoders
cd $D/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P="nice -n 19 $D/venv/bin/python"
S=$1; DECS=$2; NR=$3; NREF=$4
$P casecontrol.py select $S --nrand $NR --decs $DECS
U=$($P -c "import numpy as np; print(int(np.load('$D/cc/$S.sel.npz')['inU'].sum()))")
echo "U=$U"
$P casecontrol.py gap $S
$P casecontrol.py ref $S tess_full --max $((U + NREF))
$P casecontrol.py ref $S relay_xyz --max $((U + NREF))
$P casecontrol.py ilp $S --max $U --time-limit 60
echo CHAIN_DONE $S
