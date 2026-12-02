#!/bin/bash
# second case-control chain: 72 SI1000 2e-3 forced gap, then gross SI1000 2e-3 GARI references and forced gap
D=@QCAT_ROOT@/studies/BB/decoders
cd $D/code
nice -n 19 @QCAT_ROOT@/studies/BB/decoders/venv/bin/python points.py build bb144_r12_Z_SD6_0.004 && nice -n 19 @QCAT_ROOT@/studies/BB/decoders/venv/bin/python points.py gen bb144_r12_Z_SD6_0.004 0 2 2000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P="nice -n 19 $D/venv/bin/python"
S=bb72_r6_Z_SI1000_0.002
$P casecontrol.py select $S --nrand 1500 --decs relay,relay1,bposd,bplsd,gari,gari8,beam64,tess
$P casecontrol.py gap $S
G=bb144_r12_Z_SI1000_0.002
$P casecontrol.py select $G --nrand 300 --decs relay,relay1,bposd,bplsd,beam64,tess
U=$($P -c "import numpy as np; print(int(np.load('$D/cc/$G.sel.npz')['inU'].sum()))")
echo "U=$U"
$P casecontrol.py ref $G gari8
$P casecontrol.py ref $G gari
$P casecontrol.py gap $G
echo CHAIN2_DONE
nice -n 19 @QCAT_ROOT@/studies/BB/decoders/venv/bin/python points.py gen bb144_r12_Z_SD6_0.004 2 2 2000
