#!/bin/bash
# R3H: R2L's held-out placement comparison (code/cmp_ho.py, unchanged) on every R2L chunk that has all three variants.
# Run from $HOME (the C: links resolve there). Writes @QCAT_ROOT@/studies/R3H_harvest/r2l/cmp_<design>_<var>.{txt,json}
cd $HOME
O=@QCAT_ROOT@/studies/R2L_growth/out
for d in dev17l dev22q; do
  for v in off2d off2; do
    seeds=$(for f in $O/$d.*.$v.r0.npz; do [ -f "$f" ] || continue; s=${f%.$v.r0.npz}; [ -f $s.base.r0.npz ] && echo $s; done)
    [ -z "$seeds" ] && continue
    python3 @QCAT_ROOT@/studies/R2L_growth/code/cmp_ho.py --base $(for s in $seeds; do echo $s.base.r0.npz; done) --var $(for s in $seeds; do echo $s.$v.r0.npz; done) \
      --name $v --ys 0.3,0.25,0.2,0.15,0.1 --json @QCAT_ROOT@/studies/R3H_harvest/r2l/cmp_${d}_${v}.json > @QCAT_ROOT@/studies/R3H_harvest/r2l/cmp_${d}_${v}.txt 2>&1
  done
done
ls -la @QCAT_ROOT@/studies/R3H_harvest/r2l/
