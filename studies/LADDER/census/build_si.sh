#!/bin/bash
# build the SI1000 ladder circuits at p = 1e-3 that do not exist yet (batch.ensure_pir skips existing ones)
cd ~/LBL/handoff/qcat && source venv/bin/activate && cd studies/LADDER/code
for n in o5c33 o7c33 o9c33 o7c35 o7c53 o7c53_g5; do
  /usr/bin/time -f "$n %e s" python3 -c "import batch; print(batch.ensure_pir('$n','SI1000','0.001'))"
done
