#!/bin/bash
# Reproduces the design screening of REPORT.md (catalyst-level yield per attempt, before outer decoding) with
# explicit knob overrides on top of mkpir.py's final knobs, so that each line is self-contained.
#   screen_all.sh > ../logs/screen_all.log
source @QCAT_ROOT@/studies/BB/decoders/venv/bin/activate
cd @QCAT_ROOT@/studies/BB/pass72/code
S6='"strip": "unfan:reuse", "npool": 6, "copy_flags": true, "early_fo": true, "flag_ps": false, "alap_resets": false, "control": "seq:3"'
U6='"strip": "unfan", "npool_unfan": 6, "flag_ps": true, "copy_flags": false, "npool": null, "early_fo": false, "alap_resets": true'
R12='"strip": "unfan:reuse", "npool": 12, "copy_flags": "early", "early_fo": false, "alap_resets": true'
run() { python varcmp.py "$@" 2>&1 | tail -1; }
# 1. set-2a cadence and copies (catalyst check after every 2nd layer, doubled, Z cycle at the end), outer zevery:3
run s2a SD6 0.001 6000 101 "{$S6, \"cat_every\": 2, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1,zevery:3\"}"
# 2. one doubled check point per gate, all layers pipelined, no final Z cycle (single-fault failure, see REPORT)
run fastnoz SD6 0.001 6000 101 "{$U6, \"control\": \"seq:3\", \"cat_every\": 6, \"cat_double\": true, \"cat_end\": \"none\", \"outer_ec\": \"fmid:1\"}"
# 3. as 2 with the final Z cycle (single faults pass, two-fault half-cancel class)
run fast SD6 0.0005 6000 101 "{$U6, \"control\": \"seq:3\", \"cat_every\": 6, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"
run fast SD6 0.001 6000 101 "{$U6, \"control\": \"seq:3\", \"cat_every\": 6, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"
run fast SI1000 0.0005 6000 101 "{$R12, \"control\": \"seq:3\", \"cat_every\": 6, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"
run fast SI1000 0.001 6000 101 "{$R12, \"control\": \"seq:3\", \"cat_every\": 6, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"
# 4. a check after every second layer, doubled (half-cancel class needs five faults)
for np_ in "SD6 0.0005" "SD6 0.001"; do set -- $np_
run every2 $1 $2 6000 101 "{$U6, \"control\": \"seq:3\", \"cat_every\": 2, \"cat_double\": true, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"
done
# 5. a check after every layer (the final cadence), controls and outer rounds
for np_ in "SD6 0.0005" "SD6 0.001"; do set -- $np_
for m in 3 4 7; do run every1_seq$m $1 $2 6000 101 "{$U6, \"control\": \"seq:$m\", \"cat_every\": 1, \"cat_double\": false, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1\"}"; done
run every1_seq7_zevery2 $1 $2 6000 101 "{$U6, \"control\": \"seq:7\", \"cat_every\": 1, \"cat_double\": false, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1,zevery:2\"}"
run final $1 $2 6000 101 '{}'
done
for np_ in "SI1000 0.0005" "SI1000 0.001"; do set -- $np_
for m in 3 4 7; do run every1_seq$m $1 $2 6000 101 "{$R12, \"control\": \"seq:$m\", \"cat_every\": 1, \"cat_double\": false, \"cat_end\": \"z\", \"outer_ec\": \"fmid:1,zevery:3\"}"; done
run final $1 $2 6000 101 '{}'
done
