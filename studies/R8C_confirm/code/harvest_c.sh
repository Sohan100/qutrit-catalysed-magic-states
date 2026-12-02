#!/bin/bash
# R8C laptop harvest (sandbox).  ./harvest_c.sh pool <name>...   pools finished chunk summaries out/<name>/hist_*.json
#                                    into data/pool_<name>.json and prints merge8 (grow:ZM+C, plain and restart)
#                                ./harvest_c.sh slim <name>         gzip+base64 of data/pool_<name>.json (grow:ZM+C)
#                                ./harvest_c.sh cult <noise> <d1> <p>   summary of finished cult/<noise>_d<d1>_p<p>_s*.npz
#                                    into data/cult_<noise>_d<d1>_p<p>.json, then gzip+base64 of it
cd $HOME/mnt/qcat/studies/R8C_confirm
mkdir -p data
mode=$1; shift
if [ "$mode" = "pool" ]; then
  for c in "$@"; do
    hs=$(ls out/$c/hist_*.json 2>/dev/null)
    [ -z "$hs" ] && { echo "$c: no finished chunk"; continue; }
    python3 code/pool8.py data/pool_$c.json $hs > /dev/null && python3 code/merge8.py --json data/merge_$c.json data/pool_$c.json | grep -E "grow|chunks"
  done
elif [ "$mode" = "slim" ]; then
  python3 code/slim8.py data/pool_$1.json ${2:-grow:ZM+C}
elif [ "$mode" = "cult" ]; then
  fs=$(ls cult/$1_d$2_p$3_s*.npz 2>/dev/null | grep -v partial)
  [ -z "$fs" ] && { echo "no finished cult chunk"; exit; }
  python3 code/cult_hist.py data/cult_$1_d$2_p$3.json $fs > /dev/null && python3 -c "
import json,gzip,base64,sys
s=json.load(open('data/cult_$1_d$2_p$3.json'))
print(s['n_total'], s['n_acc'], len(s['fails']), s['files'], file=sys.stderr)
print(base64.b64encode(gzip.compress(json.dumps(s,separators=(',',':')).encode(),9)).decode())"
fi
