#!/bin/bash
# R7D final analyses (laptop).  ./final7.sh <step>
cd $HOME/mnt/qcat/studies/R7D_design
C=$HOME/mnt/qcat/studies/R5C_campaign
case $1 in
  pools) ./harvest7.sh pool d17O5_g11 g11_d17O5 g11_dev17lrx g11_dev22qrx d22O5_g11 d17O5L6_g11 d17O5PL_g11 d17O5W2L6_g11 d17W2L6_g11 d17PL d22P d17O5 d22O5;;
  g15) ./g15pool.sh dev17lrx; ./g15pool.sh dev22qrx; ./g15pool.sh d17O5;;
  cmpD)   # D = 11 against D = 15 on the same pass shots
    python3 code/compare7.py out/pool_g15_dev17lrx.json out/pool_g11_dev17lrx.json --arms=grow:ZM+C
    python3 code/compare7.py out/pool_g15_dev22qrx.json out/pool_g11_dev22qrx.json --arms=grow:ZM+C
    python3 code/compare7.py out/pool_g15_d17O5.json out/pool_g11_d17O5.json --arms=grow:ZM+C;;
  cmpO5)  # O5 against the base, both grown into 11x11
    python3 code/compare7.py out/pool_g11_dev17lrx.json out/pool_d17O5_g11.json out/pool_d17O5L6_g11.json --arms=grow:ZM+C
    python3 code/compare7.py out/pool_g11_dev22qrx.json out/pool_d22O5_g11.json --arms=grow:ZM+C;;
  rst11)  # restart bookkeeping, 11x11 growth
    STACK_GROWTH_D=11 R7D_VWAIT=110 timeout 175 python3 code/restart7.py out/rst_O5g11.json "out/d17O5_g11/d17O5rx.SI1000.0.001.s*" "out/g11_d17O5/d17O5rx.SI1000.0.001.s*"
    STACK_GROWTH_D=11 timeout 175 python3 code/restart7.py out/rst_g11_17.json "out/g11_dev17lrx/dev17lrx.SI1000.0.001.s*"
    STACK_GROWTH_D=11 timeout 175 python3 code/restart7.py out/rst_g11_22.json "out/g11_dev22qrx/dev22qrx.SD6.0.001.s*";;
  rst11L6) STACK_GROWTH_D=11 R7D_VWAIT=110 timeout 175 python3 code/restart7.py out/rst_O5L6g11.json "out/d17O5L6_g11/d17O5L6rx.SI1000.0.001.s*";;
  rmix)
    timeout 175 python3 code/restart_mix.py out/rmix17.json --base "$C/dev17l_SI1000_0.001/dev17lrx.SI1000.0.001.s*" "$C/reuse/dev17l_SI1000_0.001/dev17lrx.SI1000.0.001.s*" --w2 "out/d17W2/d17W2rx.SI1000.0.001.s*"
    timeout 175 python3 code/restart_mix.py out/rmix22.json --base "$C/dev22q_SD6_0.001/dev22qrx.SD6.0.001.s*" "$C/reuse/dev22q_SD6_0.001/dev22qrx.SD6.0.001.s*" --w2 "out/d22W2/d22W2rx.SD6.0.001.s*";;
  rmixO5)  # O5L6 first tries with O5W2L6 retries, 11x11 growth
    STACK_GROWTH_D=11 timeout 175 python3 code/restart_mix.py out/rmixO5.json --base "out/d17O5L6_g11/d17O5L6rx.SI1000.0.001.s*" --w2 "out/d17O5W2L6_g11/d17O5W2L6rx.SI1000.0.001.s*";;
  rmixL6)  # 7x7 mechanism check: W2L6 retries (D = 11) against the campaign first tries (failures do not depend on D)
    timeout 175 python3 code/restart_mix.py out/rmixL6.json --base "$C/dev17l_SI1000_0.001/dev17lrx.SI1000.0.001.s*" "$C/reuse/dev17l_SI1000_0.001/dev17lrx.SI1000.0.001.s*" --w2 "out/d17W2L6_g11/d17W2L6rx.SI1000.0.001.s*";;
  cmpO5b)  # O5 variants against each other, all 11x11
    python3 code/compare7.py out/pool_d17O5_g11.json out/pool_d17O5L6_g11.json out/pool_d17O5PL_g11.json --arms=grow:ZM+C;;
esac
