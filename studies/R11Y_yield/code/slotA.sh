#!/bin/bash
R=@QCAT_ROOT@/studies/R11Y_yield
bash $R/code/checksP2.sh > $R/out/checksP2.log 2>&1
bash $R/code/hoF.sh $R/out/s10qc_g11 s10qcrx.SI1000.0.001.s104001 $R/pir/s10qS/s10qcrx_SI1000_0.001.pir 1.4e-05 SI1000 0.001 SF0 $R/out/hoF_cur x >> $R/out/hoF_run.log 2>&1
bash $R/code/loopP.sh loopP1 104003 104005 104007 104009 104011 104013
