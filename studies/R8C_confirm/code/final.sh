#!/bin/bash
# R8C3 final scoreboards (cloud): copies finished chunk summaries and prints the four boards.
cd @QCAT_ROOT@/studies/R8C_confirm
cp out/s8f_0.0005_g11/hist_*.json out/s8f_0.002_g11/hist_*.json data/hist/ 2>/dev/null
cp out10/s10q_0.0005_g11/hist_*.json out10/s10q_0.002_g11/hist_*.json data/hist10/ 2>/dev/null
L() { ls $1 | tr '\n' ',' | sed 's/,$//'; }
G=0.01,0.02,0.03,0.04,0.05,0.065,0.08,0.1,0.12,0.15,0.2,0.3,0.4,0.5,0.6,0.62,0.64,0.65,0.66,0.67
echo "=== SD6 5e-4"; python3 code/score8c.py --ours $(L "data/hist/hist_s8f_0.0005_s9*.json") --c3 data/cult/c3_uniform_d3_p0.0005.json --c5 data/cult/c3_uniform_d5_p0.0005.json --finj3 0.0934 --finj5 0.0936 --grid $G --json ana/score_SD6_p0.0005.json
echo "=== SD6 2e-3"; python3 code/score8c.py --ours $(L "data/hist/hist_s8f_0.002_s9*.json") --c3 data/cult/c3_uniform_d3_p0.002.json,data/cult/cc_uniform_d3_p0.002.json --c5 data/cult/c3_uniform_d5_p0.002.json --finj3 0.3229 --finj5 0.3236 --grid $G --json ana/score_SD6_p0.002.json
echo "=== SI1000 5e-4"; python3 code/score8c.py --ours $(L "data/hist10/hist_s10q_0.0005_s9*.json") --c3 data/cult/c3_SI1000_d3_p0.0005.json --c5 data/cult/c3_SI1000_d5_p0.0005.json --finj3 0.0772 --finj5 0.0765 --grid $G --json ana/score_SI1000_p0.0005.json
echo "=== SI1000 2e-3"; python3 code/score8c.py --ours $(L "data/hist10/hist_s10q_0.002_s9*.json") --c3 data/cult/c3_SI1000_d3_p0.002.json,data/cult/cc_SI1000_d3_p0.002.json --c5 data/cult/c3_SI1000_d5_p0.002.json --finj3 0.2724 --finj5 0.2730 --grid $G --json ana/score_SI1000_p0.002.json
