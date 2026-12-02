#!/bin/bash
# Reviewer: Tesseract with the decoders benchmark preset (beam 15, 16 orders) on the confident production failures
# (full gap >= 30 dB at 1e-3), ILP off (HiGHS did not close the bound in 100 s per class on one shot).
export ILP=0 TESS=1
python ilpgap.py SD6 0.001 0 out/tess_conf_SD6.json 220105:3519 220105:3615 220105:6897 220106:1052 220106:1205 220106:2497 220106:5459 220106:8176 220108:6175 220108:7563
python ilpgap.py SI1000 0.001 0 out/tess_conf_SI1000.json 220114:880 220114:1399 220116:3585
