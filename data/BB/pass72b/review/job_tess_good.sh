#!/bin/bash
# Reviewer: preset Tesseract (beam 15, 16 orders) on good production shots at 1e-3, to see whether the stronger
# forced search also lowers the gaps of shots that are decoded right (pickgood.py picks them, seeds 230030, 230031).
export ILP=0 TESS=1
python ilpgap.py SD6 0.001 0 out/tess_good_SD6.json $(python pickgood.py SD6 25 20)
python ilpgap.py SI1000 0.001 0 out/tess_good_SI1000.json $(python pickgood.py SI1000 15 10)
