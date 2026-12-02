cd @QCAT_ROOT@/studies/BB/decoders/code
P=@QCAT_ROOT@/studies/BB/decoders/venv/bin/python
for s in bb72_r6_Z_SD6_0.0005 bb72_r6_Z_SD6_0.001 bb72_r6_Z_SD6_0.002 bb72_r6_Z_SD6_0.003 bb72_r6_Z_SI1000_0.0005 bb72_r6_Z_SI1000_0.001 bb72_r6_Z_SI1000_0.002; do $P points.py gen $s 0 2 10000; done
for s in bb144_r12_Z_SD6_0.0005 bb144_r12_Z_SD6_0.001 bb144_r12_Z_SD6_0.002 bb144_r12_Z_SD6_0.003 bb144_r12_Z_SI1000_0.0005 bb144_r12_Z_SI1000_0.001 bb144_r12_Z_SI1000_0.002; do $P points.py gen $s 0 2 2000; done
