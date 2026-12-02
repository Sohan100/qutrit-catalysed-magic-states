import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/review1_work')
from check import paired
from scipy.stats import binomtest
for stem, a, b in [('bb72_r6_Z_SD6_0.001', 'gari8', 'tess'), ('bb72_r6_Z_SD6_0.002', 'gari8', 'tess'),
                   ('bb72_r6_Z_SD6_0.003', 'gari', 'tess'), ('bb72_r6_Z_SI1000_0.001', 'gari8', 'tess'),
                   ('bb72_r6_Z_SI1000_0.002', 'gari8', 'tess'), ('bb144_r12_Z_SD6_0.004', 'gari8', 'tess'),
                   ('bb72_r6_X_SD6_0.002', 'gari8', 'tess'),
                   ('bb72_r6_Z_SD6_0.001', 'gari8', 'gari'), ('bb72_r6_Z_SI1000_0.001', 'gari8', 'gari'),
                   ('bb72_r6_Z_SD6_0.002', 'gari8', 'gari'), ('bb72_r6_Z_SI1000_0.002', 'gari8', 'gari')]:
    r = paired(stem, a, b)
    n = r['only_a'] + r['only_b']
    r['p'] = binomtest(r['only_a'], n, 0.5).pvalue if n else 1.0
    print(r, flush=True)
