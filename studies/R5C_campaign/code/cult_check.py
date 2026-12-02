"""R5C: compare the Windows cultivation test chunk (CMP 39, seed 1, one batch) with the cloud chunk's first batch, and
print the laptop speed of the two speed tests (CMP 40, 41).   python3 cult_check.py"""
import glob, os
import numpy as np
R5 = os.path.expanduser('~/mnt/qcat/studies/R5C_campaign')
t = R5 + '/cult/test/SI1000_d3_p0.001_s1.npz'
if os.path.exists(t):
    a = np.load(t); b = np.load(R5 + '/pkg/cloudref_SI1000_d3_p0.001_s1.npz')
    same = all(np.array_equal(a[k], b[k]) for k in ('gap', 'n_tau')) and np.allclose(a['F'], b['F'], rtol=0, atol=1e-12)
    print('determinism (Windows vs cloud, first batch):', 'identical' if same else 'DIFFERENT', len(a['gap']), len(b['gap']))
else:
    print('determinism test not finished')
for f in sorted(glob.glob(R5 + '/cult/test/*_s9*.npz')):
    z = np.load(f)
    print(os.path.basename(f), 'attempts', int(z['n_total']), 'accepted', len(z['gap']), 'seconds %.0f' % float(z['seconds']),
          'rate %.0f per s' % (int(z['n_total']) / float(z['seconds'])))
