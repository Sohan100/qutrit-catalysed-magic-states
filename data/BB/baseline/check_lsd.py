"""Check that BpLsdDecoder takes lsd_method/lsd_order as passed (lower-case 'lsd_cs')."""
import sys; sys.dont_write_bytecode = True
import numpy as np
from ldpc import BpLsdDecoder, BpOsdDecoder
H = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1]], dtype=np.uint8)
for m in ('lsd_cs', 'LSD_CS', 'lsd_e', 'LSD_0'):
    for o in (0, 7):
        try:
            d = BpLsdDecoder(H, error_rate=0.1, max_iter=10, bp_method='minimum_sum', lsd_method=m, lsd_order=o)
            print('BpLsd', m, o, '->', d.lsd_method, d.lsd_order)
        except Exception as e:
            print('BpLsd', m, o, 'ERR', e)
for m in ('osd_cs', 'OSD_CS'):
    d = BpOsdDecoder(H, error_rate=0.1, max_iter=10, bp_method='minimum_sum', osd_method=m, osd_order=7)
    print('BpOsd', m, '->', d.osd_method, d.osd_order)
d = BpOsdDecoder(H, error_rate=0.1, max_iter=10, bp_method='minimum_sum', ms_scaling_factor=0.0)
print('ms_scaling_factor 0 ->', d.ms_scaling_factor)
