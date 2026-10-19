"""Old driver output against new driver output for the same seed: n_total, accepted set (order), gap, F and the
other per-accepted arrays and counters must be equal."""
import sys, json
import numpy as np
a, b = np.load(sys.argv[1]), np.load(sys.argv[2])
keys = ['gap', 'F', 'n_tau', 'exact', 'fbflip']
cnts = ['n_total', 'n_tau_shots', 'n_prefilter_pass', 'n_exact_run', 'n_exact_accepted', 'batches']
res = {k: bool(np.array_equal(a[k], b[k]) and a[k].dtype == b[k].dtype) for k in keys}
res.update({k: bool(int(a[k]) == int(b[k])) for k in cnts})
res['n_acc'] = int(len(a['gap']))
res['n_total_value'] = int(a['n_total'])
res['ALL_EQUAL'] = all(v for k, v in res.items() if isinstance(v, bool))
if 'hist' in b.files:
    h = b['hist']
    res['hist_end_equals_acc'] = bool(int(h[:, -1].sum()) == len(b['gap']))
    res['hist_total_equals_n'] = bool(int(h.sum()) == int(b['n_total']))
    res['qudit_rounds_per_attempt'] = float((h.sum(0) * b['vol_qt_total']).sum() / int(b['n_total']) / float(b['vol_tpr']))
    res['n_proved'] = int(b['n_proved']); res['n_vol_sim'] = int(b['n_vol_sim'])
print(json.dumps(res))
