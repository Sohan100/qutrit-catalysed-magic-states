import sys, json, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from force72 import Forcer
from pairs72 import run_lists
Fo = Forcer('@QCAT_ROOT@/studies/BB/pass72/pir/p72_SI1000_0.001.pir', 1.4e-5,
            workdir='@QCAT_ROOT@/studies/BB/pass72/out/pairs/pairs_tmp')
for name, fl in (('B both', [(40388, [0, 1]), (35016, [1, 0])]), ('B X only', [(35016, [1, 0])]), ('B Z only', [(40388, [0, 1])]),
                 ('A both', [(66571, [1, 0]), (4039, [1, 1])]), ('A Y only', [(4039, [1, 1])]), ('A X only', [(66571, [1, 0])])):
    r = run_lists(Fo, [fl], 20, 5, 'pb')
    print(name, json.dumps({k: v for k, v in r.items() if k != 'bad'}), flush=True)
