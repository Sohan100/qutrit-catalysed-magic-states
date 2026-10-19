import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load_points import load, DESIGNS
from dmc_lib import fmt
PS = [1e-5, 3e-5, 1e-4, 3e-4, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2]
for noise in ('SI1000', 'SD6'):
    for st in DESIGNS[noise]:
        for p in PS:
            pt = load(st, noise, p)
            if pt is None:
                continue
            print('%-6s %-4s p=%-7g N %9d acc %8d | all: %s | Y10%%: %s | Y1%%: %s' % (noise, st, p, pt.n_total, pt.n_acc_all, fmt(pt.all()), fmt(pt.at_yield(0.1)), fmt(pt.at_yield(0.01))))
