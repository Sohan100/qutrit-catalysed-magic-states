"""Evaluate BB interleaved schedules: determinism and circuit distance of a d-round memory in stim (SD6)."""
import sys, os, time, json
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
import numpy as np
import stim
from gadgets import outer
from post.stimbuild import StimBuilder

TERMS = [('L', 0), ('L', 1), ('L', 2), ('L', 3), ('R', 0), ('R', 1), ('R', 2), ('R', 3)]


def sched_from_line(line):
    v = [int(x) for x in line.split()]
    return [TERMS[i] for i in v[:8]], [TERMS[i] for i in v[8:]]


def circuit(sched, basis, rounds=6, p=1e-3, code=None):
    code = code or outer.bb42_code(schedule=sched)
    b = StimBuilder('SD6', p)
    outer.memory_circuit(b, code, rounds, basis)
    return b.build()


def distance(c, maxdet=4, maxdeg=4, timeout=None):
    t0 = time.time()
    errs = c.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=maxdet,
        dont_explore_edges_with_degree_above=maxdeg,
        dont_explore_edges_increasing_symptom_degree=False,
        canonicalize_circuit_errors=True)
    return len(errs), time.time() - t0, errs


if __name__ == '__main__':
    lines = open(os.path.join(os.path.dirname(__file__), 'all.txt')).read().split('\n')
    lines = [l for l in lines if l.strip()]
    idx = [int(a) for a in sys.argv[1:]] or [0]
    for i in idx:
        s = sched_from_line(lines[i])
        for basis in 'ZX':
            c = circuit(s, basis)
            c.detector_error_model()   # raises if a detector or observable is not deterministic
            n, dt, _ = distance(c)
            print(i, basis, 'distance <=', n, '(%.1fs)' % dt, flush=True)
