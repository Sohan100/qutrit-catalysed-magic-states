"""Read a PIR file (agent E's writer, core/README.md) into a g2sim Program, so that G2's frame simulator
can run E's compiled circuits (SD6 and SI1000) independently of E's engine. Qutrit-only programs (the
catalyst gadgets); qubit ops raise.

    from pirsim import read_program
    prog = read_program('x.pir'); out = FrameSim(prog).run(1000, gauge=True)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from g2sim import Program, T2Q, T1Q, TRES, TMEAS  # noqa: E402

NOISE = ('TDEP1', 'TDEP2', 'TXERR', 'TZERR')


def parse_expr(tok, i):
    t = tok[i]
    if t[0] == 'r':
        return ('r', int(t[1:])), i + 1
    if t[0] == 'L':
        k = int(t[1:])
        i += 1
        terms = []
        for _ in range(k):
            c = int(tok[i])
            e, i = parse_expr(tok, i + 1)
            terms.append((c, e))
        return ('L', terms), i
    if t[0] == 'M':
        k = int(t[1:])
        i += 1
        subs = []
        for _ in range(k):
            e, i = parse_expr(tok, i)
            subs.append(e)
        return ('M', subs), i
    raise ValueError('bad expression token %r' % t)


def read_program(path):
    with open(path) as f:
        lines = f.read().splitlines()
    nt = 0
    catalyst = None
    steps = []
    dets = []
    nrec = 0
    tick = -1
    blk = None
    pending_link = None
    final_recs = None
    final_op = None
    orig = 0
    for raw in lines:
        if raw.startswith('TICK') and '(orig ' in raw and 'block' not in raw:
            orig = int(raw.split('(orig ')[1].split()[0])
        line = raw.split('#', 1)[0].strip()
        if not line:
            continue
        tok = line.split()
        h = tok[0]
        if h in ('PIR', 'BRANCHES', 'BRANCHQ', 'OUTER', 'OUTERDATA', 'XBAR', 'ZBAR'):
            continue
        if h == 'QUBITS':
            if int(tok[1]):
                pass
            continue
        if h == 'QUTRITS':
            nt = int(tok[1])
            continue
        if h == 'CATALYST':
            catalyst = dict(json=tok[1], name=tok[2], init=tok[3].split('=')[1], data=[int(v) for v in tok[4:]])
            continue
        if h == 'TICK':
            if blk is None:
                tick += 1
            continue
        if h == 'OFFLINE_BEGIN':
            blk = dict(id=int(tok[1]), max_attempts=int(tok[2]), steps=[], forms=[], tick=orig)
            continue
        if h == 'OFFLINE_END':
            k = int(tok[2])
            i = 3
            for _ in range(k):
                kind, nterm = tok[i], int(tok[i + 1])
                assert kind == 'T'
                terms = []
                for s in tok[i + 2:i + 2 + nterm]:
                    c, r = s.split(':')
                    terms.append((int(c), int(r)))
                blk['forms'].append(terms)
                i += 2 + nterm
            blk['qutrits'] = []
            steps.append(('offline', blk))
            blk = None
            continue
        if h.startswith('QLINK'):
            pending_link = tok
            continue
        if h == 'CATLOGICAL':
            item = ('catlogical', tok[1], int(tok[2]))
            steps.append(('main', orig, item))
            continue
        if h == 'DET':
            tags = tuple(tok[2].split(',')) if tok[2] != '-' else ()
            kind = tok[3]
            terms = []
            for s in tok[4:]:
                c, r = s.split(':')
                terms.append((int(c), int(r)))
            dets.append(dict(id=int(tok[1]), terms=terms, kind=kind, tags=tags))
            continue
        if h == 'RTDEC':
            assert tok[1] == 'LUT3', 'only LUT3 decoders are supported here'
            i = 3
            table = targets = None
            syn, req = [], []
            while i < len(tok):
                key = tok[i]
                if key == 'TABLE':
                    table = tok[i + 1]
                    if not os.path.isabs(table):
                        table = os.path.join(os.path.dirname(os.path.abspath(path)), table)
                    i += 2
                elif key == 'TARGETS':
                    k = int(tok[i + 1])
                    targets = [int(v) for v in tok[i + 2:i + 2 + k]]
                    i += 2 + k
                elif key in ('SYN', 'REQZERO', 'REQ'):
                    k = int(tok[i + 1])
                    i += 2
                    lst = syn if key == 'SYN' else req
                    for _ in range(k):
                        e, i = parse_expr(tok, i)
                        lst.append(e)
                else:
                    raise ValueError('unknown RTDEC field %r in %s' % (key, path))
            steps.append(('main', orig, ('rtdec', table, syn, targets, req)))
            continue
        if h in ('R', 'RX', 'H', 'X', 'Z', 'I', 'CX', 'CZ', 'CQZ', 'CQX', 'QDEP1', 'QDEP2', 'QXERR', 'QZERR'):
            continue                      # qubit side ignored (records of M/MX are still counted below)
        if h in ('M', 'MX'):
            nrec += len(tok) - 1
            pending_link = None
            continue
        if h in NOISE:
            p = float(tok[1])
            tg = [int(v) for v in tok[2:]]
            item = ('noise', h, p, tg)
        elif h in T2Q + T1Q + TRES + TMEAS:
            tg = [int(v) for v in tok[1:]]
            rr = []
            link = None
            if h in TMEAS:
                rr = list(range(nrec, nrec + len(tg)))
                nrec += len(tg)
                link = pending_link
                pending_link = None
            item = ('op', h, tg, link, rr)
        else:
            raise ValueError('unsupported PIR line %r' % line)
        if item[0] == 'op' and item[3] is not None and item[3][0] == 'QLINK_FINAL':
            final_recs = list(item[4])
            final_op = item[1]
        if blk is not None:
            blk['steps'].append(item)
        else:
            steps.append(('main', orig, item))
    for d in dets:
        assert d['kind'] == 'T'
    prog = Program(nt, nrec, steps, dets, catalyst, {}, lambda r: r)
    prog.ntick = tick + 1
    prog.final_recs = final_recs
    prog.final_op = final_op         # 'TM' when E's SI1000 compiler turned the final TMX into TFI + TM
    return prog
