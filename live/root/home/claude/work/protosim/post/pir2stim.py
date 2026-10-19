"""Qubit-only PIR -> stim circuit converter (main session).

Converts a PIR written by core/ir.py that has no qutrits (escape-stage and memory circuits): qubit ops R RX H X Z
I CX CZ M MX, classical control CQZ/CQX, noise QDEP1 QDEP2 QXERR QZERR and DET lines.  A detector whose tag list
contains OBS<k> becomes OBSERVABLE_INCLUDE(k) instead of a detector.

    from post.pir2stim import pir_to_stim
    circ, det_tags = pir_to_stim('runs/escape/x.pir')
"""
import stim

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}


def pir_to_stim(path):
    c = stim.Circuit()
    nrec = 0
    det_tags = []
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        op = f[0]
        if op == 'TICK':
            c.append('TICK')
            continue
        if op in ('PIR', 'QUBITS', 'QUTRITS', 'BRANCHES', 'BRANCHQ', 'OUTER', 'OUTERDATA', 'XBAR', 'ZBAR', 'CATALYST'):
            if op == 'QUTRITS' and int(f[1]) > 0:
                raise ValueError('pir_to_stim: circuit has qutrits')
            continue
        if op in QOPS:
            tg = [int(x) for x in f[1:]]
            c.append(op, tg)
            if op in ('M', 'MX'):
                nrec += len(tg)
            continue
        if op == 'I':
            continue
        if op in ('CQZ', 'CQX'):
            xs = [int(x) for x in f[1:]]
            for r, q in zip(xs[0::2], xs[1::2]):
                c.append('CZ' if op == 'CQZ' else 'CX', [stim.target_rec(r - nrec), q])
            continue
        if op == 'QDEP1':
            c.append('DEPOLARIZE1', [int(x) for x in f[2:]], float(f[1]))
            continue
        if op == 'QDEP2':
            c.append('DEPOLARIZE2', [int(x) for x in f[2:]], float(f[1]))
            continue
        if op == 'QXERR':
            c.append('X_ERROR', [int(x) for x in f[2:]], float(f[1]))
            continue
        if op == 'QZERR':
            c.append('Z_ERROR', [int(x) for x in f[2:]], float(f[1]))
            continue
        if op == 'DET':
            tags = f[2].split(',')
            recs = [int(x.split(':')[1]) for x in f[4:] if int(x.split(':')[0]) % 2]
            tg = [stim.target_rec(r - nrec) for r in recs]
            obs = [t for t in tags if t.startswith('OBS')]
            if obs:
                c.append('OBSERVABLE_INCLUDE', tg, int(obs[0][3:] or 0))
            else:
                c.append('DETECTOR', tg)
                det_tags.append(tags)
            continue
        raise ValueError('pir_to_stim: unsupported line %r' % line.strip())
    return c, det_tags
