"""post/pir2stim.pir_to_stim of protosim, unchanged in what it emits, plus two outputs used by the hand-off:
the PIR detector ids in stim order and the stim instruction index at the start of every original tick
(from the writer's 'TICK  # k (orig t part)' comments)."""
import stim

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}


def pir_to_stim_t(path):
    c = stim.Circuit()
    nrec = 0
    det_tags = []
    det_ids = []
    tick_at = {}
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        op = f[0]
        if op == 'TICK':
            c.append('TICK')
            if '(orig' in line:
                orig = int(line.split('(orig')[1].split()[0])
                tick_at.setdefault(orig, len(c) - 1)     # index of the TICK that opens this original tick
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
                det_ids.append(int(f[1]))
            continue
        raise ValueError('pir_to_stim: unsupported line %r' % line.strip())
    return c, det_tags, det_ids, tick_at
