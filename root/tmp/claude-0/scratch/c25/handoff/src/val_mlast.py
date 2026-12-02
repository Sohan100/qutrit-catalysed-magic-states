"""Validation of the identity used for m_last (agent G12): in the pass PIR the FINAL detector of every outer check s
compares the noiseless ideal round with the last noisy round, and the ideal-round record equals synd_s of the
final data frame (fx, fz).  Checked with the engine's trace mode on random fault lists (faults drawn uniformly over
the noise locations of the pass), so that m_last(s) = D_final(s) xor synd_s(fx, fz) is exact.
    python3 val_mlast.py <pir> <ntrials> <nfaults>"""
import json, os, random, subprocess, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hcodes, hsim

ENGINE = '@QCAT_ROOT@/root/home/claude/work/protosim/engine/protosim'


def main():
    pir, ntr, nf = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    src = hcodes.source_code(pir)
    n = src['n']
    HZ = np.array(src['HZ'], dtype=np.uint8); HX = np.array(src['HX'], dtype=np.uint8)
    fin_z, fin_x = hsim.final_det_ids(pir, len(HZ), len(HX))
    # records of every FINAL detector: (ideal record, last noisy record)
    det_terms = {}
    for line in open(pir):
        if line.startswith('DET '):
            f = line.split()
            det_terms[int(f[1])] = [int(x.split(':')[1]) for x in f[4:]]
    # noise lines and their location counts
    lines = []
    for line in open(pir):
        f = line.split()
        if f and f[0] in ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2'):
            k = len(f) - 2
            per = 2 if f[0] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
            lines.append((f[0], k // per))
    rng = random.Random(1)
    bad = 0; checked = 0
    for trial in range(ntr):
        fl = []
        for _ in range(nf):
            li = rng.randrange(len(lines)); op, cnt = lines[li]
            t = rng.randrange(cnt)
            if op in ('QDEP1',):
                pa = rng.choice(['1 0', '0 1', '1 1'])
            elif op in ('QXERR',):
                pa = '1 0'
            elif op in ('QZERR',):
                pa = '0 1'
            elif op == 'QDEP2':
                pa = rng.choice(['1 0 0 0', '0 1 1 0', '1 1 0 1', '0 0 1 1'])
            elif op == 'TDEP1':
                pa = rng.choice(['1 0', '0 1', '2 1'])
            elif op in ('TXERR',):
                pa = '1 0'
            elif op in ('TZERR',):
                pa = '0 1'
            elif op == 'TDEP2':
                pa = rng.choice(['1 0 0 0', '0 1 2 0', '0 0 1 1'])
            else:
                pa = rng.choice(['1 0 0 0', '0 1 1 0', '0 0 0 1'])
            fl.append('%d %d %s' % (li, t, pa))
        with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
            fh.write('\n'.join(fl) + '\n'); ff = fh.name
        out = subprocess.run([ENGINE, pir, 'trace', 'faults=' + ff, 'seed=%d' % (trial + 1), 'abort=0'],
                             capture_output=True, text=True).stdout
        os.unlink(ff)
        rec = {}; frame = None
        for l in out.split('\n'):
            if l.startswith('REC '):
                f = l.split()
                rec[int(f[1])] = int(f[3].split('=')[1])
            elif l.startswith('FRAMEQ'):
                f = l.split()
                xs = f[1].split('=')[1]; zs = f[2].split('=')[1]
                frame = (np.array([int(c) for c in xs[:n]], dtype=np.uint8), np.array([int(c) for c in zs[:n]], dtype=np.uint8))
        if frame is None:
            continue
        fx, fz = frame
        sz = (HZ.astype(int) @ fx) % 2; sx = (HX.astype(int) @ fz) % 2
        for a, d in enumerate(fin_z):
            ideal = det_terms[int(d)][0]
            checked += 1; bad += int(rec[ideal] != sz[a])
        for a, d in enumerate(fin_x):
            ideal = det_terms[int(d)][0]
            checked += 1; bad += int(rec[ideal] != sx[a])
    print('%s: %d trials with %d random faults each, %d ideal-round records checked against synd(fx, fz): %d '
          'mismatches' % (os.path.basename(pir), ntr, nf, checked, bad))


if __name__ == '__main__':
    main()
