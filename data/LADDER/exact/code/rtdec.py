"""LADDER exact: the PIR's real-time decoders (RTDEC LUT2/LUT3) as functions of record flips.

Every RTDEC of the ladder circuits reads linear forms of records whose ideal value is 0 (unlinked outer Z-check records
for LUT2, catalyst preparation records for LUT3, gauge convention of spec 4.5), so its correction is a function of the
record flips alone:
    R = RtDecoders(pir)
    R.corr(did, flips)        flips: dict record -> flip value; returns the correction tuple (one entry per target)
    R.nonlinear(f1, f2)       True if some decoder read by both flip sets corrects differently on f1 + f2 than on f1
                              and on f2 alone combined (i.e. not as each fault alone)
"""
import json, os


class RtDecoders:
    def __init__(self, pir):
        d0 = os.path.dirname(pir)
        self.decs = {}
        self.reads = {}
        for line in open(pir):
            f = line.split()
            if not f or f[0] != 'RTDEC':
                continue
            kind, did = f[1], int(f[2])
            assert f[3] == 'TABLE' and f[5] == 'TARGETS', line
            path = f[4] if os.path.isabs(f[4]) else os.path.join(d0, f[4])
            nt = int(f[6])
            k = 7 + nt
            assert f[k] == 'SYN', line
            r = int(f[k + 1])
            k += 2
            forms = []
            for _ in range(r):
                tok = f[k]
                assert tok[0] == 'L', line
                m = int(tok[1:])
                terms = [(int(f[k + 1 + 2 * i]), int(f[k + 2 + 2 * i][1:])) for i in range(m)]
                forms.append(terms)
                k += 1 + 2 * m
            assert k == len(f), ('unparsed tokens (REQ?)', line)
            T = json.load(open(path))
            base = 3 if kind == 'LUT3' else 2
            assert T.get('dense'), path
            self.decs[did] = dict(base=base, n=int(T['n']), forms=forms, table=T['table'])
            self.reads[did] = set(rr for fm in forms for c, rr in fm)

    def corr(self, did, flips):
        D = self.decs[did]
        b = D['base']
        idx = 0
        pw = 1
        for fm in D['forms']:
            s = sum(c * flips.get(rr, 0) for c, rr in fm) % b
            idx += s * pw
            pw *= b
        n = D['n']
        return D['table'][idx * n:(idx + 1) * n]

    def touched(self, flips):
        return set(did for did, rs in self.reads.items() if any(r in flips for r in rs))

    def nonlinear(self, f1, f2):
        """f1, f2: record-flip dicts of two faults (each fault's own frame flips). True if a decoder that reads records
        of both corrects differently on the sum than on either alone (the engine must run the pair)."""
        sh = self.touched(f1) & self.touched(f2)
        for did in sh:
            s = dict(f1)
            for r, v in f2.items():
                s[r] = (s.get(r, 0) + v)
            c12, c1, c2 = self.corr(did, s), self.corr(did, f1), self.corr(did, f2)
            zero = '0' * self.decs[did]['n']
            # linear iff the pair's correction is what the two faults get alone (at most one of them corrects)
            if c12 != (c1 if c2 == zero else (c2 if c1 == zero else None)):
                return True
        return False
