"""LADDER exact: per-fault database from multi-mode single-fault runs (foot=1, recf=1).

    from faultdb import FaultDB
    F = FaultDB(pir, idx_json, [jsonl, ...])
    F.qt[j]        True if the fault touches Q alone (fold, control X at a CC, pending target Pauli, decoder correction)
    F.q[j]         first tick of a Q contact (INF if none), with decoder corrections at their decoder's tick
    F.decs[j]      set of real-time decoders that read a record this fault flips
    F.order[j]     execution order key (location index)
    F.paths[j]     list of distinct paths: dict(dv={det: value}, fin_ok, acc, prob (fraction of samples), rows)
    F.frame_dv(j, before) -> {det: value} of the fault alone on detectors with tick < before (pure frame part when
                   before <= q[j])
"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pircat import PirCat, INF  # noqa: E402


class FaultDB:
    def __init__(self, pir, idx_json, shots, P=None):
        self.P = P or PirCat(pir)
        P = self.P
        self.idx = json.load(open(idx_json))
        n = len(self.idx)
        self.n = n
        self.order = [self.idx[j][0] for j in range(n)]
        self.tick = [self.idx[j][7] for j in range(n)]
        self.qt = [False] * n
        self.q = [INF] * n
        self.decs = [set() for _ in range(n)]
        self.rf = [None] * n
        acc = [collections.OrderedDict() for _ in range(n)]
        nsamp = [0] * n
        for path in shots:
            for line in open(path):
                d = json.loads(line)
                j = d['j']
                nsamp[j] += 1
                ft = d.get('ft', '').split()
                if ft:
                    self.qt[j] = True
                    for e in ft:
                        if e[0] == 'R':
                            t = P.dec_tick[int(e[1:])]
                        else:
                            t = int(e[1:].split(':')[0])
                        self.q[j] = min(self.q[j], t)
                rf = d.get('rf', [])
                recs = tuple(rf[0::2])
                if self.rf[j] is None:
                    self.rf[j] = dict(zip(rf[0::2], rf[1::2]))
                for r in recs:
                    for did in P.rec_dec.get(r, ()):
                        self.decs[j].add(did)
                dv = tuple(zip(d['det'], d['dv']))
                fin_ok = d.get('fs0') == 1 and d.get('lam') == 1
                key = (dv, fin_ok)
                e = acc[j].get(key)
                if e is None:
                    e = acc[j][key] = dict(dv=dict(dv), fin_ok=fin_ok, cnt=0, rows=[])
                e['cnt'] += 1
                if len(e['rows']) < 4:
                    e['rows'].append(d)
        self.nsamp = nsamp
        self.paths = []
        for j in range(n):
            L = []
            for key, e in acc[j].items():
                rt = P.reject_tick(e['dv'].keys(), e['fin_ok'])
                L.append(dict(dv=e['dv'], fin_ok=e['fin_ok'], acc=(rt >= INF), rej=rt, prob=e['cnt'] / max(nsamp[j], 1),
                              rows=e['rows']))
            self.paths.append(L)

    def frame_dv(self, j, before):
        """Detector values of fault j alone on detectors with tick < before. Exact frame part if before <= q[j] (no Q
        contact earlier); taken from the first path (identical over paths for those detectors)."""
        dv = self.paths[j][0]['dv']
        return {d: v for d, v in dv.items() if self.P.det_tick[d] < before}

    def accepted_any(self, j):
        return any(p['acc'] for p in self.paths[j])
