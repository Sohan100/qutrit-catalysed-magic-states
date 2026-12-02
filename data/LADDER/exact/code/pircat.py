"""LADDER exact: detector, record and decoder facts of a PIR, and the tl2s rule as a function of fired detectors.

    from pircat import PirCat
    P = PirCat(pir_path)
    P.det_tick[d], P.det_mod[d], P.det_ps[d], P.series (list of detector lists), P.final_dets
    P.rec_tick[r], P.dec_tick[id], P.dec_reads[id] (set of records)
    P.reject_tick(fired: dict det -> value, fin_ok: bool) -> first tick at which tl2s rejection is certain (inf if
        accepted by these detectors)
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.softcat import CatalystSeries  # noqa: E402

INF = 10 ** 9


class PirCat:
    def __init__(self, path):
        self.det_tick, self.det_mod, self.det_ps, self.det_tags, self.det_terms = {}, {}, {}, {}, {}
        self.rec_tick = {}
        self.dec_tick, self.dec_reads = {}, {}
        tick = -1
        rec = 0
        final_tick = None
        self.final_recs = []
        pending_final = False
        for line in open(path):
            f = line.split()
            if not f or f[0].startswith('#'):
                continue
            if f[0] == 'TICK':
                tick += 1
                continue
            if f[0] in ('M', 'MX', 'TM', 'TMX'):
                for _ in f[1:]:
                    self.rec_tick[rec] = tick
                    if pending_final:
                        self.final_recs.append(rec)
                    rec += 1
                pending_final = False
                continue
            if f[0] == 'QLINK_FINAL':
                final_tick = tick
                pending_final = True
            if f[0] == 'DET':
                d = int(f[1])
                self.det_tick[d] = tick
                self.det_tags[d] = set(f[2].split(','))
                self.det_ps[d] = 'PS' in self.det_tags[d]
                self.det_mod[d] = 3 if f[3] == 'T' else 2
                self.det_terms[d] = [(int(x.split(':')[0]), int(x.split(':')[1])) for x in f[4:]]
                continue
            if f[0] == 'RTDEC':
                did = int(f[2])
                reads = set()
                for tok in f:
                    if tok.startswith('r') and tok[1:].isdigit():
                        reads.add(int(tok[1:]))
                self.dec_tick[did] = tick
                self.dec_reads[did] = reads
        self.final_tick = final_tick
        self.nrec = rec
        cs = CatalystSeries(path)
        self.series = [list(v) for v in cs.series.values() if len(v) >= 2]
        self.prep = list(cs.prep)
        self.det_series = {}
        for i, s in enumerate(self.series):
            for d in s:
                self.det_series[d] = i
        self.ps_dets = set(d for d, v in self.det_ps.items() if v) | set(self.prep)
        self.rec_dec = {}
        for did, rs in self.dec_reads.items():
            for r in rs:
                self.rec_dec.setdefault(r, set()).add(did)

    def reject_tick(self, fired, fin_ok=True, before=INF):
        """fired: iterable of fired detector ids. Only detectors with tick < before are used; the final check (fin_ok)
        counts only if its tick < before. Returns the first tick at which tl2s rejection is certain, INF if none."""
        t = INF
        cnt = {}
        for d in sorted((d for d in fired if self.det_tick[d] < before), key=lambda d: self.det_tick[d]):
            if d in self.ps_dets:
                t = min(t, self.det_tick[d])
            s = self.det_series.get(d)
            if s is not None:
                cnt[s] = cnt.get(s, 0) + 1
                if cnt[s] == 2:
                    t = min(t, self.det_tick[d])
        if not fin_ok and self.final_tick < before:
            t = min(t, self.final_tick)
        return t
