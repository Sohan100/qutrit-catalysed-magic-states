"""Volume of the pass in qudit-rounds (R7V units, studies/R7V_cultvol/code/volmap.py): every live qudit (qubits and
qutrits) in every compiled tick, divided by the ticks per round of the noise model (11 SI1000, 6 SD6).

  * an attempt that the engine aborts at a post-selected detector (catalyst preparation, copy flag) pays ticks
    0..t_abort (engine abort histogram, compiled ticks);
  * every other attempt pays ticks 0..t_end, t_end = the last tick before the ideal final round, whether or not the
    catalyst rule, lambda or the score cut rejects it afterwards (an upper bound: the catalyst rule could stop an
    attempt at its second flag);
  * the offline Steane factories pay their qudit-ticks per attempt times the engine's count of factory attempts
    (offline_attempts of the chunk), so every rejected factory attempt is charged.

    V = Volume(pir).chunk(engine_json)      # total qudit-rounds of the attempts of one engine chunk
"""
import json

import numpy as np

TPR = {'SI1000': 11.0, 'SD6': 6.0}


class Volume:
    def __init__(self, pir):
        stem = pir[:-4]
        wm = json.load(open(stem + '.meta.json'))
        proto = json.load(open(stem + '.protocol.json'))
        self.noise = wm['noise']['kind'] if isinstance(wm['noise'], dict) and 'kind' in wm['noise'] else proto['noise']
        self.tpr = TPR[self.noise]
        live = np.array(wm['live_counts'], dtype=float)          # (ntick, 2) qubits, qutrits per compiled tick
        self.cum = np.cumsum(live.sum(axis=1))
        tick_orig = wm['tick_orig']
        t_ideal = [p for p in proto['phases'] if p['name'] == 'ideal_final_round'][0]['t0']
        k_ideal = next(k for k, t in enumerate(tick_orig) if t >= t_ideal)
        self.t_end = k_ideal - 1
        self.V_full = self.cum[self.t_end] / self.tpr
        # factories: qudits x ticks of each offline block (one attempt)
        blocks = []
        cur = None
        for L in open(pir):
            s = L.split()
            if not s:
                continue
            if s[0] == 'OFFLINE_BEGIN':
                cur = dict(ticks=0, qudits=set())
                continue
            if s[0] == 'OFFLINE_END':
                blocks.append(cur)
                cur = None
                continue
            if cur is None:
                continue
            if s[0] == 'TICK':
                cur['ticks'] += 1
            elif s[0].startswith('T') and s[0] not in ('TICK',) and s[0] not in ('TDEP1', 'TDEP2', 'TXERR', 'TZERR'):
                for x in s[1:]:
                    if x.lstrip('-').isdigit():
                        cur['qudits'].add(int(x))
        self.block_qt = [b['ticks'] * len(b['qudits']) for b in blocks]
        self.V_attempt_factory = float(np.mean(self.block_qt)) / self.tpr if blocks else 0.0

    def chunk(self, engine_json):
        a = json.loads(open(engine_json).read().replace('\n', ''))['agg']
        n = a['shots']
        hist = {int(k): v for k, v in a['abort_hist'].items()}
        nab = sum(hist.values())
        V = (n - nab) * self.V_full
        for t, c in hist.items():
            V += c * self.cum[min(t, len(self.cum) - 1)] / self.tpr
        Vf = a.get('offline_attempts', 0) * self.V_attempt_factory
        return dict(n=n, V_main=V, V_factory=Vf, V=V + Vf, offline_attempts=a.get('offline_attempts', 0))
