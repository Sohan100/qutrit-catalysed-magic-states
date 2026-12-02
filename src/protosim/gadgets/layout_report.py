"""Tick layouts of the catalyst gadgets after agent E's compilation (SD6 and SI1000).

    python3 layout_report.py [kinds...]      prints a markdown table per kind, gadget and noise model

For every compiled tick of a gadget: the original tick, the ops that touch the catalyst data, whether the tick
holds a noisy qutrit reset or measurement (then idle data get the SI1000 resonator idle), and how many data
qutrits idle in it.
"""
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from catalyst import Catalyst  # noqa: E402

SCRATCH = os.environ.get('G2_SCRATCH', '/tmp/claude-0/-home-claude/5d063fb2-3ace-5c90-bf71-ce40a5a1883a/scratchpad/pir')


def compiled_ticks(path):
    """list of dicts per main compiled tick: orig, part, ops [(name, targets)] (main clock only)."""
    out = []
    inblk = False
    for raw in open(path):
        if raw.startswith('OFFLINE_BEGIN'):
            inblk = True
            continue
        if raw.startswith('OFFLINE_END'):
            inblk = False
            continue
        if raw.startswith('TICK') and not inblk:
            orig = int(raw.split('(orig ')[1].split()[0])
            part = raw.split('(orig ')[1].split()[1].rstrip(')')
            out.append(dict(orig=orig, part=part, ops=[]))
            continue
        if inblk or not out:
            continue
        tok = raw.split('#')[0].split()
        if not tok:
            continue
        if tok[0][0] == 'T' and tok[0] not in ('TICK',) and not tok[0].startswith(('TDEP', 'TXERR', 'TZERR')):
            out[-1]['ops'].append((tok[0], [int(v) for v in tok[1:]]))
    return out


def report(kind, mode='correct', models=('SD6', 'SI1000')):
    from core.ir import Circuit, NoiseModel
    lines = []
    for model in models:
        c = Circuit()
        cat = Catalyst(c, kind, mode, model)
        t = cat.prepare(0)
        t = cat.ec_round(t)
        t = cat.shift(t)
        t = cat.final_check(t)
        os.makedirs(SCRATCH, exist_ok=True)
        path = os.path.join(SCRATCH, 'layout_%s_%s_%s.pir' % (kind.replace(':', ''), mode, model))
        c.write(path, NoiseModel(model, 1e-3))
        ticks = compiled_ticks(path)
        data = set(cat.data)
        gadgets = cat.layout
        for gname, t0, t1, lay in gadgets:
            sel = [tk for tk in ticks if t0 <= tk['orig'] < t1]
            lines.append('\n%s, %s mode, %s, %s: original ticks %d..%d, %d compiled ticks' % (
                kind, mode, model, gname, t0, t1 - 1, len(sel)))
            lines.append('| compiled | orig | data ops | T reset/meas in tick | data idle |')
            lines.append('|---|---|---|---|---|')
            for k, tk in enumerate(sel):
                acted = defaultdict(int)
                rm = False
                for name, tg in tk['ops']:
                    if name in ('TR', 'TRX', 'TM', 'TMX'):
                        rm = True
                    if name in ('TSUM', 'TSUMI', 'TCZ', 'TCZI'):
                        for a in tg:
                            if a in data:
                                acted[name] += 1
                    else:
                        for a in tg:
                            if a in data:
                                acted[name] += 1
                touched = sum(acted.values())
                ops = ', '.join('%s x%d' % (nm, n) for nm, n in sorted(acted.items())) or '-'
                lines.append('| %d | %d %s | %s | %s | %d |' % (k, tk['orig'], tk['part'], ops, 'yes' if rm else 'no',
                                                             len(data) - touched))
    return '\n'.join(lines)


if __name__ == '__main__':
    kinds = sys.argv[1:] or ['golay_steane', 'qsurf:5:5']
    for kind in kinds:
        for mode in ('correct', 'detect'):
            print(report(kind, mode))
