"""Assemble REPORT.md from tmp/report/part_*.md and the tables printed by mdtables72.py."""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
P72 = os.path.normpath(os.path.join(HERE, '..'))
R = os.path.join(P72, 'tmp', 'report')
order = ['answer', 'design', 'screen', 'deff', 'noiseless', 'decoder', 'faults', 'prod', 'cost', 'tail']
text = '\n'.join(open(os.path.join(R, 'part_%s.md' % k)).read().rstrip('\n') + '\n' for k in order)
tabs = {}
cur = None
for line in open(os.path.join(R, 'tables.md')):
    m = re.match(r'### (\w+)', line)
    if m:
        cur = m.group(1)
        tabs[cur] = []
        continue
    if cur and line.startswith('|'):
        tabs[cur].append(line.rstrip('\n'))
sub = dict(CALIB_TABLE='calib', VALID_TABLE='valid', SINGLE_TABLE='single', PAIR_TABLE='pairs', BOARD_TABLE='boards',
           COST_TABLE='costs', NOISELESS_TABLE='noiseless')
for ph, key in sub.items():
    text = text.replace('{{%s}}' % ph, '\n'.join(tabs[key]))
# wording fixes decided after the parts were written
a = text.index('it cut the loosest-cut failure rate')
b = text.index('so we kept it.', a) + len('so we kept it.')
text = text[:a] + ('it cut the loosest-cut failures from 6 in 2,744 decoded shots to 3 in 2,130 at $5\times10^{-4}$ and '
                   'from 9 in 561 to\nnone in 394 at $10^{-3}$, so we kept it.') + text[b:]
a = text.index('A doubled check after every second layer would give five')
b = text.index('the cadence we ran.', a) + len('the cadence we ran.')
text = text[:a] + ('A doubled check after every second layer would give five for the half-cancelled class, enough for\n'
                   '   $d_{\rm eff}=4$. In screening, with three controls and no outer round inside the gates, it kept '
                   '0.25 and 0.063\n   of the SD6 attempts against 0.18 and 0.032 for the final design.') + text[b:]
text = text.replace('which with $[[19,1,6]]_3$ takes a $\hat Z_L$-type error, so the physical distance is unaffected',
                    'which with $[[19,1,6]]_3$ takes several catalyst faults, so the physical distance is unaffected')
text = text.replace('the cuts that remove every flagged failure keep 99.8% to 100% of the catalyst-accepted shots',
                    'the cuts that remove every flagged failure keep 98.5% to 99.9% of the catalyst-accepted shots')
assert '{{' not in text, re.findall(r'\{\{\w+\}\}', text)
open(os.path.join(P72, 'REPORT.md'), 'w').write(text)
# style checks: em and en dashes, semicolons in prose
bad = [(i + 1, l) for i, l in enumerate(text.split('\n')) if '—' in l or '–' in l or ';' in l]
print('lines', text.count('\n'), 'style hits', len(bad))
for i, l in bad:
    print(i, l[:120])
