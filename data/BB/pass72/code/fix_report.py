"""Final wording fixes of REPORT.md (run after assemble_report.py)."""
import os

P = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'REPORT.md')
s = open(P).read()
BS = chr(92)
s = s.replace(chr(9) + 'imes', BS + 'times')
s = s.replace('d_{' + chr(13) + 'm eff}', 'd_{' + BS + 'rm eff}')
s = s.replace('d_{m eff}', 'd_{' + BS + 'rm eff}')
s = s.replace('d_{' + chr(10) + 'm eff}', 'd_{' + BS + 'rm eff}')
reps = [
    ('cuts that remove every flagged failure keep 99.8% to 100% of the catalyst-accepted shots',
     'cuts that remove every flagged failure keep 98.5% to 99.9% of the catalyst-accepted shots'),
    ('each driving 3 catalyst qutrits, so a layer takes three ticks',
     'each driving 2 or 3 catalyst qutrits, so a layer takes three ticks'),
    ('Every failure we found has a full forced gap of at most 20.6 dB, and cuts below\n   21 dB remove all of them at both SI1000 points.',
     'Every failure we found has a full forced gap of at most 20.6 dB, and a cut at 6.6 dB or less\n   removes all of them at both SI1000 points.'),
    ('decoder can reach, and on the SD6 PIR it is far above the 30 dB operating cut.',
     'decoder can reach, and on every PIR it is far above the 30 dB operating cut.'),
    ('narrow-beam first stage costs six times GARI-NMS-8, and a full forced gap costs 40 to 100 times GARI.',
     'narrow-beam first stage costs four to six times GARI-NMS-8, and a full forced gap costs 60 to 85 times GARI.'),
    ('ran $2' + BS + 'times10^5$ attempts per point in two chunks of $10^5$ (seeds 210101 to 210108), decoded every',
     'ran $2' + BS + 'times10^5$ attempts per point in two chunks of $10^5$, seeds 210101 to 210108, decoded every'),
    ('A doubled check after every second layer would give five for the half-cancelled class, enough for\n   $d_',
     'A doubled check after every second layer would give five for the half-cancelled class,\n   enough for $d_'),
]
for a, b in reps:
    assert a in s, a[:60]
    s = s.replace(a, b)
assert chr(9) not in s and chr(13) not in s
open(P, 'w').write(s)
print('fixed')
