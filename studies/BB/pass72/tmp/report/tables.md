
### boards

| setting | rule | attempts | loosest cut: yield, P | $P\le10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | qudit-rounds per output at the loosest cut |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$, native pass | a | 200000 | 0.1809, k=20, P $4.9\times10^{-4}$ | none | none | none | 5.28e+04 |
| SD6 $5\times10^{-4}$, native pass | b | 200000 | 0.1809, k=20, P $4.9\times10^{-4}$ | none | none | none | 5.28e+04 |
| SD6 $5\times10^{-4}$, surface design | | | | 0.7231, k=56 | 0.6853, k=11 | 0.6743, k=4 | 3.0k-3.2k |
| SD6 $5\times10^{-4}$, cultivation $d_1=3$ | | | | 0.7126 | 0.6752 | 0.6424 | 7.36e+03 / 7.77e+03 / 8.16e+03 at the three targets |
| SD6 $10^{-3}$, native pass | a | 200000 | 0.0330, k=32, P $4.2\times10^{-3}$ | none | none | none | 3.47e+05 |
| SD6 $10^{-3}$, native pass | b | 200000 | 0.0330, k=32, P $4.2\times10^{-3}$ | none | none | none | 3.47e+05 |
| SD6 $10^{-3}$, surface design | | | | 0.4356, k=15 | 0.3499, k=3 | 0.2881, k=1 | 4.1k-6.3k |
| SD6 $10^{-3}$, cultivation $d_1=3$ | | | | 0.3950 | none | none | 1.02e+04 / none / none at the three targets |
| SI1000 $5\times10^{-4}$, native pass | a | 200000 | 0.1166, k=9, P $3.6\times10^{-4}$ | none | none | none | 8.25e+04 |
| SI1000 $5\times10^{-4}$, native pass | b | 200000 | 0.1166, k=9, P $3.6\times10^{-4}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 0.1166, k=0, $P_{90}$ $9.9\times10^{-5}$ | 8.25e+04 |
| SI1000 $5\times10^{-4}$, surface design | | | | 0.6998, k=53 | 0.6939, k=15 | 0.6530, k=4 | 3.3k-3.5k |
| SI1000 $5\times10^{-4}$, cultivation $d_1=3$ | | | | 0.6971 | 0.6710 | 0.6373 | 7.27e+03 / 7.55e+03 / 7.95e+03 at the three targets |
| SI1000 $10^{-3}$, native pass | a | 200000 | 0.0125, k=7, P $2.4\times10^{-3}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 9.75e+05 |
| SI1000 $10^{-3}$, native pass | b | 200000 | 0.0125, k=7, P $2.4\times10^{-3}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 0.0125, k=0, $P_{90}$ $9.2\times10^{-4}$ | 9.75e+05 |
| SI1000 $10^{-3}$, surface design | | | | 0.4300, k=24 | 0.3906, k=6 | 0.3555, k=2 | 4.7k-5.6k |
| SI1000 $10^{-3}$, cultivation $d_1=3$ | | | | 0.4110 | 0.2920 | none | 9.33e+03 / 1.31e+04 / none at the three targets |

### calib

| point | calibration rows (GARI failures + random) | full gap below $G_{\rm op}$ | of them GARI failures | flagged by stage 1 | misses | gaps of the GARI failures, dB | random rows: lowest gap, 5th percentile, median, dB |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 101 (2 + 99) | 2 | 2 | 2 | 0 | -5.5, 3.5 | 45.3, 49.9, 80.2 |
| SD6 $10^{-3}$ | 103 (7 + 96) | 9 | 7 | 11 | 0 | -20.8, -20.8, -20.3, -7.7, -7.7, 0.0, 12.4 | 20.6, 38.7, 62.1 |
| SI1000 $5\times10^{-4}$ | 102 (2 + 100) | 2 | 2 | 2 | 0 | -24.3, -7.1 | 50.6, 56.8, 81.7 |
| SI1000 $10^{-3}$ | 101 (1 + 100) | 5 | 1 | 5 | 2 | -1.0 | 10.6, 35.7, 63.7 |

### valid

| point | accepted shots | flagged, rule a | flagged, rule b | random unflagged shots checked | of them below 30 dB | GARI failures | unflagged by rule a, of them below 30 dB | unflagged by rule b, of them below 30 dB |
|---|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 36175 | 275 (0.76%) | 275 (0.76%) | 60 | 1 | 20 | 1, 1 | 1, 1 |
| SD6 $10^{-3}$ | 6600 | 396 (6.00%) | 398 (6.03%) | 60 | 0 | 32 | 3, 3 | 2, 2 |
| SI1000 $5\times10^{-4}$ | 23328 | 108 (0.46%) | 109 (0.47%) | 60 | 0 | 9 | 1, 1 | 0, 0 |
| SI1000 $10^{-3}$ | 2509 | 2509 (100.00%) | 2509 (100.00%) | 0 | 0 | 7 | 0, 0 | 0, 0 |

### single

| PIR | faults | no detector, $F=1$ | decoded right | aborted | catalyst rule | $\lambda\ne1$ | wrong |
|---|---|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 921256 | 777572 | 64308 | 6168 | 71896 | 1312 | 0 |
| SD6 $10^{-3}$ | 921256 | 777572 | 64308 | 6168 | 71896 | 1312 | 0 |
| SI1000 $5\times10^{-4}$ | 1168390 | 934089 | 115947 | 7348 | 109026 | 1980 | 0 |
| SI1000 $10^{-3}$ | 1168390 | 934089 | 115947 | 7348 | 109026 | 1980 | 0 |

### pairs

| PIR | test | pairs | shots | accepted shots | wrong | gaps of the wrong shots, dB |
|---|---|---|---|---|---|---|
| p72_SD6_0.001.pir | window | 2394 | 4788 | 1215 | 0 |  |
| p72_SD6_0.001.pir | random | 20000 | 40000 | 1909 | 6 | -4.5, 0.0, 1.4 |
| p72_SI1000_0.001.pir | window | 2394 | 4788 | 1245 | 0 |  |
| p72_SI1000_0.001.pir | random | 20000 | 40000 | 1949 | 4 | -28.7, 1.4 |

### costs

| point | engine, attempts per s | GARI-NMS-8, two runs, ms per accepted shot | stage 1, s per accepted shot | stage 1b, s per accepted shot | Tesseract, s per flagged shot |
|---|---|---|---|---|---|
| SD6 $5\times10^{-4}$ | 3020 | 51 | 0.30 | 0.08 | 3.6 |
| SD6 $10^{-3}$ | 2516 | 95 | 0.40 | 0.27 | 5.7 |
| SI1000 $5\times10^{-4}$ | 2257 | 52 | 0.33 | 0.09 | 4.3 |
| SI1000 $10^{-3}$ | 1802 | 94 | off | off | 5.6 |

### noiseless

| PIR | shots | engine violations | engine min $F$ | catalyst rule accepts | mirror syndromes nonzero | GARI corrections | min $F$ after decoding | forced gap of the zero syndrome |
|---|---|---|---|---|---|---|---|---|
| p72_SD6_0.0005.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 80.2 dB |
| p72_SD6_0.001.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 62.1 dB |
| p72_SI1000_0.0005.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 81.7 dB |
| p72_SI1000_0.001.pir | 2000 | 0 | 0.9999999999999998 | 2000 | 0 | 0 | 1.0000000000000002 | 63.7 dB |
