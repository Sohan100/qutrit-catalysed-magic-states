# Review of the single-fault yield census (Oct 25 2026)

We checked the claims of `census/CENSUS.md` and `census/census.json` without reusing the census code or its
numbers. Everything we ran is in `$BASE/studies/LADDER/review_yield/`, one process on hertz at nice 10 throughout.

## Verdicts

| claim in CENSUS.md | our check | verdict |
|---|---|---|
| $B$ is the exact first-order coefficient (891.0, 1698.3, 872.0 for o7c33 SD6, o7c53_g5 SD6, o7c33 SI1000) | direct mode at $p=10^{-5}$, 25M attempts, $B$ to 0.34% | holds |
| the split of $B$ by rejection rule | the same direct runs, rejection reason per attempt | holds |
| `census.py` counts every fault once with $r_f=r_{\rm loc}/n_P$ | engine source, our own PIR parse, a full rerun with a new seed | holds |
| no fault has mixed outcomes, so $B$ has no sampling error | rerun of o7c33 SD6 with 8 new samples per fault | holds |
| the yield table ($Y_{\max}$ against $e^{-Bp}$) and its error bars | recomputed from `ana_snapshot.json` and from a fresh `ana.py` run | holds |
| the fitted $C$ "over $5\times10^{-4}\le p\le2\times10^{-3}$" | recomputed every fit | holds with a correction |
| no accepted single fault fails | 2,000 accepted shots of o7c33 SD6 re-decoded with a production-fitted transient prior | holds |

## 1. Independent $B$ from direct mode

We built the three circuits at $p=10^{-5}$ with `batch.ensure_pir` (files in `pir/<name>/`). They differ from the
$10^{-3}$ circuits only in the rate tokens and the side-file names, and every rate is exactly linear in $p$
(`logs/pircmp.log`). Our own count of locations and of $\sum_l r_l/p$ matches the engine's `info` mode and the
census (5761, 7236 and 7247.5).

Per 500k-attempt chunk we ran `protosim_r12 <pir> direct shots=500000 seed=S abort=1` and passed every non-aborted
row, in batches of 40k, to `SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q,
rej_mode='mark').load` (`code/direct_B.py`). An attempt counts as kept iff `load` returns `ok`. We then took
$B_{\rm direct}=-\ln Y/p$ with $Y=n_{\rm kept}/N$ and the binomial error
$\sigma_B=\sqrt{(1-Y)/(NY)}/p$, and subtracted $Cp$ with the census fit $C$ (0.09 to 0.14, negligible).

| point | seeds | $N$ | rejected | $Y$ | $B_{\rm direct}-Cp$ | census $B$ | difference | $z$ |
|---|---|---|---|---|---|---|---|---|
| o7c33 SD6 | 300001 to 300021 | 10,020,000 | 88,809 | 0.991137 | 890.2 ± 3.0 | 891.0 | $-0.09\%$ | $-0.3$ |
| o7c53_g5 SD6 | 300022 to 300031 | 5,000,000 | 84,171 | 0.983166 | 1697.6 ± 5.9 | 1698.3 | $-0.04\%$ | $-0.1$ |
| o7c33 SI1000 | 300032 to 300051 | 10,000,000 | 87,205 | 0.991279 | 875.7 ± 3.0 | 872.0 | $+0.43\%$ | $+1.3$ |

All three agree within 1.3 standard errors ($\chi^2=1.7$ for 3 points). Seed 300001 was a 20k-attempt speed test
of o7c33 SD6 and is pooled with the rest.

The split by rejection rule agrees too. We assigned each rejected attempt to the first rule it fails, in the
census order, and scaled the shares by $B_{\rm direct}$:

| point | PS abort | catalyst pass rule | final syndrome | $\lambda$ |
|---|---|---|---|---|
| o7c33 SD6, direct | 305.1 ± 1.7 | 520.5 ± 2.3 | 25.9 ± 0.5 | 38.8 ± 0.6 |
| o7c33 SD6, census | 303.2 | 523.4 | 25.7 | 38.8 |
| o7c53_g5 SD6, direct | 605.0 ± 3.5 | 1010.9 ± 4.5 | 42.7 ± 0.9 | 39.1 ± 0.9 |
| o7c53_g5 SD6, census | 604.0 | 1013.1 | 42.4 | 38.8 |
| o7c33 SI1000, direct | 241.5 ± 1.6 | 531.7 ± 2.3 | 52.5 ± 0.7 | 50.2 ± 0.7 |
| o7c33 SI1000, census | 241.3 | 527.4 | 53.2 | 50.1 |

The largest deviation is the SI1000 pass rule at $+1.9\sigma$. Two sanity checks came out clean. All 23,410,077
non-aborted rows with no fired location were kept, and no attempt was unsupported. The fired locations per attempt
match $\sum_l r_l$ within 1.6 standard errors (slightly low under SD6, as expected, since faults after an abort are
never reached).

## 2. Code audit of `census.py`

We read `census.py` against `protosim.cpp`, `src/circuit.h` and `src/sim.h` of `studies/R12R_rtcorr/engine` and found
nothing that biases $B$.

1. Pauli counts. `noise_npauli` gives 3, 15, 1, 1, 8, 80, 2, 2, 35 for QDEP1, QDEP2, QXERR, QZERR, TDEP1, TDEP2,
   TXERR, TZERR, HDEP2, the same as the census table `NP`. Direct mode fires a location with its rate (geometric
   skipping per rate class) and then draws `noise_pauli(op, rng.below(npauli))`, so each listed Pauli has rate
   $r_{\rm loc}/n_P$. Single mode loops over the same $k$ range. The census function `pauli` is a line-by-line copy of
   `noise_pauli`, and it is used only for the role split. In our rerun the number of distinct $k$ per location,
   counted from the dump, equals $n_P$ for all nine channels.
2. Location list. The engine numbers locations by noise line in file order, `nt/arity` per line, with `tick` the
   index of the enclosing `TICK` (0 after the first one). `parse_locations` does the same, and `census.py` asserts
   the count against `meta.json` and the op and tick of every dump line. Locations with rate 0 are skipped in both.
3. Dump parsing. The engine prints the head, then `"shot":` and the shot object from `write_shot`, which ends the
   line. Splitting at the first `,"shot":` and closing the head brace is correct.
4. Acceptance. `abort=0` changes nothing, since with `abort=1` an attempt aborts exactly when a PS detector fires,
   which `load` rejects anyway. The census recomputes the four parts of the rule and asserts equality with `ok`.
5. Role and stage splits. Every one of the 126 HDEP2 locations of o7c33 SD6 sits on a CC gate (same tick, control
   and target), so "HDEP2 = CC gate" is right. Two-qudit Paulis are split by support as stated. The stage
   bounds use `tick_orig` with the same tick index as the engine. These choices move weight between columns only.
   The splits sum to $B$, and we recomputed the $\lambda$ part of o7c33 SD6 from `faults.npz` (38.8, of which 29.1
   on column qubits and 8.3 on outer ancillas, as stated).
6. Rerun with a new seed (`code/rerun_single.py`, engine seed 300052, 8 samples, our own rate bookkeeping from the
   PIR). For o7c33 SD6 we got the same 51,177 faults, the same $r_f$, no mixed fault, and the same outcome for every
   fault as the census. Our $B$ is 891.0048, equal to the census value to all printed digits.

Two side notes, neither of which affects $B$:

1. The census sets the transient prior to $f_1(d)=\sum_f r_f\,\Pr[d\text{ fired, accepted}\mid f]$. Production
   (`TE.fit`) divides the count by the number of accepted attempts, so its $f_1$ is larger by about $1/Y$ (2.4 for
   o7c33 at $10^{-3}$). The census scan of $f_1\times0.1$ to $\times10$ covers this, and our check 4 uses the
   production estimate directly.
2. The census engine seeds (1 for `single`, 7 for `strat2`, $5000+k$ for `stratk`, 4242 for `diag_pairs`,
   $1000003+l$ for the refinement, which never ran) are not in `seeds.txt`. Seeds 1 and 7 were reused across circuits, which is harmless
   statistically, but the ledger does not record them.

## 3. Yield table and $C$ fits

We recomputed the whole table and every fit (`code/table_check.py`) from the census snapshot and from a fresh
`ana.py --json review_yield/ana.json` run (02:04 Oct 25). From the snapshot all 38 rows and all 12 fits of
CENSUS.md come out identical, for example:

| row | $N$ | $Y_{\max}$ | $e^{-Bp}$ | rel. dev. | $\sigma$ | $z$ |
|---|---|---|---|---|---|---|
| o7c33 SD6, $10^{-3}$, snapshot | 1.1M | 0.40679 | 0.41024 | $-0.84\%$ | 0.11% | $-7.4$ |
| o7c33 SD6, $10^{-3}$, fresh | 5.1M | 0.40614 | 0.41024 | $-1.00\%$ | 0.05% | $-18.9$ |
| o9c33 SI1000, $10^{-3}$, snapshot and fresh | 1.0M | 0.36032 | 0.36843 | $-2.20\%$ | 0.13% | $-16.9$ |

The error bars are right. $\sigma_Y=\sqrt{Y(1-Y)/N}$ is the binomial error over independent chunks with distinct
seeds, the relative error is $\sigma_Y/e^{-Bp}$, and $\sigma(C_p)=\sqrt{(1-Y)/(NY)}/p^2$ is the binomial error of
$\ln Y$ over $p^2$. The fit is the weighted mean of $C_p$ with error $1/\sqrt{\sum w}$. For o7c33 SD6 we get
$C=8817\pm482$ and $\chi^2$ 339.0/4 → 5.0/3, the CENSUS.md values. The fresh run also reproduces the stratified
comparison. At $10^{-3}$ and $2\times10^{-3}$ the new o7c33 SD6 yields (0.40614 and 0.16218) sit $+1.0$ and $-1.1$
standard errors from the stratified sums.

The $C$ table needs three corrections:

1. The fit range is not what the text says. `aggregate.py` fits every measured $p$. So the six SD6 fits include
   $2\times10^{-4}$, and the SI1000 fits of o7c35, o7c53, o7c53_g5 and o9c33 use only $5\times10^{-4}$ and
   $10^{-3}$ (no $2\times10^{-3}$ data existed then). Only o5c33 and o7c33 SI1000 match the stated range. Dropping
   $2\times10^{-4}$ moves the SD6 values by at most 0.1 error bars, but it changes the o7c33 SD6 $\chi^2$ from 5.0/3
   to 0.3/2.
2. The errors are not scaled where $\chi^2/{\rm ndf}>1$. For o9c33 SD6 ($\chi^2$ 21.3/3) the scaled error is about
   1500 rather than 560, if a single $C$ is quoted at all.
3. With the data now on disk the fits move. o7c33 SD6 (5.1M attempts at $10^{-3}$, 3.4M at $2\times10^{-3}$) gives
   $9430\pm270$ ($\chi^2$ 6.9/3) instead of $8820\pm480$. The four SI1000 points that now have
   $2\times10^{-3}$ data fall, the same falling-$C_p$ pattern as o9c33 SD6:

| point | CENSUS.md $C$ | fresh $C$, $2\times10^{-4}$ to $2\times10^{-3}$ | $\chi^2$/ndf with $C$ |
|---|---|---|---|
| o7c35 SI1000 | 22160 ± 1600 | 20640 ± 850 | 2.0/3 |
| o7c53 SI1000 | 23070 ± 1620 | 20170 ± 860 | 8.3/3 |
| o7c53_g5 SI1000 | 22210 ± 1830 | 20070 ± 1030 | 5.0/3 |
| o9c33 SI1000 | 22560 ± 1230 | 18820 ± 580 | 12.9/3 |

So a single $C$ fails for o9c33 under both noise models and is marginal for o7c53 SI1000. The conclusion of
CENSUS.md, that $C_{\rm eff}$ depends on the fitted range and that the stratified sum is the safer predictor, gets
stronger with these data.

The 2e-4 check of $B$ in CENSUS.md ("checks $B$ itself to about 0.3%") is fair. One point deserves a remark. At
$2\times10^{-4}$, o7c33 SD6 sits $+2.6\sigma$ above $e^{-Bp-C_2p^2}$ with the two-fault $C_2$, which would imply
$B=885.3\pm2.2$. Our direct run gives $890.2\pm3.0$, so that point is a fluctuation, not a sign of a wrong $B$.

## 4. Accepted single faults do not fail

`code/redecode.py` draws 2,000 of the 230,280 accepted single-fault shots of o7c33 SD6 from
`census/res/o7c33_SD6.acc.jsonl.gz` (reservoir sample, numpy seed 20261025, not an engine seed) and follows
`t60t.py` call by call. It builds `SoftAnalyzer` on the $10^{-3}$ circuit with $q=9\times10^{-5}$, runs `load` and
`A.decode(sh, only=ok)`, builds `LiftGap2(mZ, drop_dets=mZ.flag_cols)` and `TransientExtras(..., kappa=0.2,
scale=1.0)`, and decodes Z with `decode_with_extras` and $b_z=b_0\oplus p_{Z0}\oplus p_Z$. Unlike the census, we fit the
transient prior exactly as production does, with `TE.fit` on the 40,398 accepted attempts of the production chunk
`out/o7c33_SD6_0.001/o7c33_SD6_0.001.s200002.jsonl.gz`.

| decoding | shots with extras | $1-F>10^{-6}$ | largest $1-F$ | smallest $\min(g_X,g_Z)$ |
|---|---|---|---|---|
| production $f_1$ | 121 | 0 | $2.2\times10^{-16}$ | 42.1 dB |
| $f_1\times0.1$ | 121 | 0 | $2.2\times10^{-16}$ | 34.8 dB |
| $f_1\times10$ | 121 | 0 | $2.2\times10^{-16}$ | 42.1 dB |
| no transient extras | | 0 | $2.2\times10^{-16}$ | |

All 2,000 shots are accepted again on reload, and the census lists each of their faults as always accepted. The
sample holds 1,184 QDEP2, 597 QDEP1, 109 TDEP2, 38 TDEP1, 28 QZERR, 15 QXERR, 11 HDEP2, 9 TXERR and 9 TZERR
faults. The Z-sector matching of `A.decode` and `LiftGap2` agree on all 2,000 shots, so the
$b_0\oplus p_{Z0}\oplus p_Z$ step of `t60t.py` equals the plain LiftGap2 decision here. With the decision taken
directly from LiftGap2 the result is the same. So $1-F=0$ to machine precision holds for this sample, which bounds
the failing fraction of accepted o7c33 SD6 single-fault shots below $1.2\times10^{-3}$ (90% confidence).

## Files

Under `$BASE/studies/LADDER/review_yield/` (laptop mirror `handoff/qcat/studies/LADDER/review_yield/` has this note and
the small result files):

| file | contents |
|---|---|
| `REVIEW.md` | this note |
| `code/direct_B.py`, `code/run_direct.sh` | check 1 (labrun 20261025-005519, 68 min) |
| `direct/*.sum.json`, `*.engine.json`, `*.nf.jsonl.gz` | per chunk counts, engine aggregates, rows with a fired location |
| `code/combine_direct.py`, `direct_B.json` | pooled check 1 |
| `code/pircmp.py`, `logs/pircmp.log` | circuit comparison $10^{-5}$ against $10^{-3}$ |
| `code/rerun_single.py`, `rerun_single_o7c33_SD6.json` | census rerun with seed 300052 |
| `code/table_check.py`, `table_check_snapshot.txt`, `table_check_fresh.txt`, `ana.json` | check 3 |
| `code/redecode.py`, `redecode_o7c33_SD6.json` | check 4 |
| `code/run_rest.sh`, `code/take_seeds.py`, `logs/` | job script for checks 2 to 4 (labrun 20261025-020348), seed helper, logs |

Outside this folder we added engine seeds 300001 to 300052 to `seeds.txt` (one line each, with a note) and the three
$10^{-5}$ circuits in `pir/o7c33/` and `pir/o7c53_g5/`.
