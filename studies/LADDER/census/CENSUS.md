# Single-fault census of the ladder points (Oct 25 2026)

We enumerated every single fault of the six plain-pass points under SD6 and SI1000 at $p=10^{-3}$, applied the
production acceptance to each, and got the exact first-order yield coefficient $B$, its split by location, stage and
rejection rule, and the decoded fidelity of every accepted single fault. We then compared $e^{-Bp}$ with the
measured $Y_{\max}$ and measured the second-order term. Everything lives in `$BASE/studies/LADDER/census/`. The
machine-readable numbers are in `census.json`.

## Summary

The main results are as follows:

1. $B$ (SD6 / SI1000): o5c33 635.1 / 639.9, o7c33 891.0 / 872.0, o9c33 1020.6 / 998.5, o7c35 1551.6 / 1376.9,
   o7c53 1552.7 / 1389.8, o7c53_g5 1698.3 / 1592.2. Every fault was accepted or rejected the same way in all 8
   samples, so we see no sampling error in $B$.
2. $e^{-Bp}$ matches the measured $Y_{\max}$ within 0.1% at $p=2\times10^{-4}$. The measured yield falls below it
   by 0.06 to 0.7% at $5\times10^{-4}$, by 0.2 to 2.3% at $10^{-3}$ and by 1.3 to 5.4% at $2\times10^{-3}$, up to
   26 standard errors. A second-order term is needed for $p\ge5\times10^{-4}$.
3. The second-order term comes mostly from pairs of outer-code X faults near a column qubit. The real-time column
   correction (`rt_outer_x`) fixes one such fault, two of them make it misfire or stay silent, and $\lambda$ then
   rejects the shot. So the yield picks up an outer-code dependence at second order: the two-fault coefficient is
   3.4k, 13.6k and 21.2k for the 5x5, 7x7 and 9x9 outer codes (SD6). A negative third-order term is also sizable,
   so the effective $C$ over $5\times10^{-4}\le p\le2\times10^{-3}$ is smaller than the two-fault value.
4. No accepted single fault fails. We decoded 4,498,656 accepted single-fault shots (562,332 distinct accepted
   faults) with the production decoder. None has $1-F>10^{-6}$, and the largest $1-F$ is $4.4\times10^{-16}$. So
   $t\ge2$ holds for all six points under both noise models.

## Method

The steps are as follows:

1. **Faults.** `census.py` parses the PIR into the engine's location list (noise lines in file order, one location
   per target or target pair) and checks it against `meta.json` (`nloc`) and against the op and tick of every
   engine dump line. A fault $f$ is a location and one Pauli of its channel. Its rate is
   $r_f=r_{\rm loc}/n_P$, with $n_P$ = 3, 15, 1, 1, 8, 80, 2, 2, 35 for QDEP1, QDEP2, QXERR, QZERR, TDEP1, TDEP2,
   TXERR, TZERR, HDEP2. That is how `direct` mode draws them: a location fires with its rate and then picks a
   Pauli uniformly (`sample_pauli`).
2. **Shots.** `protosim_r12 <pir> single samples=8 dump=1 abort=0 seed=1`. Each fault runs 8 times with different
   random ideal outcomes. The dump line is `{"loc","k","sample","op","tick","blk","p","shot":{...}` with the outer
   brace left open by the engine, so we parse the head and the shot object separately.
3. **Acceptance.** We feed the shot objects in batches to `SoftAnalyzer(pir, policy='tl2s', rejw='layers',
   xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark').load`, the production rule. A shot is kept iff no PS
   detector fired, `CatalystSeries.accept_matrix2` passes, the final readout has zero $H_X$ syndrome and raw
   $\lambda=1$. We recompute the four parts ourselves and assert that they reproduce `load`'s `ok` for every shot.
   `abort=0` gives the same acceptance as production's `abort=1`, since an abort happens only when a PS detector
   fires. Unsupported shots would count as rejected, but there were none. Faults with mixed outcomes across
   samples would be rerun with 64 samples, but there were none either.
4. **$B$.** $B=\sum_f (r_f/p)\,\Pr[f\text{ alone is rejected}]$, with the probability averaged over the samples.
   The PIRs at $5\times10^{-4}$ and $2\times10^{-3}$ differ from those at $10^{-3}$ only in the rate tokens (we
   diffed them), so one $B$ serves every $p$.
5. **Splits.** Qudit roles come from `meta.json` names and the `BRANCHQ` lines. `o_d*` are outer data, split into
   column qubits (the `BRANCHQ` targets) and the rest. `o_z*` and `o_x*` are outer check ancillas. `p*_c*` are the
   copies, which double as copy flags after the unfan. `cat.d*` are catalyst data and `cat.a*`, `cat.b*` catalyst
   ancillas. Every HDEP2 location counts as a CC gate. Any other fault goes to the role of each qudit its Pauli acts
   on, half to each if it acts on two. Stages use `protocol.json` phases on original ticks (`tick_orig`), as
   follows:
    1. outer preparation: qubit locations before `outer_prep.t1`
    2. catalyst preparation: qutrit locations before `catalyst_prep.t1`
    3. final checks: anything at or after `final_check.t0`, mostly the catalyst readout errors
    4. pass layers and catalyst cycles: everything else, including every location on a copy and every CC gate

   Rejection reasons are assigned in pipeline order (PS abort, catalyst pass rule, final syndrome, $\lambda$).
   `census.json` also has the non-exclusive version (`by_reason_any`).
6. **Safety.** Every accepted shot goes through the calls `t60t.py` makes: `A.decode` (X sector LiftGap2), then the
   Z sector LiftGap2 with `TransientExtras` (kappa 0.2, scale 1), then $F$ from `fidelity`. Production fits the
   transient prior `f1` to the accepted shots of a 100k chunk. We set it to the first-order expectation of that
   estimate, the rate-weighted frequency of each catalyst deviation among accepted single faults, floored at
   $0.5/n$ with $n=10^5e^{-Bp}$. We repeated the decoding with `f1` scaled by 0.1 and by 10, and also without the
   transient extras.
7. **Yield.** `aggregate.py` runs `code/ana.py --json` (snapshot `ana_snapshot.json`, taken Oct 25 00:40, 1.0 to
   1.1M attempts per point and $p$). It compares $Y_{\max}$ with $e^{-Bp}$ and fits one $C$ in
   $-\ln Y=Bp+Cp^2$ with $B$ held fixed, using $C_p=(-\ln Y_{\max}-Bp)/p^2$ and its binomial error.
8. **Second-order checks**, not fitted to the data, as follows:
    1. `strat2.py`: two-fault shots (`strat k=2`, abort=1, 2M shots per SD6 point). To second order
       $-\ln Y=Bp+\tfrac12\sum_l(r_l\rho_l)^2+\sum_{l<l'}r_lr_{l'}\,\mathbb E[a_fa_{f'}-A_{ff'}]$, with $a_f$ the
       census acceptance, $A_{ff'}$ the acceptance of the pair and $\rho_l$ the rejection probability of location
       $l$. The strat draw of location pairs is proportional to $o_lo_{l'}$, so the sample mean of
       $a_fa_{f'}-A_{ff'}$ times $\Lambda_2=\sum_{l<l'}r_lr_{l'}/p^2$ gives $C$.
    2. `stratk.py`: $Y(p)=\prod_l(1-r_l)\sum_k e_k(o)A_k$, with $A_k$ the production acceptance of exactly $k$
       faults (200k shots per $k$, $k\le26$) and $e_k$ the elementary symmetric polynomials of the odds. This has
       no expansion in $p$. We ran it for o7c33 and o5c33 under SD6.
    3. `diag_pairs.py`: which pairs are accepted one at a time but rejected together by $\lambda$ alone, and
       whether a real-time outer decoder fired in those shots (400k two-fault shots, o7c33 SD6).
    4. In `aggregate.py`, $C_{\rm TL2}$: the pairs of accepted faults whose tolerated catalyst deviations fall in
       two different slots of one check series, which `accept_matrix2` rejects together.

## Commands

From `$BASE` on hertz, at nice 10 through labrun, one process at a time:

```
bash studies/LADDER/census/run_all.sh        # census.py <name> <noise> --samples 8 --refine 64, all 12 circuits (46 min)
python3 studies/LADDER/census/strat2.py <name> SD6 --shots 2000000 --seed 7       # 4 to 11 min each
python3 studies/LADDER/census/stratk.py o7c33 SD6 --kmax 26 --shots 200000        # 12 min
python3 studies/LADDER/census/stratk.py o5c33 SD6 --kmax 20 --shots 200000
python3 studies/LADDER/census/diag_pairs.py o7c33 SD6 --shots 400000
python3 studies/LADDER/census/aggregate.py   # runs code/ana.py, writes census.json
```

The SI1000 circuits at $10^{-3}$ already existed when we called `batch.ensure_pir` (built at 22:40), so
`build_si.sh` did nothing. The whole job used about 1.9 core-hours.

## $B$

| point | SD6 | SI1000 | $\sum_f r_f/p$ (SD6 / SI1000) | accepted / rejected faults, SD6 | accepted / rejected faults, SI1000 |
|---|---|---|---|---|---|
| o5c33 | 635.1 | 639.9 | 2461 / 3128 | 11126 / 16208 | 23090 / 21226 |
| o7c33 | 891.0 | 872.0 | 5761 / 7248 | 28785 / 22392 | 55785 / 29992 |
| o9c33 | 1020.6 | 998.5 | 9893 / 12701 | 53014 / 24352 | 99915 / 33080 |
| o7c35 | 1551.6 | 1376.9 | 7105 / 8212 | 32205 / 40064 | 63343 / 51622 |
| o7c53 | 1552.7 | 1389.8 | 7105 / 8208 | 32153 / 40116 | 63103 / 51846 |
| o7c53_g5 | 1698.3 | 1592.2 | 7236 / 8572 | 32218 / 40854 | 67595 / 55724 |

### Where $B$ comes from

By role, SD6:

| point | $B$ | outer data | outer anc. | column | copies, flags | CC gates | cat. data | cat. anc. |
|---|---|---|---|---|---|---|---|---|
| o5c33 | 635.1 | 0.0 | 4.7 | 27.9 | 75.0 | 85.4 | 342.4 | 99.7 |
| o7c33 | 891.0 | 0.0 | 8.3 | 46.9 | 105.0 | 121.4 | 488.8 | 120.7 |
| o9c33 | 1020.6 | 0.0 | 13.4 | 61.2 | 135.0 | 154.3 | 536.1 | 120.7 |
| o7c35 | 1551.6 | 0.0 | 8.3 | 46.9 | 105.0 | 202.3 | 972.2 | 217.0 |
| o7c53 | 1552.7 | 0.0 | 8.3 | 46.9 | 105.0 | 202.3 | 972.9 | 217.4 |
| o7c53_g5 | 1698.3 | 0.0 | 9.3 | 66.5 | 259.9 | 202.3 | 942.9 | 217.4 |

By role, SI1000:

| point | $B$ | outer data | outer anc. | column | copies, flags | CC gates | cat. data | cat. anc. |
|---|---|---|---|---|---|---|---|---|
| o5c33 | 639.9 | 0.0 | 4.9 | 29.9 | 121.0 | 85.4 | 306.9 | 91.8 |
| o7c33 | 872.0 | 0.0 | 11.9 | 59.7 | 154.9 | 121.4 | 408.8 | 115.2 |
| o9c33 | 998.5 | 0.0 | 20.6 | 92.5 | 170.7 | 154.3 | 445.2 | 115.2 |
| o7c35 | 1376.9 | 0.0 | 11.9 | 60.1 | 155.9 | 202.3 | 745.0 | 201.6 |
| o7c53 | 1389.8 | 0.0 | 11.9 | 60.1 | 155.9 | 202.3 | 741.6 | 217.9 |
| o7c53_g5 | 1592.2 | 0.0 | 13.1 | 78.9 | 355.4 | 202.3 | 724.6 | 217.9 |

By stage (SD6 / SI1000):

| point | outer prep. | cat. prep. | pass layers, cat. cycles | final checks |
|---|---|---|---|---|
| o5c33 | 0.0 / 0.1 | 143.1 / 139.2 | 483.0 / 454.9 | 9.0 / 45.7 |
| o7c33 | 0.0 / 0.1 | 143.1 / 139.2 | 739.0 / 687.0 | 9.0 / 45.7 |
| o9c33 | 0.0 / 0.1 | 143.1 / 139.2 | 868.6 / 813.5 | 9.0 / 45.7 |
| o7c35 | 0.0 / 0.1 | 240.3 / 231.4 | 1296.3 / 1069.3 | 15.0 / 76.1 |
| o7c53 | 0.0 / 0.1 | 240.7 / 247.4 | 1297.1 / 1066.2 | 15.0 / 76.1 |
| o7c53_g5 | 0.0 / 0.1 | 240.7 / 247.4 | 1442.7 / 1268.6 | 15.0 / 76.1 |

By rejection rule, exclusive in pipeline order, with the share of $B$:

| point | noise | PS abort | catalyst pass rule | final syndrome | $\lambda$ |
|---|---|---|---|---|---|
| o5c33 | SD6 | 250.0 (39%) | 338.5 (53%) | 25.7 (4%) | 20.9 (3%) |
| o7c33 | SD6 | 303.2 (34%) | 523.4 (59%) | 25.7 (3%) | 38.8 (4%) |
| o9c33 | SD6 | 356.4 (35%) | 585.0 (57%) | 25.6 (3%) | 53.6 (5%) |
| o7c35 | SD6 | 428.0 (28%) | 1044.7 (67%) | 40.1 (3%) | 38.8 (3%) |
| o7c53 | SD6 | 428.4 (28%) | 1043.1 (67%) | 42.4 (3%) | 38.8 (2%) |
| o7c53_g5 | SD6 | 604.0 (36%) | 1013.1 (60%) | 42.4 (2%) | 38.8 (2%) |
| o5c33 | SI1000 | 182.7 (29%) | 384.6 (60%) | 53.3 (8%) | 19.4 (3%) |
| o7c33 | SI1000 | 241.3 (28%) | 527.4 (60%) | 53.2 (6%) | 50.1 (6%) |
| o9c33 | SI1000 | 282.1 (28%) | 578.1 (58%) | 53.3 (5%) | 85.0 (9%) |
| o7c35 | SI1000 | 285.5 (21%) | 953.1 (69%) | 87.8 (6%) | 50.5 (4%) |
| o7c53 | SI1000 | 285.5 (21%) | 964.0 (69%) | 89.8 (6%) | 50.5 (4%) |
| o7c53_g5 | SI1000 | 504.5 (32%) | 947.0 (59%) | 89.8 (6%) | 50.9 (3%) |

What we read from these tables is as follows:

1. **Catalyst data dominate.** Catalyst data errors, nearly all in the pass and nearly all caught by the catalyst
   pass rule as persistent deviations, give about half of $B$. Going from qsurf 3x3 to 3x5 or 5x3 at $w=7$ adds
   661 to $B$ under SD6. Of that, 484 comes from catalyst data, 96 from catalyst ancillas and 81 from the larger
   CC groups.
2. **The outer code costs no yield directly.** No single outer data fault is rejected, and the outer preparation
   contributes nothing under SD6. Under SI1000 it contributes 0.07, from one idle on column qubit `o_d3` at the
   first fan-out tick. A larger outer code raises
   $B$ only through the longer pass ($w$ layers per gate). From o5c33 to o7c33 that adds 256 (catalyst data +146,
   CC +36, copies +30, catalyst ancillas +21, column +19), and from o7c33 to o9c33 it adds 130.
3. **Orientation does not matter.** o7c35 and o7c53 have the same $B$ within 0.1% (SD6) and 0.9% (SI1000).
4. **Five groups cost copies.** The 5-group partition (o7c53_g5) costs +146 (SD6) and +202 (SI1000) over o7c53.
   Copies and their flags account for +155 and +200 of that. The PS share of $B$ rises from 28% to 36% (SD6).
5. **Rule shares.** The catalyst pass rule gives 53 to 69% of $B$, PS aborts 21 to 39%, the final syndrome 2 to 8%
   and $\lambda$ 2 to 9%. The $\lambda$ part is single faults on column qubits that no detector sees. They come
   from the column idles and from the CX gates between a column qubit and an outer check ancilla or a copy (for
   o7c33 SD6, 29.1 of the 38.8 sits on column qubits and 8.3 on outer ancillas). It grows with $w$: 20.9, 38.8 and
   53.6 for o5c33, o7c33 and o9c33 under SD6.

## Yield: measured against $e^{-Bp}$

Here $N$ is the number of attempts, $\sigma$ the binomial error of the relative deviation, and $z$ the deviation in
units of the measured error.

| point | noise | $p$ | $N$ | $Y_{\max}$ measured | $e^{-Bp}$ | rel. dev. | $\sigma$ | $z$ |
|---|---|---|---|---|---|---|---|---|
| o5c33 | SD6 | 2e-4 | 1.0M | 0.88071 | 0.88072 | -0.00% | 0.04% | -0.0 |
| o5c33 | SD6 | 5e-4 | 1.1M | 0.72750 | 0.72794 | -0.06% | 0.06% | -1.0 |
| o5c33 | SD6 | 1e-3 | 1.1M | 0.52869 | 0.52990 | -0.23% | 0.09% | -2.5 |
| o5c33 | SD6 | 2e-3 | 1.1M | 0.27716 | 0.28079 | -1.29% | 0.15% | -8.5 |
| o7c33 | SD6 | 2e-4 | 1.0M | 0.83728 | 0.83677 | +0.06% | 0.04% | +1.4 |
| o7c33 | SD6 | 5e-4 | 1.1M | 0.63924 | 0.64050 | -0.20% | 0.07% | -2.8 |
| o7c33 | SD6 | 1e-3 | 1.1M | 0.40679 | 0.41024 | -0.84% | 0.11% | -7.4 |
| o7c33 | SD6 | 2e-3 | 1.1M | 0.16236 | 0.16830 | -3.53% | 0.21% | -16.9 |
| o9c33 | SD6 | 2e-4 | 1.0M | 0.81521 | 0.81536 | -0.02% | 0.05% | -0.4 |
| o9c33 | SD6 | 5e-4 | 1.1M | 0.59708 | 0.60030 | -0.54% | 0.08% | -6.9 |
| o9c33 | SD6 | 1e-3 | 1.1M | 0.35366 | 0.36037 | -1.86% | 0.13% | -14.7 |
| o9c33 | SD6 | 2e-3 | 1.1M | 0.12321 | 0.12986 | -5.12% | 0.24% | -21.2 |
| o7c35 | SD6 | 2e-4 | 1.0M | 0.73283 | 0.73321 | -0.05% | 0.06% | -0.8 |
| o7c35 | SD6 | 5e-4 | 1.1M | 0.45846 | 0.46033 | -0.41% | 0.10% | -3.9 |
| o7c35 | SD6 | 1e-3 | 1.1M | 0.20918 | 0.21190 | -1.29% | 0.18% | -7.0 |
| o7c35 | SD6 | 2e-3 | 1.1M | 0.04274 | 0.04490 | -4.82% | 0.43% | -11.2 |
| o7c53 | SD6 | 2e-4 | 1.0M | 0.73287 | 0.73305 | -0.02% | 0.06% | -0.4 |
| o7c53 | SD6 | 5e-4 | 1.1M | 0.45895 | 0.46008 | -0.24% | 0.10% | -2.4 |
| o7c53 | SD6 | 1e-3 | 1.1M | 0.20946 | 0.21167 | -1.04% | 0.18% | -5.7 |
| o7c53 | SD6 | 2e-3 | 1.1M | 0.04272 | 0.04480 | -4.66% | 0.43% | -10.8 |
| o7c53_g5 | SD6 | 2e-4 | 1.0M | 0.71138 | 0.71201 | -0.09% | 0.06% | -1.4 |
| o7c53_g5 | SD6 | 5e-4 | 1.0M | 0.42681 | 0.42777 | -0.23% | 0.12% | -2.0 |
| o7c53_g5 | SD6 | 1e-3 | 1.0M | 0.18055 | 0.18299 | -1.33% | 0.21% | -6.3 |
| o7c53_g5 | SD6 | 2e-3 | 1.0M | 0.03223 | 0.03349 | -3.74% | 0.53% | -7.1 |
| o5c33 | SI1000 | 5e-4 | 1.0M | 0.72487 | 0.72619 | -0.18% | 0.06% | -3.0 |
| o5c33 | SI1000 | 1e-3 | 1.0M | 0.52408 | 0.52735 | -0.62% | 0.09% | -6.5 |
| o5c33 | SI1000 | 2e-3 | 1.0M | 0.27127 | 0.27809 | -2.45% | 0.16% | -15.4 |
| o7c33 | SI1000 | 5e-4 | 1.0M | 0.64456 | 0.64663 | -0.32% | 0.07% | -4.3 |
| o7c33 | SI1000 | 1e-3 | 1.0M | 0.41181 | 0.41813 | -1.51% | 0.12% | -12.8 |
| o7c33 | SI1000 | 2e-3 | 1.0M | 0.16532 | 0.17484 | -5.44% | 0.21% | -25.6 |
| o9c33 | SI1000 | 5e-4 | 1.0M | 0.60329 | 0.60698 | -0.61% | 0.08% | -7.5 |
| o9c33 | SI1000 | 1e-3 | 1.0M | 0.36032 | 0.36843 | -2.20% | 0.13% | -16.9 |
| o7c35 | SI1000 | 5e-4 | 1.0M | 0.49997 | 0.50236 | -0.48% | 0.10% | -4.8 |
| o7c35 | SI1000 | 1e-3 | 1.0M | 0.24669 | 0.25236 | -2.25% | 0.17% | -13.2 |
| o7c53 | SI1000 | 5e-4 | 1.0M | 0.49569 | 0.49913 | -0.69% | 0.10% | -6.9 |
| o7c53 | SI1000 | 1e-3 | 1.0M | 0.24366 | 0.24913 | -2.20% | 0.17% | -12.7 |
| o7c53_g5 | SI1000 | 5e-4 | 1.0M | 0.44794 | 0.45109 | -0.70% | 0.11% | -6.3 |
| o7c53_g5 | SI1000 | 1e-3 | 1.0M | 0.19925 | 0.20348 | -2.08% | 0.20% | -10.6 |

The first-order rule holds where it should. At $2\times10^{-4}$ every SD6 point sits within 0.1% and 1.4 standard
errors of $e^{-Bp}$, which also checks $B$ itself to about 0.3%. Above that the measured yield is always lower,
and the gap grows like $p^2$.

## Second-order term

A second-order term is needed. The data give the following effective $C$ in $-\ln Y=Bp+Cp^2$, with $B$ fixed from
the census and $C$ fitted over $5\times10^{-4}\le p\le2\times10^{-3}$:

| point | $C$ fit, SD6 | $\chi^2$/ndf, first order → with $C$ | $C$ fit, SI1000 | $\chi^2$/ndf, first order → with $C$ | $C$ two-fault, SD6 | $C_{\rm TL2}$, SD6 / SI1000 |
|---|---|---|---|---|---|---|
| o5c33 | 3090 ± 350 | 79/4 → 1.1/3 | 6240 ± 370 | 281/3 → 0.2/2 | 3370 ± 100 | 570 / 3540 |
| o7c33 | 8820 ± 480 | 339/4 → 5.0/3 | 14170 ± 500 | 801/3 → 1.1/2 | 13620 ± 410 | 1210 / 8340 |
| o9c33 | 14460 ± 560 | 687/4 → 21.3/3 | 22560 ± 1230 | 335/2 → 0.4/1 | 21240 ± 900 | 1210 / 8690 |
| o7c35 | 12710 ± 940 | 185/4 → 0.8/3 | 22160 ± 1600 | 192/2 → 0.7/1 | 17710 ± 590 | 2130 / 14690 |
| o7c53 | 11430 ± 940 | 150/4 → 0.8/3 | 23070 ± 1620 | 206/2 → 1.5/1 | 17480 ± 590 | 2270 / 14850 |
| o7c53_g5 | 10630 ± 1120 | 94/4 → 3.0/3 | 22210 ± 1830 | 150/2 → 2.1/1 | 15740 ± 590 | 2270 / 15210 |

With the fitted $C$ the data are consistent ($\chi^2$ near ndf) except o9c33 SD6. There $C_p$ falls from 21.6k at
$5\times10^{-4}$ to 13.1k at $2\times10^{-3}$, so a single $C$ is not enough.

The two-fault coefficient is the true $p^2$ term. It is larger than the fitted $C$ because the next term is negative
and not small. The stratified sum shows this without any expansion:

| point | $p$ | $Y_{\max}$ measured | $Y$ stratified | $z$ | $C_{\rm eff}=(-\ln Y-Bp)/p^2$, stratified |
|---|---|---|---|---|---|
| o7c33 SD6 | 5e-4 | 0.63924 ± 0.00046 | 0.63851 ± 0.00042 | +1.2 | 12490 ± 2640 |
| o7c33 SD6 | 1e-3 | 0.40679 ± 0.00047 | 0.40572 ± 0.00037 | +1.8 | 11080 ± 910 |
| o7c33 SD6 | 2e-3 | 0.16236 ± 0.00035 | 0.16252 ± 0.00023 | -0.4 | 8740 ± 360 |
| o5c33 SD6 | 5e-4 | 0.72750 ± 0.00042 | 0.72691 ± 0.00044 | +1.0 | 5670 ± 2430 |
| o5c33 SD6 | 1e-3 | 0.52869 ± 0.00048 | 0.52778 ± 0.00045 | +1.4 | 4000 ± 850 |
| o5c33 SD6 | 2e-3 | 0.27716 ± 0.00043 | 0.27732 ± 0.00034 | -0.3 | 3110 ± 310 |

The stratified sums reproduce the measured yields within 2 standard errors at all three $p$. So the engine's
`strat` and `direct` modes agree, and the census acceptance is the production one. For o7c33 the effective
coefficient falls from the two-fault value 13.6k toward 8.7k at $2\times10^{-3}$, which fits
$-\ln Y\approx Bp+Cp^2-Dp^3$ with $D\approx2.4\times10^6$. For o5c33, $D$ is consistent with zero.

The sources of the $p^2$ term in the SD6 two-fault runs are as follows:

1. **Outer pairs rejected by $\lambda$.** These pairs give +4.5k, +15.7k and +25.5k for o5c33, o7c33 and o9c33,
   against net coefficients of 3.4k, 13.6k and 21.2k. The pairs are an X-type fault on a column qubit together with one on an outer
   data qubit, an outer ancilla readout or another column fault, all between gate 1 and gate 2. In the
   diagnostic run 283 of 373 such shots had a real-time outer decoder (`rt_outer_x`) fire. A single X on a column
   qubit in that interval is corrected in real time and accepted. A second nearby fault makes the correction fire
   wrongly or stay silent, the control of the next CC layers is wrong, and $\lambda$ rejects. Many partner faults
   share one such hub, so at finite $p$ the pair count overcounts. That is the negative $p^3$ term.
2. **Two tolerated catalyst deviations on one check.** `accept_matrix2` rejects them together. This gives 0.6k to
   2.3k under SD6, and the two-fault runs agree (`pass_rule` share 0.6k, 1.2k, 1.4k for o5c33, o7c33, o9c33). Under
   SI1000 the readout errors are $5p$, so $C_{\rm TL2}$ is 3.5k to 15k, which accounts for 40 to 70% of the fitted
   $C$ there.
3. **Rescues.** Pairs where a second fault cancels a rejected one give $-1.9$k to $-6.1$k. The largest single
   class is two catalyst data faults.
4. **Self term.** The term $\tfrac12\sum_l(r_l\rho_l)^2/p^2$ adds 0.3k to 0.8k.

Plainly, the measured data support $-\ln Y_{\max}=Bp+C_{\rm eff}p^2$ with $B$ from the census and $C_{\rm eff}$ from
the fit table, for $5\times10^{-4}\le p\le2\times10^{-3}$. These $C_{\rm eff}$ are fits to data, not derived. For
$p\le2\times10^{-4}$, $e^{-Bp}$ alone is good to 0.1%. Outside the fitted range we would trust the stratified sum
over either form. `census.json` carries $e^{-Bp}$ on the requested grid (`Y_pred`), the same with the fitted $C$
(`Y_pred_with_C`) and with the two-fault $C$ (`Y_pred_with_C_two_fault`, SD6 only). Above $2\times10^{-3}$ none of
these has been checked against data.

## Single-fault safety

| noise | accepted faults | accepted shots decoded | $1-F>10^{-6}$ | largest $1-F$ |
|---|---|---|---|---|
| SD6 | 189,501 | 1,516,008 | 0 | $4.4\times10^{-16}$ |
| SI1000 | 372,831 | 2,982,648 | 0 | $4.4\times10^{-16}$ |

The counts per point are in `census.json` under `safety`. The result is the same without the transient extras and
with `f1` scaled by 0.1 or by 10. Between 3 and 15% of the accepted shots per point carry a catalyst deviation
that produces transient extras. So every point has $t\ge2$ under both noise models, as expected.

## Against the hypothesis in NOTES.md

Our findings against the hypothesis are as follows:

1. **$t\ge2$ holds.** It holds for all six points and both noise models. The single-fault census cannot test the
   predicted $t^*$ of 3, 4 and 5.
2. **$Y\approx e^{-Bp}$ is right at first order and needs more above $5\times10^{-4}$.** The $-\ln Y_{\max}/p$
   values in "First data" (640, 900, 1040, 1560, 1565) are not $B$. They sit 1 to 2% above it at $10^{-3}$, and
   they rise with $p$. For o9c33 SD6 they are 1021.5, 1031.4, 1039.4 and 1046.9 at $2\times10^{-4}$,
   $5\times10^{-4}$, $10^{-3}$ and $2\times10^{-3}$.
3. **New for the rule: an outer-code term in the yield at second order.** The first-order yield does not see the
   outer code except through $w$. The $p^2$ term grows with the outer code size, 3.4k, 13.6k, 21.2k (SD6
   two-fault), and it comes from the real-time column correction. A rule for $Y$ at $p\sim10^{-3}$ needs this term.
   Under SI1000 the TL2 pair term adds about as much again.
4. **Small differences between related points.** o7c35 and o7c53 have the same $B$ and the same $C$ within
   errors. The 5-group partition of o7c53_g5 costs 9% more $B$ (SD6), almost all in copies and flags.

## Files

Cluster, under `$BASE/studies/LADDER/census/`:

| file | contents |
|---|---|
| `CENSUS.md`, `census.json` | this note and the numbers |
| `census.py`, `aggregate.py`, `strat2.py`, `stratk.py`, `diag_pairs.py` | the scripts |
| `run_all.sh`, `run_strat2.sh`, `run_phase2.sh`, `run_phase3.sh`, `build_si.sh` | the job scripts |
| `res/<name>_<noise>.json` | full per-circuit result, including safety and the list of failing shots, which is empty |
| `res/<name>_<noise>.faults.npz` | per fault: location, Pauli index, rate, samples, rejections, reasons, role weights, stage |
| `res/<name>_<noise>.acc.jsonl.gz` | every accepted single-fault shot, as `loc k <shot json>` |
| `res/*.strat2.json`, `res/*.stratk.json`, `res/o7c33_SD6.diag.json` | second-order runs |
| `ana_snapshot.json` | the `ana.py` output we compared with, Oct 25 00:40 |
| `logs/` | run logs |

The laptop mirror `handoff/qcat/studies/LADDER/census/` has `CENSUS.md` and `census.json`.
