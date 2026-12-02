# Review of the LADDER fits and statistics (Oct 25 2026)

We checked the scoring, the exponent fits, the yield fits, the catalyst readout test and the floor comparison of
`REPORT.md` against the frozen snapshot `review_fits/snapshot/` (ana.json, fits.json, tables.md, taken Oct 25 04:26:05
PDT). We wrote our own code for every number below and imported nothing from `studies/LADDER/code`. Where we write "ours"
we mean the snapshot value, and "review" means our recomputation.

## Verdicts

| # | claim | verdict | what must change |
|---|---|---|---|
| 1 | pooling, scoring, tie-safe cuts, chunk accounting | holds | nothing in the counts. Two overflow shares in the text are wrong, see item 6 |
| 2a | $t$ and its 68% interval for o5c33, o7c33, o9c33 SD6 and cultivation $d_1=5$ at $u=1$ | holds | the "failures" column of the exponent table counts every $p$, not the fit window |
| 2b | cultivation $d_1=3$ SD6, $t=2.7\,[2.6,2.7]$ at $u=1$ | fails | the power law is rejected, deviance 30.1 on 3 dof. Quote $2.66\,[2.54,2.78]$ at least, and say the window moves it from 2.47 to 2.93 |
| 2c | constant mean infidelity per failure | holds for o7c33, fails for o5c33 | for o5c33 the slope of $P$ is $2.71\pm0.07$, the slope of the failure count $2.62\pm0.07$ |
| 3a | $C$ of o7c33 SD6 | holds with a correction | constant $C$ is rejected at $p=0.008$. $9.4$k is a window average. With a cubic term $C=11.8\text{k}\pm0.8\text{k}$ |
| 3b | $C$ of o9c33 SD6 and SI1000 | fails | constant $C$ is rejected at $p=2\times10^{-8}$ and $0.002$. With a cubic term $C=24.4\text{k}\pm1.6\text{k}$ and $26.7\text{k}\pm2.3\text{k}$ |
| 3c | $C$ of o7c33 SI1000, and the binomial errors | holds | none |
| 4 | catalyst readout test, $3\times10^{-9}$ | holds with a correction | the stated probability ignores the error of the o5c33 rate and the cut is stricter for o5c33_ce. Use $1.2\times10^{-5}$ at matched kept share, or $2.9\times10^{-7}$ at the same cut |
| 5 | floor comparison, "at least 2.7 expected, 6 seen, probability 0.06" | fails | the formula divides by $Y_{\max}$ once too often. The prediction is 0.56, and 6 failures have probability $2.7\times10^{-5}$ |
| 6 | other statements | mostly hold | see the list in section 6 |

## 1. Scoring

We rebuilt 25 cells from the raw `*.engine.json` and `*.jsonl.q<q>.npz` files with our own pooling in
`review_fits/code/rebuild.py`. For each cell we took the chunks whose npz and engine files are older than
`out/ana.json`, written at 04:22:40, and checked that they are the chunks the snapshot counts. Score $g=\min(g_X,g_Z)$, cut
$g\ge u\cdot10\log_{10}(1/p)$, failure $1-F>10^{-6}$, $P=\sum(1-F)/n$. Our numbers equal the snapshot in every cell, to
the last digit, for $N$, chunk count, $Y_{\max}$, and for $n$, $k$, the $F=1/2$ count and $P$ at $u=1$ and $u=2$. A
selection of the cells:

| cell | $N$, chunks | $Y_{\max}$ | $u=1$: $n$, $k$, $P$ | $u=2$: $n$, $k$, $P$ |
|---|---|---|---|---|
| o5c33 SD6 $10^{-3}$ | 5,100,000, 51 | 0.528156 | 2,458,751, 224, $7.82\times10^{-5}$ | 1,137,278, 13, $6.60\times10^{-6}$ |
| o5c33_ce SD6 $10^{-3}$ | 5,000,000, 50 | 0.499103 | 2,236,114, 135, $5.22\times10^{-5}$ | 877,529, 0, $<2.6\times10^{-6}$ |
| o7c33 SD6 $5\times10^{-4}$ | 10,100,000, 101 | 0.638599 | 6,428,113, 11, $1.44\times10^{-6}$ | 5,921,277, 1, $1.27\times10^{-7}$ |
| o7c33 SD6 $2\times10^{-3}$ | 6,100,000, 61 | 0.162253 | 808,382, 261, $2.98\times10^{-4}$ | 306,571, 3, $8.97\times10^{-6}$ |
| o7c33 SD6 $3\times10^{-3}$ | 2,600,000, 26 | 0.064340 | 80,382, 85, $9.77\times10^{-4}$ | 13,172, 1, $5.69\times10^{-5}$ |
| o9c33 SD6 $10^{-3}$ | 3,100,000, 31 | 0.353653 | 1,027,785, 24, $1.90\times10^{-5}$ | 921,003, 5, $3.80\times10^{-6}$ |
| o7c53 SD6 $5\times10^{-4}$ | 4,700,000, 47 | 0.458725 | 2,143,717, 6, $2.57\times10^{-6}$ | 1,897,720, 0 |
| o7c53_g5 SD6 $2\times10^{-3}$ | 6,000,000, 60 | 0.032192 | 141,363, 57, $3.71\times10^{-4}$ | 34,859, 0 |
| o5c33 SI1000 $10^{-3}$ | 5,000,000, 50 | 0.523309 | 2,457,134, 249, $7.63\times10^{-5}$ | 1,427,910, 12, $5.25\times10^{-6}$ |
| o7c33 SI1000 $10^{-3}$ | 1,000,000, 10 | 0.411811 | 404,509, 8, $1.67\times10^{-5}$ | 323,738, 1, $3.09\times10^{-6}$ |

The other cells are o5c33, o5c33_ce, o7c33 and o9c33 SD6 at every $p$ from $2\times10^{-4}$ to $3\times10^{-3}$, o9c33
SI1000 at $2\times10^{-3}$ and o5c33 SI1000 at $5\times10^{-4}$. All match.

Checks on the inventory of all 102 point folders, as follows:

1. Ties. No score equals a cut edge in any rebuilt cell at any $u$ from 0.5 to 5. The closest score sits
   $1.4\times10^{-6}$ dB from an edge. `ana.py` uses $\ge$, so the cuts are tie-safe, and they would stay correct if ties
   appeared.
2. Double counting. Every chunk has one engine file and one npz, every npz carries the $q$ of the sweep rule for its
   $p$ and noise model, and no seed appears twice in a folder or in two folders. An md5 over the $g_X,g_Z$ arrays of
   every rebuilt chunk finds no two chunks with the same content.
3. Missing chunks. The snapshot leaves out 8 chunks of o5c33 SI1000 $2\times10^{-3}$ that finished between 04:20:38 and
   04:22:38, while `ana.py` was running. That is expected. o5c33_ce SI1000 has no chunk older than the snapshot, which is
   why the readout-test table has no SI1000 rows although its heading names SI1000. o7c35, o7c53 and o7c53_g5 at
   $p=10^{-2}$ have engine output but no npz, because `t60t.py` stops with a division by zero when no shot is accepted.
   Those cells are absent from every table.
4. Data. No NaN scores, no $F>1$ or $F<0$ beyond rounding. Between 5 and 14,886 kept attempts per cell have
   $0<1-F\le10^{-6}$. They add at most $3.4\times10^{-12}$ to $\sum(1-F)$ and never count as failures.
5. Kept counts per chunk scatter as binomial counts. Over the 25 cells the dispersion statistic is 837 on 859 dof,
   $p=0.70$.

Verdict: holds.

## 2. Exponent fits

We refitted $k_i\sim{\rm Poisson}\bigl(n_i\,a\,(p_i/10^{-3})^t\bigr)$ with $a$ profiled out, by direct maximisation and
root finding at $\Delta\ln L=0.5$, in `review_fits/code/refit.py`. Our values match `fit.py` to 0.005 in every fit of the
snapshot, which is the step of its grid. We also ran a parametric bootstrap of the deviance with 1000 replicas, a
coverage test of the 68% interval with 400 replicas drawn from the fitted model, local slopes between neighbouring $p$,
a curvature term
$\kappa\ln^2(p/10^{-3})$, and the two-term models $A_2p^2+A_3p^3$ and $A_3p^3+A_4p^4$ with non-negative
coefficients.

| fit, $u=1$ | ours | review | deviance / dof | bootstrap $p$ | coverage of 68% | local slopes in the window |
|---|---|---|---|---|---|---|
| o5c33 SD6 | 2.62 [2.56, 2.68] | 2.617 [2.550, 2.684] | 0.56 / 2 | 0.77 | 0.66 | $2.0\pm0.8$, $2.66\pm0.17$, $2.60\pm0.11$ |
| o7c33 SD6 | 3.85 [3.69, 4.03] | 3.852 [3.685, 4.026] | 0.29 / 2 | 0.67 | 0.64 | $3.64\pm0.49$, $3.92\pm0.24$ |
| o9c33 SD6, to $10^{-3}$ | 2.69 [2.00, 3.56] | 2.689 [1.993, 3.563] | 0.65 / 1 | 0.38 | 0.72 | $2.35\pm0.88$ |
| cult $d_1=3$ SD6 | 2.66 [2.63, 2.70] | 2.663 [2.624, 2.702] | 30.1 / 3 | $<10^{-3}$ | model rejected | $2.95\pm0.46$, $2.18\pm0.10$, $2.97\pm0.17$, $2.90\pm0.10$ |
| cult $d_1=5$ SD6 | 2.46 [2.37, 2.55] | 2.457 [2.365, 2.552] | 3.2 / 3 | 0.36 | 0.69 | $3.4\pm1.2$, $2.08\pm0.24$, $2.85\pm0.47$, $2.61\pm0.30$ |

Two-term models, differences in $\ln L$ against the power law, positive when the two-term model is better:

| fit, $u=1$ | $A_2p^2+A_3p^3$ | $A_3p^3+A_4p^4$ | $A_2p^2+A_4p^4$ |
|---|---|---|---|
| o5c33 SD6 | $-0.19$, $A_2=34$, $A_3=5.3\times10^4$ | $-15.2$ | $-2.4$ |
| o7c33 SD6 | $-15.6$ | $+0.05$, $A_3=3.7\times10^3$, $A_4=1.8\times10^7$ | $+0.05$ |
| o9c33 SD6 | $-0.04$ | $-0.07$ | $-0.14$ |
| cult $d_1=3$ SD6 | $+7.0$, deviance 16.0 / 3 | $-34$ | $+11.3$, deviance 7.5 / 3 |
| cult $d_1=5$ SD6 | $+0.5$ | $-14.7$ | $+0.4$ |

What we conclude, as follows:

1. For o5c33, o7c33 and o9c33 SD6 and cultivation $d_1=5$ the power law is adequate, the deviance and the bootstrap
   agree, the curvature term is not significant with $p\ge0.29$, and the stated intervals cover the true $t$ at 64 to
   72% in the bootstrap. The intervals are right as statistical intervals of an effective slope over the window.
2. The data cannot tell the rule's mixtures from a single power law. For o5c33, $A_2p^2+A_3p^3$ fits as well as
   $p^{2.62}$, which agrees with the rule's $t^*=2$ from N1 with an outer $p^3$ term on top. For o7c33,
   $A_3p^3+A_4p^4$ fits as well as $p^{3.85}$, and any $p^2$ term is excluded. For o9c33 nothing is excluded. No
   two-term model fits much better than the power law for these points.
3. Cultivation $d_1=3$ SD6 fails. The deviance is 30.1 on 3 dof, the bootstrap never reaches it, and the local slopes
   jump from $2.18\pm0.10$ on the interval from $3\times10^{-4}$ to $7\times10^{-4}$ to $2.97\pm0.17$ on the next one, a
   $4\sigma$ step. $A_2p^2+A_4p^4$ fits much better, $\Delta\ln L=+11.3$, and still leaves a deviance of 7.5 on 3. The interval
   must be scaled by $\sqrt{30.1/3}=3.2$, which gives $2.66\,[2.54,2.78]$, and the window moves $t$ further, 2.47 over
   $2\times10^{-4}$ to $10^{-3}$ and 2.93 over $5\times10^{-4}$ to $2\times10^{-3}$. The same holds under SI1000,
   deviance 30.0 on 3 at $u=1$ and 17.3 on 3 at $u=1.5$. We suggest checking the $3\times10^{-4}$ and $7\times10^{-4}$
   cultivation cells, which do not line up with their neighbours. o7c35 SD6 at $u=1$ is also poor, deviance 7.7 on 2,
   bootstrap $p=0.018$, so its interval $[2.84,3.60]$ should be about twice as wide.
4. Mean infidelity per failure. For o7c33 at $u=1$ it is $0.84\pm0.06$, $0.93\pm0.02$, $0.92\pm0.01$ at
   $5\times10^{-4}$, $10^{-3}$, $2\times10^{-3}$, constant within errors with $\chi^2=2.0$ on 2, so the slope of $P$,
   $3.88\pm0.17$, equals the slope of the counts. For o5c33 it is $0.745\pm0.023$, $0.858\pm0.014$, $0.875\pm0.007$.
   That is not constant, $\chi^2=28.1$ on 2 and $p=8\times10^{-7}$, because the $F=1/2$ share of the failures falls from
   46% to 22% to 17%. The slope of $P$ is $2.71\pm0.07$ against $2.62\pm0.07$ for the counts. The report should say that $t$ is the
   slope of the failure rate, and give $P$'s slope where they differ.
5. The "failures" column of the exponent table sums $k$ over every $p$, also outside the fit window. The in-window
   counts at $u=1$, 1.5 and 2 are as follows.

   | fit | in window | table |
   |---|---|---|
   | o5c33 SD6 | 1000, 200, 31 | 1022, 202, 31 |
   | o7c33 SD6 | 315, 39, 5 | 400, 45, 6 |
   | o9c33 SD6 | 27, 15, 6 | 30, 17, 7 |
   | cult $d_1=3$ SD6 | 3647, 472, 101 | 13540, 774, 115 |
   | cult $d_1=5$ SD6 | 404, 60, 7 | 498, 68, 8 |
6. Window. The snapshot fits use $2\times10^{-4}$ to $2\times10^{-3}$, as the report says. For cultivation fits.json
   stores no window, and the in-window sums confirm the same one. `fit.py` defaults to $10^{-4}$ to $10^{-3}$ when
   `--pwin` is not given, so a rerun without the flag gives other exponents, for example 3.65 for o7c33 and 2.47 for
   cultivation $d_1=3$.
7. Decoder overflow inside the window. At $2\times10^{-3}$, 5.2% of the kept attempts of o7c33 have score 0, and at
   $10^{-3}$, 5.7% of those of o9c33. These are the attempts with the most fired detectors, so the top point of each
   window may lose failures. Dropping $2\times10^{-3}$ from the o7c33 fit gives $3.65\,[3.19,4.15]$, consistent with
   3.85.
8. Small counts. o7c33 at $u=2$ has 5 failures in the window. Its interval $[2.27,4.06]$ covers at 73%, and 14% of
   replica data sets would give "no fit".

Verdict: 2a holds, 2b fails, 2c holds for o7c33 and fails for o5c33.

## 3. Yield fits

We refitted $C$ in $-\ln Y_{\max}=Bp+Cp^2$ with $B$ fixed at the census value over $5\times10^{-4}\le p\le2\times10^{-3}$,
with $\sigma(-\ln Y)=\sqrt{(1-Y)/(NY)}$. We reproduce the snapshot exactly. The per-$p$ values
$C_i=(-\ln Y_i-Bp_i)/p_i^2$ show why the fit is poor where it is poor.

| point | ours | review, stat and scaled error | $\chi^2$ / ndf, $p$ | $C_i$ at $5\times10^{-4}$, $10^{-3}$, $2\times10^{-3}$ | $C$ with a cubic term, $B$ fixed | $D$ |
|---|---|---|---|---|---|---|
| o7c33 SD6 | $9412\pm454$ | $9412\pm206\pm454$ | 9.7 / 2, 0.008 | $11.9\text{k}\pm0.9\text{k}$, $10.0\text{k}\pm0.5\text{k}$, $9.15\text{k}\pm0.23\text{k}$ | $11.75\text{k}\pm0.83\text{k}$ | $(-1.3\pm0.45)\times10^6$ |
| o9c33 SD6 | $15594\pm2050$ | $15594\pm484\pm2050$ | 35.9 / 2, $1.6\times10^{-8}$ | $21.6\text{k}\pm3.1\text{k}$, $18.8\text{k}\pm0.8\text{k}$, $13.1\text{k}\pm0.6\text{k}$ | $24.4\text{k}\pm1.6\text{k}$ | $(-5.7\pm0.9)\times10^6$ |
| o7c33 SI1000 | $14174\pm501$ | $14174\pm501$ | 1.1 / 2, 0.58 | $12.9\text{k}\pm3.0\text{k}$, $15.2\text{k}\pm1.2\text{k}$, $14.0\text{k}\pm0.6\text{k}$ | $15.4\text{k}\pm2.1\text{k}$ | $(-0.7\pm1.1)\times10^6$ |
| o9c33 SI1000 | $18798\pm1439$ | $18798\pm580\pm1439$ | 12.3 / 2, 0.002 | $24.4\text{k}\pm3.2\text{k}$, $22.2\text{k}\pm1.3\text{k}$, $17.7\text{k}\pm0.7\text{k}$ | $26.7\text{k}\pm2.3\text{k}$ | $(-4.5\pm1.3)\times10^6$ |

What we conclude, as follows:

1. The binomial errors are right. Section 1 shows that the kept counts scatter between chunks as binomial counts, and the census
   $B$ agrees with the data. With $B$, $C$ and $D$ free over $2\times10^{-4}$ to $2\times10^{-3}$ we get
   $B=891.0\pm1.5$ for o7c33 SD6 against 891.0, and $1017.2\pm2.7$ for o9c33 SD6 against 1020.6.
2. Where $\chi^2$ is large, the misfit is a trend, not noise. $C_i$ falls with $p$ in o7c33 SD6 and in both o9c33
   rows, as a negative $p^3$ term makes it. Scaling the error by $\sqrt{\chi^2/{\rm ndf}}$ treats that trend as scatter.
   With ndf $=2$ the scale factor is itself very uncertain. The fitted $C$ is then a window average that the
   $2\times10^{-3}$ point dominates, not the $p^2$ coefficient.
3. With a cubic term the $p^2$ coefficients are $11.8\text{k}\pm0.8\text{k}$ for o7c33 SD6 and $24.4\text{k}\pm1.6\text{k}$
   for o9c33 SD6. These sit within about $2\sigma$ of the two-fault values 13.6k and 21.2k of section 3.3, so they agree
   with the report's own explanation that the next term is negative. With one dof left they still depend on the window,
   so we would quote them as such or show $C_i$ per $p$.
4. $C$ is very sensitive to $B$, $\partial C/\partial B\approx-650$. A 0.1% error in $B$ moves $C$ by about 580, more than
   the quoted statistical error. The census $B$ is exact, so this is fine here, but it should be said next to the table.
5. o7c53 SI1000 shows the same trend, $\chi^2=6.2$ on 2, $p=0.045$.

Verdict: 3a holds with a correction, 3b fails, 3c holds.

## 4. Catalyst readout test

The test in `report_tables.py` compares failures at $u\ge2$, expected count $\sum_p k_a\,n_b/n_a$ with $a$ = o5c33 and
$b$ = o5c33_ce, and reports $\Pr[k_b=0]=e^{-19.7}=2.8\times10^{-9}$. We reproduce 19.7 and $2.8\times10^{-9}$. The test
has two problems.

1. It treats the o5c33 rate as exact. With 31 failures that rate has an 18% error. The right test conditions on the
   total failures at each $p$. Under equal rates per kept attempt, $k_b\sim{\rm Bin}\bigl(k_a+k_b,\,n_b/(n_a+n_b)\bigr)$
   at each $p$, so $\Pr[k_b=0]=\prod_p\bigl(n_a/(n_a+n_b)\bigr)^{k_a}=2.9\times10^{-7}$, a hundred times weaker.
2. The same $u$ is a stricter cut for o5c33_ce. Its scores sit lower. Its highest score is 102.7 against 104.9 dB at
   $5\times10^{-4}$, 87.7 against 92.4 at $10^{-3}$ and 72.6 against 77.4 at $2\times10^{-3}$, so $u\ge2$ keeps a
   smaller share of its kept attempts. Most o5c33 failures at $u\ge2$ sit just above the edge. At $10^{-3}$, 8 of 13 lie
   between 60.0 and 72 dB, so a shift of a few dB alone would remove failures from o5c33_ce. The table shows the shares
   and the cut on o5c33_ce that keeps the same share as o5c33.

| $p$ | o5c33 kept at $u\ge2$, share of kept | o5c33 $k$, $F=1/2$ | o5c33_ce kept at $u\ge2$, share | ce cut at matched share | ce kept, $k$ there |
|---|---|---|---|---|---|
| $2\times10^{-4}$ | 835,464, 0.949 | 1, 1 | 789,178, 0.907 | 71.0 dB | 825,324, 0 |
| $5\times10^{-4}$ | 5,535,797, 0.753 | 8, 7 | 1,928,204, 0.682 | 62.9 dB | 2,132,216, 0 |
| $10^{-3}$ | 1,137,278, 0.422 | 13, 11 | 877,529, 0.352 | 57.4 dB | 1,054,614, 0 |
| $2\times10^{-3}$ | 224,656, 0.133 | 9, 8 | 148,457, 0.100 | 49.6 dB | 197,122, 3, none with $F=1/2$ |

The pooling over $p$ is fine as long as the expectation and the test are built per $p$, which both versions do.

Better tests and their results:

| test | expected in o5c33_ce | observed | probability |
|---|---|---|---|
| ours, Poisson with the o5c33 rate as exact, $u\ge2$ | 19.7 | 0 | $2.8\times10^{-9}$ |
| conditional exact, stratified by $p$, per kept attempt, $u\ge2$ | 19.7 | 0 | $2.9\times10^{-7}$ |
| same, per attempt | 25.8 | 0 | $1.0\times10^{-8}$ |
| conditional exact at matched kept share, all failures | 24.0 | 3 | $1.2\times10^{-5}$ |
| conditional exact at matched kept share, $F=1/2$ only | 20.9 | 0 | $2.4\times10^{-7}$ |
| $F=1/2$ only, $u\ge1.5$ | 46.7 | 0 | $8\times10^{-16}$ |
| $F=1/2$ only, no cut | 1253 | 348 | ratio 0.28 |

The 90% upper limit on the ratio of failure rates per kept attempt at $u\ge2$ is 0.12. We recommend the matched-share
test, because it compares the two designs at the same yield cost of the cut, and the $F=1/2$ version, because the claim
is about the N1 class. The conclusion stands.

Verdict: holds with a correction. Replace "31 failures against 0 where 19.7 were expected (Poisson probability
$3\times10^{-9}$)" by "at equal kept share, 31 failures, 27 with $F=1/2$, against 3, none with $F=1/2$, where 24.0 and
20.9 were expected, conditional probabilities $1.2\times10^{-5}$ and $2.4\times10^{-7}$".

## 5. The floor comparison

`exact/EXACT.md` defines $A$ as the sum over failing fault sets $S$ of $\prod_{f\in S}r_f$ times the engine's
probability of acceptance and failure, with every other location silent. That is the leading coefficient of the
per-attempt probability. An attempt that carries $S$ is still kept only if no rejecting fault fires elsewhere, which
happens with probability $e^{-Bp}$ to first order. So
$$\Pr[\text{kept, fails through }S]\approx A\,p^3e^{-Bp},\qquad
\Pr[\text{fails}\mid\text{kept}]\approx\frac{A\,p^3e^{-Bp}}{Y_{\max}}=A\,p^3e^{Cp^2}\approx A\,p^3 .$$
The report's $n(u)\,A\,p^3/Y_{\max}$ counts the survival factor twice. The excess is $1/Y_{\max}$, which is 1.6, 2.5, 6.2
and 15.5 at $5\times10^{-4}$, $10^{-3}$, $2\times10^{-3}$ and $3\times10^{-3}$.

Next, the cut. A score-blind class leaves the outer syndrome alone, so its score is set by the same background faults as
any kept attempt, and it passes the cut at the same rate $n(u)/n(0)$. The background moves most kept attempts off the cap
at high $p$. For o7c33 the share of kept attempts within 0.5 dB of the highest score is 65%, 23%, 0.7% and 0% at the four
$p$, and the share that passes $u\ge2$ is 0.92, 0.74, 0.31 and 0.08. So the expected count is
$n(u)\,A\,p^3e^{Cp^2}$. If score-blind attempts always passed the cut, the count would be $N A p^3e^{-Bp}$, an upper
bound that the cap shares rule out.

| $p$ | kept at $u\ge2$ | $Y_{\max}$ | report formula | review | upper bound, always passes | observed, score and $F$ |
|---|---|---|---|---|---|---|
| $5\times10^{-4}$ | 5,921,277 | 0.6386 | 0.124 | 0.079 | 0.087 | 1, 94.4 dB, $F=1/4$ |
| $10^{-3}$ | 1,531,229 | 0.4061 | 0.403 | 0.165 | 0.224 | 1, 73.1 dB, $F=0$ |
| $2\times10^{-3}$ | 306,571 | 0.1623 | 1.617 | 0.272 | 0.879 | 3, 54.1, 58.6, 57.6 dB, $F=0,1/4,0$ |
| $3\times10^{-3}$ | 13,172 | 0.0643 | 0.591 | 0.041 | 0.519 | 1, 75.0 dB, $F=1/4$ |
| total | | | 2.74, $\Pr[\ge6]=0.060$ | 0.56, $\Pr[\ge6]=2.7\times10^{-5}$ | 1.71, $\Pr[\ge6]=0.008$ | 6 |

What we conclude, as follows:

1. With $A_3=107$ the data at $u\ge2$ have about ten times the failures the three enumerated families give. The
   coefficient the data need is $A_3\approx1150$ per $p^3$, 90% range 500 to 2270.
2. None of the six failures sits at the cap. Their scores are 2.0 to 3.0 fault units against a cap of 3.2, and three
   have $F=0$. So they are not the score-blind floor. They come from classes that leave a partial outer trace, or from
   fault sets outside the enumerated families. Counting the three families at all scores, $A=181.5+86.9+1.3=270$, gives
   at most 1.41, and $\Pr[\ge6]=0.003$.
3. The same factor sits in `EXACT.md`. Per kept attempt at $10^{-3}$ the pair rate is $236\,p^2=2.4\times10^{-4}$, not
   $5.8\times10^{-4}$, and the floor is $1.1\times10^{-7}$, not $2.6\times10^{-7}$. The summary formula
   $P(u)\approx\frac1Y\sum_cA_cp^{t_c}$ needs the same fix if $A_c$ are the enumeration coefficients. Per kept attempt
   the failure rate is $\sum_cA_c\,p^{t_c}\rho_c(u)$, with $\rho_c(u)$ the pass rate of class-$c$ attempts at the cut
   divided by that of all kept attempts, close to 1 for a score-blind class.

Verdict: fails. Section 5 item 3 should say that the enumerated floor predicts 0.56 failures at $u\ge2$ over the four
$p$, that we see 6, none at the cap, and that the $u\ge2$ failures of o7c33 therefore come mostly from classes the
enumeration did not cover. The lower bound $A_3\ge107$ itself is untouched.

## 6. Other statements

1. Section 6.1 says the overflow costs the $9\times9$ point 3% of its kept attempts at $10^{-3}$. The snapshot gives
   5.7%, and 71% at $2\times10^{-3}$. It also costs o7c33 5.2% at $2\times10^{-3}$, inside its fit window, and 33% at
   $3\times10^{-3}$, which enters section 5 item 3. `NOTES.md` gives 3%, 54% and 3% for these three cells and should be
   updated.
2. Summary item 1, "$P$ at $10^{-3}$ falls 4 times". $7.82\times10^{-5}$ against $1.98\times10^{-5}$ at $u=1$, a factor
   3.95. Holds.
3. Summary item 2, "no gain" from $7\times7$ to $9\times9$. $P$ at $10^{-3}$, $u=1$ is $1.90\times10^{-5}$ against
   $1.98\times10^{-5}$. Holds. That a weight-2 class takes over is consistent with $t=2.69\,[1.99,3.56]$ but the data
   do not single it out, since $p^2+p^3$ and $p^3+p^4$ fit equally.
4. Section 4.2 item 3, "1.5 to 3 times the $P$ of o7c33". We get 3.0 for o7c35, 1.9 for o7c53 and 2.0 for o7c53_g5,
   each from 7 to 14 failures. Holds.
5. Section 3.3, $Y_{\max}$ within 0.1% of $e^{-Bp}$ at $2\times10^{-4}$. The largest deviation is
   $+0.088\pm0.064\%$ for o7c53_g5. Holds.
6. Section 3.3, cultivation $-\ln Y_{\max}/p$ within 2% from $10^{-4}$ to $3\times10^{-3}$. We get 621 to 614 for
   $d_1=3$ and 2969 to 2942 for $d_1=5$, 1.1% and 0.9%. Holds. The summary quotes $B$ 610 and 2960 from the fit over
   every $p$ up to $10^{-2}$, where $-\ln Y/p$ drops to 593 and 2912. Use 620 and 2965 in both places.
7. Section 4.1 item 2.1 says the N1 score "stays at its cap". That is true of the fault set alone. In the data the
   background moves the score, so at $p\ge10^{-3}$ score-blind attempts are cut like any other, see section 5.
8. Section 1 item 3 says every point was simulated from $10^{-4}$ to $10^{-2}$. The three 15-qutrit points have no
   decoded $10^{-2}$ cell, see section 1, and o5c33_ce SD6 covers only $2\times10^{-4}$ to $2\times10^{-3}$.
9. $\Delta B$ values 256, 130, 660 to 810 and 57 follow from the census table. Hold.

## Files

Everything is in `studies/LADDER/review_fits/` on the cluster. The laptop mirror holds this file, the code and the logs.

| file | contents |
|---|---|
| `code/rebuild.py` | chunk inventory and rebuild of 25 cells from npz and engine files older than the snapshot |
| `code/refit.py` | exponent fits, bootstrap, two-term models, yield fits, readout tests, floor check, other statements |
| `code/extra.py` | data checks per cell, $F=1/2$ test at matched share, Poisson tails |
| `res/rebuild.json`, `res/rebuild.log` | rebuilt cells with per-cell score histograms and every failure's $g,g_X,g_Z,F$ |
| `res/refit.json`, `res/refit.log`, `res/extra.log` | all numbers above |

We ran the three scripts in this order on hertz with the venv, from `studies/LADDER`, one to two CPU minutes each.

```
python3 review_fits/code/rebuild.py
python3 review_fits/code/refit.py
python3 review_fits/code/extra.py
```
