# LADDER working notes (Oct 24 2026)

Goal: a parameterised family of our qutrit-catalysed pass with a rule that predicts how each code knob moves the
output infidelity $P$ and the yield $Y$, checked by exact fault enumeration and by simulation for
$10^{-4}\le p\le10^{-2}$. Cluster root: `BASE=@QCAT_ROOT@`. Everything we write lives in
`$BASE/data/LADDER` (laptop mirror `handoff/qcat/data/LADDER`).

## Design points (the plain pass)

Every point is the final pass design (knobs of `R12R pir/s8fP2IRA` for SD6, `R11Y pir/s10qP2` for SI1000) with
only `outer` and `catalyst` (and for `_g5` the control groups) changed, plus `rt_outer.py`. No PC, PI, RC, PIG0,
SF0, C stage or growth. Built by `code/build_ladder.py` (called by `code/batch.py`). Circuits:
`pir/<name>/<name>_<noise>_<p>.pir`.

| name | outer | catalyst | $d_X^{\rm cat}$, $d_Z^{\rm cat}$ | control | groups | $g_X$ |
|---|---|---|---|---|---|---|
| o5c33 | surface 5x5, $w=5$ | qsurf 3x3, $n_2=9$ | 3, 3 | seq:3 | [[2,4,5],[3,6,8],[0,1,7]] | 2 |
| o7c33 | surface 7x7, $w=7$ | qsurf 3x3 | 3, 3 | seq:3 | same | 2 |
| o9c33 | surface 9x9, $w=9$ | qsurf 3x3 | 3, 3 | seq:3 | same | 2 |
| o7c35 | surface 7x7 | qsurf 3x5, $n_2=15$ | 3, 5 | seq:3 | [[0,2,3,10,11],[4,5,7,12,14],[1,6,8,9,13]] | 2 |
| o7c53 | surface 7x7 | qsurf 5x3, $n_2=15$ | 5, 3 | seq:3 | [[0,2,3,10,11],[4,5,7,12,14],[1,6,8,9,13]] | 3 |
| o7c53_g5 | surface 7x7 | qsurf 5x3 | 5, 3 | seq:5 | [[1,7,12],[4,10,14],[0,5,8],[2,9,13],[3,6,11]] | 2 |

$g_X$ = largest overlap of a control group with a minimum-weight $\hat X_L$ support (`code/groups.py`). Every valid
3-group partition of qsurf 3x3 has $g_X=2$ (exhaustive). The best 3-group partition of qsurf 5x3 has $g_X=3$
(exhaustive over 126,126 partitions). A random search over 5-group partitions found $g_X=2$.
qsurf geometry: data $(r,c)$ at $q=r\,d_X+c$, $\hat X_L$ = row 0 (weight $d_X$), $\hat Z_L$ = column 0 (weight
$d_Z$), see `root/home/claude/work/protosim/codes/README.md`.

All six pass the engine's `zero` mode (SD6 and SI1000 at $p=10^{-3}$).

## Pipeline per chunk (`code/lrun.sh`)

1. `data/R12R_rtcorr/engine/protosim_r12 <pir> direct shots seed abort=1`: any PS detector aborts. PS detectors are
   the catalyst preparation checks and the copy flags.
2. `root/tmp/claude-0/scratch/t60t.py`: `SoftAnalyzer(policy='tl2s', rejw='layers', xdec='lift2', lam_soft=q)`.
   An attempt is kept iff no PS fired, the catalyst pass detectors pass the time-like tolerant rule
   (`post/softcat.py CatalystSeries.accept_matrix2`: isolated measurement errors tolerated, data errors rejected),
   the final catalyst readout has zero X-check syndrome and $\lambda=1$. Kept attempts get gaps $g_X$, $g_Z$ (dB)
   of the outer decoding (Z sector with the catalyst transients) and the exact $F$.
3. `code/ana.py` pools chunks: score $g=\min(g_X,g_Z)$, cut $g\ge G$. Fault unit $u=G/(10\log_{10}(1/p))$.
   Gaps are capped near 90 to 100 dB, so $u\le3$ is the usable range.

$q$ (decoder prior) is $9\times10^{-5}\,(p/10^{-3})$ for SD6 and $1.4\times10^{-5}\,(p/10^{-3})$ for SI1000, the
sweep's $q_0$ rule. Seeds from 200001, ledger `seeds.txt`. Queue `queue.txt`, workers `python3 code/batch.py work N`
started with labrun.

## Hypothesis for the rule (to be verified)

Minimum-weight failure classes of the plain pass, with $t$ the number of faults:

1. Catalyst $\hat X_L^{\pm1}$ completed inside one catalyst check window and present after the last layer of gate 1
   and before the first layer of gate 2: invisible to every catalyst check and to $\lambda$, outer syndrome
   untouched, $F=1/4$. Score-blind floor. $t=d_X^{\rm cat}$. An $\hat X_L$ made between layers $r$ and $r+1$ of
   gate 1 instead acts on the outer code as $-\tfrac12 I-\tfrac{\sqrt3}{2}iZ_{1..r}$ (Z on the first $r$ column
   qubits), so it is corrected for $r<w/2$ and decoded to $\bar Z$ (F=0) with gap $|2r-w|$ units otherwise.
2. Stuck control: an X on a copy between its fan-out and its CC (1 fault), its flag kept silent (1 more fault,
   e.g. a second X on the copy before the unfan, or the flag readout), then $\hat C_B$ acts on group $B$. Its Pauli
   expansion contains every Pauli on $B$, so $d_X^{\rm cat}-g_X$ extra catalyst faults complete an $\hat X_L$
   component. $t=2+d_X^{\rm cat}-g_X$.
3. Outer code: $t=d_{\rm out}$ at the strict end, $t=\lceil (d_{\rm out}+u)/2\rceil$ at a cut of $u$ fault units.
4. Two catalyst $\hat Z_L$: $t=2d_Z^{\rm cat}$ (one $\hat Z_L$ is caught by $\lambda$).

So $t^*=\min(d_X^{\rm cat},\,2+d_X^{\rm cat}-g_X,\,d_{\rm out},\,2d_Z^{\rm cat})$ at strict cuts, which predicts 3
for o5c33, o7c33, o9c33, o7c35, 4 for o7c53 and 5 for o7c53_g5.

Yield: $Y\approx e^{-Bp}$ with $B=\sum_f (r_f/p)\,\mathbb 1[f\text{ alone is rejected}]$ over single faults $f$
(location and Pauli, rate $r_f$).

## Exact classes (Oct 25, exact/EXACT.md) and the revised rule

The hypothesis above missed classes. What the enumeration found, as follows:

1. Column-X pairs: $t=2$, score 0 to 2 dB (the X-sector decoding model has circuit distance 3 through its soft
   $\lambda$ edge, so the decoder ties). Any cut above 3 dB removes them. They are most of $A$ at cut 0.
2. N2 and catalyst transients: $t=2$, a catalyst error read once and masked or cancelled, score 10 to 50 dB (16 dB
   for $w=7$, 40 to 50 dB for $w=9$). No failing pair of o7c33 reaches 45 dB.
3. N1, the $F=1/2$ class: one X-type fault on a boundary catalyst qutrit just before gate 2, read at each of the $c$
   catalyst readouts of gate 2 with sign $(-1)^{\pi}$, $\pi$ the partial column parity, the last one measuring
   $\bar Z$. tl2s forgives one deviation per check, so $c-1$ masks suffice. $t_{\rm N1}=c$, score-blind in half the
   accepted cases. $c=\lceil w/\text{cat\_every}\rceil$, plus 1 with `cat_end`. Independent of $d_X$ and groups.
4. Class 1 ($\hat X_L$ between the gates, $t=d_X$), class 2 (stuck control, $t=2+d_X-g_X$, small $A$), two $\hat Z_L$
   ($t=2d_Z$): hold.

Floor exponent: $t_{\rm floor}=\min(d_X^{\rm cat},\,2+d_X^{\rm cat}-g_X,\,c,\,2d_Z^{\rm cat},\,d_{\rm out})$. That is 2
for o5c33 and 3 for every other point, so the 5x3 catalyst gains nothing until $c$ is raised. o7c33 SD6 floor
$A\ge107$ (class 1 92.4, N1 13.7, class 2 0.7). Test of the $c$ term: o5c33_ce (o5c33 with `cat_end='z'`, $c=3$),
predicted floor $t=3$. Independent verification running in `verify/`.

## Compute share (Oct 25, 05:40)

The BB decoder benchmark (`data/BB/decoders`, 3 processes on hertz, 2 on glaser) started about 01:13, after our
workers. We kept 3 ladder workers on hertz and 1 on glaser until 05:36, so both nodes ran at load 6 on 4 cores for
about four hours. At 05:36 we let every ladder worker finish its chunk and exit (`LADDER/STOP`, no chunk lost), restarted
one worker on hertz only, and dropped the last 39 o9c33 SD6 $5\times10^{-4}$ chunks (seeds retired in the ledger).

## Reviews (Oct 25)

`review_yield/REVIEW.md`: census $B$ confirmed by direct sampling at $10^{-5}$ to 0.34%. `review_fits/REVIEW.md`:
scoring reproduced exactly, constant $C$ rejected for o9c33 (cubic term needed), readout test must use matched kept
share, and the floor comparison divided by $Y$ once too often (per kept attempt the rate is $A p^t$). `verify/VERIFY.md`:
N1 confirmed, class 1 score-blind coefficient is $136\pm5$ (all scores about 750), so the o7c33 floor is about 150, no
failing pair above 21.8 dB in o7c33, column-X pairs reach 11 dB, pair reduction safe.

## Census (Oct 25, census/CENSUS.md)

Exact $B$ (SD6 / SI1000): o5c33 635.1 / 639.9, o7c33 891.0 / 872.0, o9c33 1020.6 / 998.5, o7c35 1551.6 / 1376.9,
o7c53 1552.7 / 1389.8, o7c53_g5 1698.3 / 1592.2. Outer data cost no yield. Catalyst data are about half of $B$.
$e^{-Bp}$ is good to 0.1% at $2\times10^{-4}$. Above that $-\ln Y=Bp+Cp^2$, with $C$ (two-fault, SD6) 3.4k, 13.6k,
21.2k, 17.7k, 17.5k, 15.7k, mostly column X pairs that make `rt_outer_x` misfire so $\lambda$ rejects. No accepted
single fault fails ($t\ge2$ everywhere). Independent review running in `review_yield/`.

## Decoder limit

LiftGap2 gives gap 0 to a sector with more than 18 fired detectors (`maxn=18`), so such an attempt is rejected at
every cut $u>0$ and its prediction at $u=0$ is arbitrary. Fraction of kept attempts with gap 0: o9c33 3% at
$10^{-3}$, 54% at $2\times10^{-3}$, o7c33 3% at $2\times10^{-3}$. $Y_{\max}$ and $P$ at $u>0$ are unaffected, the
yield at a cut is penalised. We report $P$ only for $u\ge0.5$.

## First data (100k attempts each, SD6)

$-\ln Y_{\max}/p$: o5c33 640, o7c33 900, o9c33 1040, o7c53 1560, o7c35 1565, the same at $5\times10^{-4}$ and
$10^{-3}$ to 1.5%. Decoding takes about 35 s per 100k attempts at $10^{-3}$ for the 7x7 points.
