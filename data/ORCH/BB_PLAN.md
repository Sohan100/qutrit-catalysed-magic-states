# A bivariate bicycle (BB) version of the catalyst protocol: plan

Oct 25 2026, second version. Sohan's direction, as follows:
1. The magic state is made inside a BB code and stays there. No move between surface and BB codes, since that is
   outside the protocol.
2. The goal is a high-fidelity magic state in the BB code that beats cultivation in a fair comparison.
3. We use the best decoder we can find for the BB code. This gets the most effort.
4. Growing the BB code into a larger one comes last, if at all.

Every simulation and comparison uses $10^{-4}\le p\le10^{-2}$ under SD6 and SI1000.

## 1. Where we start

Our protocol has two codes. The magic state lives in a qubit outer code, today the $7\times7$ rotated surface code. The
catalyst is a separate qutrit code, the $3\times3$ qutrit surface code $[[9,1,3]]_3$. Each of the $w=|\bar Z|$ column
qubits of the outer code controls one controlled-$\hat C$ layer onto the catalyst, and the catalyst's $\lambda$
readout decides acceptance. A BB version swaps the outer code for a qubit BB code and keeps a qutrit catalyst. We do not
need qutrit BB codes, which have no circuit-level results and no working decoder (2510.06495 gives code-capacity
numbers only).

We have tried a BB outer code once. Set 2 used logical qubit 1 of $[[42,6,6]]$ (`bb42m0`, weight-8 checks) with a
qutrit Steane or $5\times3$ qutrit surface catalyst. Its pass alone kept the fault distance but lost on yield
(`root/tmp/claude-0/scratch/c25/handoff/DESIGN.md`, "pass" rows), as follows:

| design, SD6 | pass yield at $10^{-4}$ | at $10^{-3}$ |
|---|---|---|
| set 2b ($[[42,6,6]]$, $5\times3$ catalyst) | 0.755 | 0.043 |
| set 3 (our final $7\times7$ surface design, growth included) | 0.94 | 0.48 |

Set 2 post-selected its outer-code detectors strictly, and a BB round fires a check in about 22% of shots at
$5\times10^{-4}$ under SI1000. The surface design wins because its decoder (LiftGap2 plus the soft arms) corrects
most faults instead of rejecting them, and its gap score sorts the kept states by confidence. LiftGap2 needs a
graph-like error model, which BB codes do not have. So the main work of a BB version is the decoder.

## 2. Goal and how we score it

The output is a $T$-type magic state in one logical qubit of a BB code. We score it exactly as the surface design:
exact $F$ from the engine, infidelity $P$ of the kept states, yield per attempt, qudit-rounds per output, cuts on a
per-shot confidence score (COMMON.md rules, no extrapolation).

The fair comparison is cultivation as published, with its own output in its own code, against ours in the BB code.
Both outputs are a logical $T$-type state at a stated infidelity, so we compare $P$, yield and qudit-rounds per output
at the same $p$. We also quote IBM's published numbers for getting a magic state into the gross code (factory plus
adapter, $10^{-5.5}$ at $p=10^{-3}$, 2506.03094) and in-situ injection ($1.6\times10^{-3}$, 2604.05126) as context.

## 3. Decoder, the critical path

We want the decoder with the lowest logical error on the BB pass's detector error model, plus a soft score per shot.
Candidates, as follows:

| decoder | what it is | source |
|---|---|---|
| BP+OSD (combination sweep, orders 0 to 20+) | standard for BB codes | ldpc 2.4.1, installed |
| BP+LSD | OSD-quality, faster, parallel | ldpc 2.4.1, installed |
| Relay-BP | IBM's decoder, beats BP+OSD on BB circuit noise | 2506.01779, needs install |
| Tesseract | Google's search-based decoder, near-optimal on small codes | needs install |
| Ambiguity clustering | fast, BP+OSD accuracy | 2406.14527, check availability |
| Maximum likelihood (ILP or exact coset search) | the reference for how far each decoder is from optimal | `post/ilpdec.py`, scipy `milp` |

Soft score per shot, the analogue of the complementary gap:
1. A logical gap: decode twice with the logical observable forced to each value and take the weight difference.
2. Cluster statistics as in 2510.05795, which cut the gross code's logical error 1000 times at a 1% abort rate.
3. Re-weighted re-decoding as in 2601.17757.

The catalyst's $\lambda$ enters as a virtual qubit with prior $q$, as `post/mirror.py` does today. The real-time
catalyst correction (PC) carries over. The real-time outer correction (rx) assumes each column qubit lies in two Z
checks, true for the surface code and false for BB codes (three), so it gets a new lookup table or is dropped.

Decision of Oct 25 (`data/BB/decoders/REPORT.md`, `LITERATURE.md`). We benchmarked nine decoders on the same shots of
our own BB memory circuits. What we take from it, as follows:
1. The hard decoder is GARI-NMS with 8 ensemble members, decoding the full detector error model jointly. It has 2.5 to 6
   times fewer failures than Relay-BP-5, the best split decoder, on $[[72,12,6]]$ at $10^{-3}$ to $3\times10^{-3}$ under
   both noise models, and on the gross code at $4\times10^{-3}$. At $5\times10^{-4}$ every decoder except BP+LSD fails
   on the same shots.
2. Joint Tesseract is more accurate still (14 failures against 42 for GARI-NMS-8 and 157 for Relay-BP-5 on the same
   60,000 shots at $2\times10^{-3}$) but costs about 0.9 s per shot. It is our accuracy reference.
3. The soft score is the forced logical gap computed with Tesseract. Rejecting 1% of shots removes 80 to 95% of the
   remaining failures. Free scores (iteration counts, solution weight) do much worse. The forced gap costs about 0.8 s
   per shot on $[[72,12,6]]$ and about 20 s on the gross code, so we need a cheaper pre-selection before it runs on
   $10^6$ shots.
4. The pass's error model will not split into X and Z parts, which favours the joint decoders.

## 4. Codes

| code | $d$ | min $\lvert\bar Z\rvert$ = branch bits $w$ | engine cost vs today ($2^w/2^7$) | role |
|---|---|---|---|---|
| $[[72,12,6]]$ | 6 | 6 | 0.5x | first build |
| $[[90,8,10]]$ | 10 | 10 | 8x | main candidate |
| $[[144,12,12]]$ | 12 | 12 | 32x | the gross code |

The weights assume a logical with $|\bar Z|=d$, which the baseline searches for. The engine handles $w\le16$. The
fault distance of the pass is $d_{\rm eff}=\min(d_X^{\rm cat},d_{\rm out})$, so a $d=10$ or 12 outer code needs a
larger catalyst than $3\times3$: the $5\times3$ qutrit surface code ($d_X^{\rm cat}=5$) or $[[19,1,6]]_3$, both built
for set 2, or a larger qutrit surface code built the same way.

## 5. Steps

1. **BB memory baseline** (running). $[[72,12,6]]$, $[[90,8,10]]$, $[[144,12,12]]$ under our SD6 and SI1000, the
   decoder comparison on the memory, the share of silent rounds, and the low-weight logicals. Check against
   2308.07915 at $10^{-3}$. Folder `data/BB/baseline`.
2. **Decoders on the set-2 pass** (running). Regenerate set-2b pass chunks, compare every available decoder and soft
   score against the strict rule and against maximum likelihood on subsets. Go or no-go: at $10^{-3}$ the best soft
   score must give at least 3x the strict yield at the same $P$, with no new failure in the single-fault test. Folder
   `data/BB/soft2`.
3. **Install Relay-BP and Tesseract** (needs Sohan's approval to download them) and add them to steps 1 and 2.
4. **Native pass on $[[72,12,6]]$** with the best decoder. Logical choice, schedule (`gadgets/bbsched`), catalyst
   groups, exhaustive single-fault test, then 1M attempts at $5\times10^{-4}$ and $10^{-3}$.
5. **Native pass on $[[90,8,10]]$ and $[[144,12,12]]$** with a larger catalyst, then the full grid for the better one.
6. **Comparison figures** (infidelity, yield, qudit-rounds against $p$) with cultivation.
7. **Growth** (last). Run the pass on a small BB code and grow it into a larger one, for example $[[72,12,6]]$ into
   $[[144,12,12]]$ through the covering map of 2511.13560. No published circuit for this exists.

## 6. What could stop us

1. BB rounds fire often. At $10^{-3}$ most gross-code rounds have a detection event, so everything depends on the
   decoder and the soft score.
2. Engine cost grows as $2^w$. At $w=12$ a chunk takes about 32 times as long as today.
3. Connectivity. BB codes need long-range couplers. Our noise models charge nothing for distance, as IBM's papers do,
   so we state it as an assumption.
4. Catalyst size. A larger catalyst adds qutrits and layers, so the yield gain from the outer code may be eaten by
   catalyst rejections.

## 7. Sources

* 2308.07915, BB codes and their memory threshold.
* 2409.18175, automorphism gates on BB codes.
* 2506.03094, Tour de gross. 2604.05126, in-situ injection.
* 2510.05795 and 2601.17757, post-selection on BB codes with soft scores.
* 2506.01779 (Relay-BP), 2406.18655 (BP+LSD), 2406.14527 (ambiguity clustering).
* 2511.13560, BB codes from covering graphs.
* 2510.06495, qutrit BB codes at code capacity.
* Ours: `root/tmp/claude-0/scratch/c25/handoff/DESIGN.md`, `root/home/claude/work/protosim/protosim_spec.md`,
  `data/R7D_design/REPORT.md`.
