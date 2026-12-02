# R11C_catcorr: s8f with real-time catalyst correction (Oct 25-26, 2026)

Question: would correcting the qutrit catalyst, instead of only detecting its errors, raise s8f's yield at SD6
p = 1e-3? Answer: no. Correction keeps far more attempts through the catalyst side (0.69 against 0.41), but at every
fidelity target the yield falls, from 0.39 to 0.12 at P <= 1e-5 and from 0.33 to 0.05 at 1e-6. s8L, which corrects
after every layer as in Lemma 1 of arXiv 2411.09697, does worse still: Y = 0.0012 at every target (last section).

Related, more refined work: R12R_rtcorr in the cluster's handoff tree (`~/LBL/handoff/qcat/studies/R12R_rtcorr`) ruled
out X-type catalyst correction and uses Z-type correction (RC-A, 33 dB one-check cap) only at 5e-4. This study
reaches the same conclusion with the simplest correction design.

## Design s8c

- s8f's knobs from `R8S_sd6/pir/s8f_SD6_0.001.protocol.json` with `cat_mode='correct'` and `cat_confirm='repeat_pm'`.
  `code/mk11c.py` rebuilds s8f itself line for line (checked).
- Real-time lookup correction after every catalyst cycle, both sectors, plus a correction tick (90 ticks against 89,
  same 128 qudits).
- `code/catalyst11c.py` (private copy of `gadgets/catalyst.py`) allows correction with two ancilla sets and adds
  `repeat_pm`: correct when the cycle syndrome repeats up to sign. The gadget's own rule (exact repeat) is unsafe here:
  a CC layer conjugates a catalyst error, so its syndrome flips sign whenever the layers since the last cycle have odd
  control parity; half the time the error is never confirmed and lives through every later layer. With that rule
  (`pir/s8cn`), 2,115 of 51,396 single faults end accepted at F = 1/2. With `repeat_pm` none do.
- Checks: engine zero mode clean (3,000 shots, s8c and with the column lookup tables); single faults decoded with
  the transient model leave no logical failure at gap >= 30 dB.

## Acceptance rule and decoding (`code/t60c.py`)

t60t with: no two-strikes rule; the final TMX string corrected with the catalyst lookup table, kept iff lambda = 1 and
no post-selected detector fired (same engine aborts as s8f); Z sector with the mirror's catalyst-leak channel
(`cat_z='auto'`). Score est = 0.75 pwX + pwZ, tie-safe cuts, per attempt with every abort counted.

## Results, SD6 p = 1e-3, pass arm (ideal final round)

s8c: 40 chunks, seeds 111001-111040, 8.0M attempts (cluster, commit 63e94d7). s8f: R8S's 21 held-out laptop chunks,
4.2M attempts. Yield (failures, P90, qudit-rounds per output):

| arm | Ymax | P <= 1e-5 | P <= 3e-6 | P <= 1e-6 |
|---|---|---|---|---|
| s8c, corrected lambda + transients | 0.6927 | 0.1198 (16, 2.3e-5, 8.6k) | 0.0508 (1, 9.6e-6, 20.3k) | 0.0504 (0, 5.7e-6, 20.4k) |
| s8c, without transients | 0.6927 | 0 | 0 | 0 |
| s8f, two-strikes rule | 0.4056 | 0.3933 (19, 1.6e-5, 2.4k) | 0.3820 (5, 5.8e-6, 2.4k) | 0.3301 (1, 2.8e-6, 2.8k) |
| s8f, with posterior rescue | 0.4354 | 0.4087 (20, 1.6e-5, 2.5k) | 0.3979 (6, 6.3e-6, 2.6k) | 0.3384 (1, 2.7e-6, 3.0k) |

Table: `out/cmp_s8c_vs_s8f_0.001.json` (`code/cmp11c.py`).

## Why it loses (`code/fails11c.py`)

Of the 5.54M attempts the catalyst side keeps, 27,127 end in a logical X error, 232,031 in a logical Z error and
116,327 in leak damage (109,383 at F = 1/2, a revealed column parity). The decoders rank the logical Z errors low,
but not the other two:
- Logical X errors from catalyst miscorrection (two catalyst faults make the lookup complete an X logical, invisible
  to the final check) are the first failures in the ranking, from Y = 0.050. They set the 3e-6 and 1e-6 rows.
- Leak failures appear from Y = 0.059. The outer decoders cannot see them: F = 1/2 is a dephasing of the output, not
  a Pauli error, so a confident outer syndrome says nothing about it.
- Without the transient model the most confident 1,000+ shots share one score and already contain leak and logical
  failures, so no tie-safe cut reaches 1e-4.

A correction design that could win needs what R12R built: Z-type correction only, and a score that reads the
catalyst's correction history (posterior of a full-column outcome) rather than the outer gaps alone.

## s8L: correction after every layer (run Oct 27, scored Nov 16)

Design (commit 0e8f43b): the schedule of Lemma 1 in arXiv 2411.09697. A catalyst cycle follows each of the 14 CC
layers, the lookup correction is confirmed up to sign (`repeat_pm`), and a correction tick follows, so the circuit has
154 ticks against s8f's 89. s8Ln corrects from each single cycle. It fails the single-fault test (452 logical X
failures above 60 dB), so it was never run.

Run: 20 chunks of 200,000 attempts, seeds 111101-111120, 4.0M attempts on glaser and hertz on Oct 27, with the same
t60c decoding and q = 9e-5 as s8c. The outputs came back on Nov 16. The bridge's `pull` timed out on its whole-tree
`find`, so only `out/s8L_0.001` and the 20 job results were fetched. Table:
`out/cmp_s8c_s8L_vs_s8f_0.001.json` (`code/cmp11c.py`).

| arm | Ymax | P <= 1e-4 | P <= 1e-5 | P <= 1e-6 | qudit-rounds per attempt |
|---|---|---|---|---|---|
| s8L, corrected lambda + transients | 0.6343 | 0.0012 (0, 5.0e-4) | 0.0012 (0, 5.0e-4) | 0.0012 (0, 5.0e-4) | 1,584 |
| s8c, corrected lambda + transients | 0.6927 | 0.3322 (386, 1.6e-4) | 0.1198 (16, 2.3e-5) | 0.0504 (0, 5.7e-6) | 1,030 |
| s8f, two-strikes rule | 0.4056 | 0.4021 (184, 1.2e-4) | 0.3933 (19, 1.6e-5) | 0.3301 (1, 2.8e-6) | 929 |

Cells give Y (failures, P90). s8L's best 4,604 shots hold no failure, and the next one in the ranking is a logical X
error, which ends every cut there. 4,604 clean shots certify only P90 = 5.0e-4.

Failure breakdown of the shots the catalyst side keeps (`code/fails11c.py`):

| | s8c | s8L |
|---|---|---|
| kept by the catalyst side | 5.54M of 8.0M (0.693) | 2.54M of 4.0M (0.634) |
| logical X (F = 1/4), share of kept | 27,127 (0.49%) | 33,982 (1.34%) |
| logical Z (F = 0) | 232,031 (4.2%) | 78,654 (3.1%) |
| leak damage | 116,327 (2.1%) | 5,331 (0.21%) |
| of which F = 1/2 | 109,383 (1.97%) | 1,946 (0.08%) |
| first logical X failure at kept-rank yield | 0.050 | 0.0012 |

Correcting after every layer does what Lemma 1 is for. The revealed-parity damage (F = 1/2) falls about 25 times per
kept shot. The cost is that 14 corrections over 65 extra ticks give the lookup many more chances to complete a catalyst
X logical from two faults. Logical X errors rise 2.7 times per kept shot. The outer syndrome stays clean on these
shots, so the decoders put them at the top of the ranking, and the first one sits at Y = 0.0012.

So X-sector catalyst correction loses to s8f at SD6 1e-3 at both cadences we tried. The way forward is still R12R's:
Z-type correction only, and a score that reads the catalyst's correction history. s8L closes this study.
