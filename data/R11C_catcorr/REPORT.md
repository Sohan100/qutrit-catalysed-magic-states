# R11C_catcorr: s8f with real-time catalyst correction (Oct 25-26, 2026)

Question: would correcting the qutrit catalyst, instead of only detecting its errors, raise s8f's yield at SD6
p = 1e-3? Answer: no. Correction keeps far more attempts through the catalyst side (0.69 against 0.41), but at every
fidelity target the yield falls, from 0.39 to 0.12 at P <= 1e-5 and from 0.33 to 0.05 at 1e-6.

Related, more refined work: R12R_rtcorr in the cluster's handoff tree (`~/LBL/handoff/qcat/data/R12R_rtcorr`) ruled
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
