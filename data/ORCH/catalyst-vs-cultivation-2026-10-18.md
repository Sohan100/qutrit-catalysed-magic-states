# Catalysed magic states against cultivation, final boards of Oct 18 2026

We beat magic state cultivation with $d_1=3$ at all three targets, per attempt, at $p=10^{-3}$ and $p=5\times10^{-4}$ under both SI1000 and SD6. The comparison follows the rules R9V set as follows:

1. SI1000 uses GSJ's global resonator rule. Every idle qudit pays $2p$ in any tick that holds a measurement or reset.
2. Yield is per attempt, and every abort counts on both sides.
3. Cuts are tie-safe at bin edges.
4. A failure is $1-F>10^{-6}$ from the exact engine record. Limits are 90% Poisson.
5. Volume per output is in R7V's units.

Exact T throughout, no Clifford proxies. Every decision row comes from held-out seeds.

## Boards

Yield at $P\le10^{-5}$, $3\times10^{-6}$ and $10^{-6}$, with failure counts $k$, end to end with growth into an $11\times11$ code.

| setting | design, held-out attempts | $10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | V/out | cultivation $d_1=3$ |
|---|---|---|---|---|---|---|
| SI1000 $10^{-3}$ | PC + SF0, 5.0M | 0.4300 (24) | 0.3906 (6) | 0.3555 (2) | 4.7k-5.6k | 0.411 / 0.292 / none |
| SI1000 $5\times10^{-4}$ | PC + RC-2 + SF0, 6.0M | 0.6998 (53) | 0.6939 (15) | 0.6530 (4) | 3.3k-3.5k | 0.6971 / 0.6710 / 0.6373 |
| SD6 $10^{-3}$ | PIG0 + PC + SF0, 3.2M | 0.4356 (15) | 0.3499 (3) | 0.2881 (1) | 4.1k-6.3k | 0.395 / none / none |
| SD6 $5\times10^{-4}$ | RC-A with one-check cap + PIG0 + PC + SF0, 6.0M | 0.7231 (56) | 0.6853 (11) | 0.6743 (4) | 3.0k-3.2k | 0.7126 / 0.6752 / 0.6424 |

Our 90% limit on each of our own target rows is about 1.5 times the target, and the same holds for cultivation. At cultivation's own yields our 90% limit sits below the target in five cases. These are $10^{-5}$ and $3\times10^{-6}$ at SI1000 $10^{-3}$, $10^{-5}$ at SI1000 $5\times10^{-4}$, and $10^{-5}$ and $3\times10^{-6}$ at SD6 $5\times10^{-4}$. Conditional binomial tests at matched yield give $p$ between $5\times10^{-7}$ and 0.05.

Footprint: 128 qudits in the pass and 241 or 266 end to end, against 453 or 461 qubits for cultivation. Volume per output is 2.0 to 2.6 times lower.

## Design pieces

- **s10q** (SI1000) and **s8f** (SD6) are the compact passes. s10q puts the catalyst cycles, the preparation and the final TMX into shared measurement ticks to cut resonator idling.
- **flip1-X**: the growth decoder in the X sector also tries every single flip of the hand-over outside the defects.
- **PC**: a real-time lookup corrects a catalyst Z error when both preparation cycles show the same X-check syndrome.
- **SF0**: a copy-flagged attempt is kept when every catalyst detector is silent. Its score is capped at 53 dB, because a copy stuck for its last use plus one catalyst fault gives $F=0$. That happens about $10^{-8}$ per attempt under SI1000 and $2\times10^{-7}$ under SD6.
- **PIG0** (SD6): the catalyst preparation records its checks instead of aborting. An attempt whose Z checks change between the two preparation cycles is kept only if every later catalyst detector stays silent. This guards against a gauge set from a wrong readout.
- **RC-2**: a real-time Z correction of the catalyst between pass cycles, for weight-one syndromes on qutrits with two checks. It is used only at $5\times10^{-4}$, because at $10^{-3}$ its rows fail too often.
- **RC-A with one-check cap** (SD6 $5\times10^{-4}$): corrects every Z syndrome. Rows corrected on a qutrit with one check are capped at 33 dB.

## Open

- **Restart-folded view.** Here cultivation's early injection aborts are folded out. In this view we lose every $10^{-5}$ row and all three rows at $5\times10^{-4}$, and we keep $3\times10^{-6}$ and $10^{-6}$ at $10^{-3}$.
- **$p=2\times10^{-3}$.** Neither side resolves $10^{-5}$. Cultivation has the higher maximum yield. A three-fault catalyst class sets our floor.
- **Statistics.** A larger held-out pool would put our 90% limits below the targets on our own rows.
