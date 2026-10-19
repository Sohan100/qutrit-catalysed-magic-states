REPORT.md was refused, so this is the full report. Notes, code and data are in /tmp/claude-0/decstudy/R9V_verify.

We re-derived every row with our own code from chunk summaries, raw cloud chunk outputs and raw exact-T cultivation samples. Every number reproduces. Two accounting choices differ between the sides and change the verdict.

**Verdict per claim**

1. SD6 ours, s8f, survives with a change. The numbers are exact: 0.4499 / 0.4044 / 0.3277 with 39, 11 and 3 failures. But the yields leave catalyst-preparation aborts out of the attempt count. Counted per attempt, as cultivation counts, they are 0.400 / 0.360 / 0.292.
2. SD6 cultivation survives. The $d_1=3$ miss at $3\times10^{-6}$ is marginal, lowest $P=3.2\times10^{-6}$ at $Y=0.300$, and its miss at $10^{-6}$ is firm at 90%. $d_1=5$ gives 0.050 / 0.050 / 0.045.
3. SI1000 ours, s7f, fails as stated. The numbers are exact under our noise, 0.4490 / 0.3958 / 0.3187. But our PIRs charge the $2p$ resonator idle only inside the module that measures, while GSJ's SI1000 charges every idle qubit. Under GSJ's rule, counted per attempt, s7f's own cuts keep 0.30 at $10^{-5}$ and 0.25 at $3\times10^{-6}$, against cultivation's 0.411 and 0.292. Even under our rule we keep 0.364 per attempt at $10^{-5}$.
4. SI1000 cultivation survives: 0.411 / 0.292 / none, and $d_1=5$ 0.033 / 0.032 / 0.031.
5. Qudits survive with caveats. The PIRs allocate 103 qubits and 25 qutrits, the growth peaks at 241, and cultivation peaks at 14 or 38 live qubits before escape and 453 or 461 after. Nobody has laid out the 241 with qutrits and copies on patch sites, and matching our $d=11$ output to GSJ's $d=15$ grafted code rests on GSJ Fig. 16.
6. The tie finding survives. In the raw samples 41.6% of accepted attempts under uniform noise and 40.0% under SI1000 share the maximal gap, holding 11 and 7 failures.

**Restart accounting.** The restart charges 206 qudit-rounds per wait, where the W2 circuits cost 190 and 194. V/out is 3902 with the restart and 3890 without. It saves no volume and no time, since the outer code idles two rounds instead of being prepared again. It only lifts our yields, by 1.124 under SD6 and 1.233 under SI1000. Cultivation's injection stage stops 17.8% of $d_1=3$ attempts under uniform noise and 14.7% under SI1000, for under 1% of an attempt's volume. Folded the same way, $d_1=3$ keeps 0.481 and 0.483 at $10^{-5}$, above our 0.450 and 0.449.

**SI1000 rule.** On s7f the missing terms add 0.28, or 20%, to the summed catalyst fault rate per attempt, and 0.32 on the qubits. We rebuilt s7f under the global rule with R8S's builder and ran 600k attempts end to end with decoders built from the twin's PIR. At s7f's own cuts the twin keeps 0.82, 0.78 and 0.76 of the yield. At the $10^{-5}$ cut it fails 2.4 times as often, 5 in 178k kept against 19 in 1.6M, not significant.

**Statistics.** No claimed point of ours is below its target at 90%. Upper limits are $1.5\times10^{-5}$, $5.6\times10^{-6}$, $2.8\times10^{-6}$ for s8f and $1.6\times10^{-5}$, $6.6\times10^{-6}$, $3.4\times10^{-6}$ for s7f.

**Clean.** The 26 cloud chunks rebuilt from raw npz match their summaries bin by bin. The 37 laptop chunks ran hash-identical PIRs with held-out seeds chosen after the designs. Our bins never split ties. SD6 matches GSJ's uniform model, since its extra post-measurement depolarization never acts in our circuits. No qutrit channel is weaker than its qubit counterpart. Neither path uses a Clifford stand-in. $P$ means the same on both sides, and volumes share one unit.

**What holds.** Under SD6, per attempt, we tie at $10^{-5}$, 0.400 against 0.395, win at $3\times10^{-6}$ and $10^{-6}$, and need 2.6 times less volume. At matched yield 0.25 to 0.35 our $P$ is 2 to 16 times lower. Under SI1000 only the $10^{-6}$ point, about 0.20 with $P$ unconfirmed, and a 1.7 to 2 times volume lead remain. Against $d_1=5$ we lead on yield and volume under both models.

**Not modelled.** In our favour, CC runs natively at rate $p$ and qutrits carry qubit error rates. Against us, outside the stated goal, a $|\omega^2\rangle$ state applies its gate half the time, so a gate costs two states.