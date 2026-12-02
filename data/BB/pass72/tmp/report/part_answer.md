# Native catalyst pass on the [[72,12,6]] bivariate bicycle code

Step 4 of `data/ORCH/BB_PLAN.md`, Oct 26 and 27 2026. The magic state is made in logical qubit 0 of $[[72,12,6]]$ and
stays there. Nothing is handed to a surface code. Everything lives in `data/BB/pass72`.

## Answer

We built the pass, checked it noiselessly and against every single fault, decoded it jointly with GARI-NMS-8 and
scored it with the Tesseract forced gap behind a cheap first stage. It does not compete with the surface design or with
cultivation, as follows:

1. Yield. At $p=5\times10^{-4}$ the pass keeps 0.181 of the attempts under SD6 and 0.117 under SI1000 at its loosest
   cut, against 0.70 to 0.72 for the surface design and for cultivation at $P\le10^{-5}$. At $10^{-3}$ it keeps 0.033
   and 0.0125. The catalyst sets the yield: its 19 data qutrits live through the whole pass and nearly every catalyst
   fault rejects the attempt.
2. Infidelity. GARI-NMS-8 leaves $P=4.9\times10^{-4}$ and $3.6\times10^{-4}$ at $5\times10^{-4}$ and $4.2\times10^{-3}$
   and $2.4\times10^{-3}$ at $10^{-3}$. Every failure we found has a full forced gap of at most 20.6 dB, and cuts below
   21 dB remove all of them at both SI1000 points. Under SD6 the first stage leaves one near-tie failure unflagged at
   $5\times10^{-4}$ and two at $10^{-3}$, so no cut there reaches $P\le10^{-5}$ on these samples.
3. Volume. About $10^4$ qudit-rounds per attempt, three quarters of it in the Steane factories, so $5\times10^4$ to
   $10^6$ per output against $3\times10^3$ to $6\times10^3$ for the surface design and $7\times10^3$ to $1.3\times10^4$
   for cultivation.
4. Fault distance. It is 4, not the 6 the plan expected. Faults on a column qubit just before and just after its layer
   flip that layer's controls and leave nothing for the outer checks or for $\lambda$ when done in both gates. This
   class is in every pass of this family. A second class, catalyst errors cancelled in one parity class only, forced a
   catalyst check after every layer, which is what costs the yield.
