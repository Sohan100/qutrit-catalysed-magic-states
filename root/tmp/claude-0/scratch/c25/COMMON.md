# Common rules for every agent of the exact-simulation campaign (c25)

## What Sohan asked for
"Dont extrapolate anything, simulate everything exactly. And then show me the figures." His answers to the follow-up
questions fix the rules:

1. Every number comes from failures counted in direct simulation. Per protocol point we simulate N_total attempts.
   An attempt is accepted when it passes every check of the protocol and the decoder's acceptance rule (gap cut or
   estimate cut). For each accepted shot we know the exact output fidelity F after the decoder's correction, from an
   exact state simulation (not from a decoder posterior and not from a model). Then

       P(cut) = sum_{accepted shots} (1 - F) / N_acc(cut),   A(cut) = N_acc(cut) / N_total.

   A failure is a shot with 1 - F > 1e-6. Where a point has no failure we report the 90% one-sided Poisson upper
   limit 2.303 / N_acc instead of a value. No fitted curves, no scaling laws, no posterior sums, no floor models, no
   "model" terms of any kind, no importance weights.
2. The same rule applies to our sets and to cultivation.
3. Cultivation is simulated with real T gates (not the S proxy), d1 = 3 and d1 = 5, including its escape stage.
4. Sets 1 and 2 are reported without growth and with growth through a fault tolerant hand-off circuit into a 15x15
   rotated surface code. Set 3 is reported without growth and with the 9x7 (or 7x7) -> 15x15 growth simulated
   together with the pass, with no ideal round in between.
5. The 15-to-1 factories are dropped from the figures.

## Machine
Two CPU cores and 7 GB of RAM in total, shared by every agent and by the production queue. A production queue runs
at nice 19 in the background (scripts @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/runq.sh, runjob.sh, queues in c25/q/). Keep your own
test runs short (a few CPU minutes), run them with `nice -n 5`, use at most one process at a time, and never start a
run longer than 20 minutes without first writing its cost estimate into your report. Production-scale runs are
scheduled by the main session from the scripts you deliver. Watch memory: never hold more than about 1.5 GB.

## Where things are
* protosim, our exact hybrid qubit-qutrit simulator: @QCAT_ROOT@/root/home/claude/work/protosim (spec protosim_spec.md, engine
  engine/protosim, IR core/ir.py, protocols/build.py, protocols/escape.py, post-processing post/*.py). Production PIR
  files: runs/pir/<design>_<noise>_<p>.pir (+ .meta.json).
* Production shots of the passes: @QCAT_ROOT@/root/tmp/claude-0/scratch/c17/prod (set 3b designs dev17l, dev18j under SI1000 and
  dev22q, dev22j under SD6), @QCAT_ROOT@/root/tmp/claude-0/scratch/c23/prod (set 3a: s3a SI1000, s3as SD6), @QCAT_ROOT@/root/tmp/claude-0/scratch/s2/prod
  (set 2a s2qj, set 2b s2k), @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/prod (new top-up chunks, same layout). Raw engine records are
  <tag>.jsonl.gz (one JSON object per non-aborted shot: s, st, nf, at, det (fired detector ids), fx, fz (outer-code
  data frame bit strings at the end, after the last noisy round), fin (final catalyst readout), lam, psi (output
  logical state as 2 complex numbers [re0, im0, re1, im1] on the basis |+>_L, |->_L), F (fidelity before decoding)).
  <tag>.engine.json holds the totals (agg.shots = N_total of the chunk). Decoded files: <tag>.jsonl.q<q>.npz (sets 3a,
  3b: gX, gZ, F, pwX, pwZ, ...) and <tag>.jsonl.bb6.npz (set 2).
* Direct-MC helpers: @QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc/dmc_lib.py (Point class, upper limits) and load_points.py.
* GSJ cultivation code (Gidney, Shutty, Jones, arXiv:2409.17595): @QCAT_ROOT@/root/tmp/claude-0/scratch/gsj/magic-state-cultivation
  (src/cultiv, src/gen, src/latte). Import with sys.path.insert(0, '<repo>/src').
* Python: stim 1.16, pymatching 2.4, sinter, numpy, scipy, numba, ldpc. pip install with --break-system-packages
  if something is missing.
* Work directory for this campaign: @QCAT_ROOT@/root/tmp/claude-0/scratch/c25 (create your own subfolder).

## Reporting
End with a short report: what you built, how you validated it (numbers), the exact commands to run production, the
measured speed (shots per second per core) and the output file format. Code and data stay local. Nothing goes to
Overleaf, Slack or anywhere outside this machine.

## Prose rules (any text meant for Sohan, comments in reports included)
No em dashes, no semicolons, colons only before a formula or a list, "we" voice, plain words, active voice, no
parenthetical asides, no aphorisms. Math in LaTeX.
