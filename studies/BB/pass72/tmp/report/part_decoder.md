## Decoder

### Joint mirror

`code/mirror72.py` builds one stim circuit of the qubit side of the pass with every detector of both types. It merges
the two sectors of `post/mirror.py`. From the X-sector settings that `post/softbb.py` used for set 2 it takes no window,
the rejection windows of each column during its own layers, observable 0 referenced to gate 1 and $\lambda$ as a
noiseless virtual qubit with an X error of probability $q$. From the Z sector it takes the catalyst noise folded onto
the controls, a $Z$ error on the control of every CC with half the error probability accumulated on its target, and
observable 1, $\bar X$. Stim builds the DEM without decomposition and finds no mechanism that flips an observable
without a detector. The output's logical exponents are $a=\bar z\cdot f_x\oplus\hat a$ and
$b=\bar x\cdot f_z\oplus\hat b$, with $\hat a,\hat b$ the decoder's predictions, and $F$ follows exactly from the
engine's $\psi$.

The prior of $\lambda$ follows the current design's rule in `studies/ORCH/cc/sweep/swplan.py`,
$$q_0=q_{\rm tuned}\,\frac{p}{p_{\rm tuned}},\qquad q_{\rm tuned}=9\times10^{-5}\ \text{(SD6)},\quad 1.4\times10^{-5}\ \text{(SI1000)},\quad p_{\rm tuned}=10^{-3},$$
which gives $4.5\times10^{-5}$ and $9\times10^{-5}$ under SD6 and $7\times10^{-6}$ and $1.4\times10^{-5}$ under SI1000.

### GARI-NMS-8

The benchmark's GARI-NMS C core stops when the rows of one detector type are satisfied and reads only the observables
carried by that type's block. We therefore run it twice per shot on the full DEM, once with the mirror's roles for
observable 0 and once with the roles swapped for observable 1, which is how the benchmark ran its X-basis memory. Each
run is a full joint decode of all detectors. `code/gari72.c` adds one entry point to the unchanged C core that returns
the selected member's error vector, and on 300 shots per run it reproduced the original function's predictions and
iteration counts exactly. The settings are the benchmark's: 400 iterations, normalisation 0.9921875, schedule 2,
8 members and iteration-based selection.

### Forced gap

`code/tess72.py` copies the DEM, adds one detector per observable and lets Tesseract decode each shot with the two
extra bits forced to a class. The score is the forced gap
$$\Delta=\min_{c\ne\hat c}W^*(c)-W^*(\hat c),$$
in dB, with $\hat c$ GARI's class and $W^*$ Tesseract's solution weight. The benchmark used $\min(W^*(\hat c),W)$ with
the base decoder's own weight $W$, which GARI does not provide on the DEM's mechanisms. Two more departures, both
forced by cost, as follows:

1. The benchmark's short preset, beam 15 with 16 detector orders, takes 40 to 100 s per shot on this DEM, because a
   forced class needs a path as long as a logical. We use beam 8 with two detector orders and a queue limit of
   $5\times10^4$. On the test rows of `logs/tess_cfg.log` it gave the same class weights as beam 15 with four orders,
   at about 4 to 6 s per shot.
2. Production decodes GARI's class and the two classes one observable away. The class with both observables flipped
   costs as much as the other two together, and on all 407 calibration rows it was never the lightest of the other
   classes.

### First stage

`code/stage1.py` repeats the three forced decodes with beam 2 and one detector order, at 0.3 to 0.4 s per shot, and
flags a shot when its cheap gap is below 40 dB or neither GARI run converged. A class whose cheap decode reports low
confidence counts as infinitely heavy. Every flagged shot gets the full gap. Every other shot is credited with
$\Delta=G_{\rm op}=30$ dB exactly, so no board below uses a cut above 30 dB.

We calibrated the stage on rows whose full gap we computed, every row GARI gets wrong plus about 100 random rows of a
calibration chunk per point, with all four classes (`code/calib72.py`, `out/cal/calib_summary.json`), as follows:

{{CALIB_TABLE}}

A narrow beam can miss light solutions in either class, so the cheap gap is not a bound. At SI1000 $10^{-3}$ it
missed 2 of the 5 rows below 30 dB, and beams 3 and 4 with up to four detector orders still missed a row at 28.9 dB
whose cheap gap stayed above 60 dB (`code/cmp_beams.py`). We switched the first stage off there and computed the full
gap of every accepted shot. Production adds two checks per chunk: the full gap of 30 random unflagged shots, and as a
diagnostic outside the score the full gap of every shot GARI gets wrong.

The first production chunk at SI1000 $5\times10^{-4}$ showed one wrong shot that the stage did not flag, with a cheap
gap of 133.7 dB and a full gap of $-7.7$ dB. An unforced Tesseract decode with the full settings disagreed with GARI's
class on that shot. We therefore score two rules, as follows:

1. Rule a, fixed before production: the cheap forced gap of `code/stage1.py`.
2. Rule b: rule a, or an unforced Tesseract decode whose class differs from GARI's (`code/stage1b.py`, 0.1 to
   0.6 s per shot).

Both boards below measure their two-stage rule exactly. A wrong shot that the first stage does not flag keeps the
credited 30 dB and stays in every cut. First-stage results in production, as follows:

{{VALID_TABLE}}
