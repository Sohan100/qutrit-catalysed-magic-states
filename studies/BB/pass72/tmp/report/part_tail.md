## Departures from the plan, and why

1. The fault distance is 4, not 6. The bracketed control flips cap every pass of this family at 4, whatever the outer
   code and the catalyst. We kept $[[19,1,6]]_3$, chosen for $d_{\rm eff}=6$ before we found the class.
2. The catalyst is checked after every layer instead of the current design's every third layer, because the
   half-cancelled class gives $F=1/2$ from two faults when a whole gate runs between two checks.
3. SD6 runs seven controls per layer, not three, because three-tick layers shorten the catalyst's life. SI1000 keeps
   three, because each extra flag measurement costs resonator idling there.
4. The production decoder runs GARI-NMS-8 twice per shot, once per observable, since its C core checks convergence and
   reads observables for one detector type only.
5. The forced gap uses beam 8 with two detector orders instead of the benchmark's short preset, decodes three of the
   four classes, and takes Tesseract's own weight in GARI's class. The short preset costs 40 to 100 s per shot here.
6. The first stage is a narrow-beam forced gap. It is switched off at SI1000 $10^{-3}$, where it missed shots on the
   calibration set, and rule b adds an unforced Tesseract class check after the first chunk showed a miss.
7. Production is $2\times10^5$ attempts per point, the minimum asked for. The full gap at SI1000 $10^{-3}$ and the
   narrow-beam stage everywhere took most of the CPU.
8. `studies/ORCH/cc/figs/vs_p_prelim_numbers.txt` does not exist on the cluster. The surface design's numbers come from the
   final boards in `notes/catalyst-vs-cultivation-2026-10-18.md`, which include growth into an $11\times11$ code,
   and cultivation's from the same boards with its volume per attempt from `studies/ORCH/cc/sweep/cultvol/ev.json`.
9. The volume charges every attempt that the catalyst rule, $\lambda$ or the cut rejects with the whole pass, and it
   charges every attempt of the offline factories. The rule could stop an attempt at its second catalyst flag, so the
   volumes are upper bounds.
10. Two scripts that ran in production were rewritten while they ran, which we caught. The first-stage runs of the two
    SD6 $5\times10^{-4}$ chunks started with a first version that also flagged every low-confidence class, about 30%
    of the shots. We recomputed their flags from the saved cheap gaps with the final rule, and kept the old flags in
    the files as `flag_old_lowconf_rule`. `logs/pids.txt` records every start, stop and restart.

## Open problems

1. Closing the bracketed flips. The column can only be read during its layer through its copies, so a design that
   measures the outer Z checks of a column through one of its copies while the layer runs would remove the class.
   Nothing like it has been built.
2. A smaller catalyst. With $d_{\rm eff}=4$ the $5\times3$ surface catalyst reaches the same distance with 15 data
   qutrits and no factories, and a doubled check after every second layer is enough for the half-cancelled class.
3. The first stage. A narrow-beam forced gap is not a bound and missed shots. The unforced Tesseract check catches the
   misses we saw, but we have no proof that it catches all of them.
4. Statistics. $2\times10^5$ attempts give between 2,509 and 36,175 accepted shots per point, so the 90% limits stay
   far above $10^{-5}$ wherever no failure remains.
5. Yield. Even with every failure removed the pass keeps at most the catalyst's acceptance, 0.18 and 0.12 at
   $5\times10^{-4}$ and 0.033 and 0.013 at $10^{-3}$. A catalyst with 19 data qutrits that lives for the whole pass
   cannot do better in detect mode.

## Files

Everything is in `studies/BB/pass72`, as follows:

1. `code/`: `outer72.py`, `build72.py` and `mkpir.py` build the PIRs. `mirror72.py`, `gari72.py` with `gari72.c` and
   `libgari72.so`, `tess72.py`, `stage1.py`, `stage1b.py`, `gap72.py`, `dec72.py` and `accept72.py` decode.
   `score72.py`, `vol72.py`, `tables72.py` and `mdtables72.py` score. `single72.py`, `pairs72.py`, `force72.py`,
   `exp_halfcancel.py`, `exp_bracket.py`, `pairgap72.py`, `calib72.py`, `cmp_beams.py`, `noiseless72.py` and
   `circdist72.py` test. `varcmp.py` and `screen_all.sh` screen designs. `run_engine.sh`, `prod72.sh`,
   `stage72.sh`, `stage1b.sh`, `failgap72.sh`, `runq72.sh` and the queue files ran production.
2. `pir/`: the four PIRs with their side files. `pir_old/` holds the earlier one-check-per-gate PIRs.
3. `out/cal/`: calibration chunks, their decodes and gaps, `calib_summary.json`. `out/cal_obsolete_pir/`: the chunk
   of the earlier PIR used to find the half-cancelled class.
4. `out/prod/`: production chunks (`.jsonl.gz` rows, `.engine.json`), decodes (`.dec.npz`), first stages
   (`.stage1.npz`, `.stage1b.npz`), gaps (`.gap.npz`, `.gapb.npz`, `.valgap.npz`, `.failgap.npz`) and the boards
   `board_<rule>.<noise>.<p>.json`.
5. `out/single/`, `out/pairs/`: single-fault and pair results.
6. `logs/`: every log, `pids.txt` with every process, `screen_all.log`.
7. `seeds.txt`: the seed ledger. Calibration used 210002 to 210005 and production 210101 to 210108.
8. `results.csv`, `single_fault.csv`, this report.
