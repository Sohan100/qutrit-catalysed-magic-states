# R8C3_confirm NOTES (laptop copy; resumes R8C_confirm and R8C2_confirm; started 05:45 PDT Oct 17)

## M0 05:50 PDT Oct 17, inventory and first jobs
- R8C's cloud NOTES and cloud chunks were lost. Finished R8C chunks here (200k attempts each): s8f SD6 5e-4 s90001-90005,
  s8f SD6 2e-3 s90101-90105 (s7f, s7fW2 are SI1000 module rule, not used).
- Our seeds: s8f 5e-4 90011-90049, s8f 2e-3 90111-90149, SI1000 design 5e-4 90051-90099, 2e-3 90151-90199, cultivation
  91501-91599.
- Queued 6 jobs (mkjobs_g.py, no D stage): s8f 2e-3 s90111-90114, s8f 5e-4 s90011-90012.

## M1 06:30 PDT Oct 17 (resumed after the pause, workflow w5p7os8nf)
- Worker stopped since 05:59 PDT. Our 6 jobs wait in queue (s8f 2e-3 s90111-90114, s8f 5e-4 s90011-90012).
- s8f SD6 per attempt from R8C's 5 chunks per p: 5e-4 Ymax 0.6886, 0.6625 (k8) / 0.6572 (k3) / 0.6539 (k1), V/out
  about 2.95k-2.99k, no failure up to Y 0.650. 2e-3 Ymax 0.179, all targets only at Y 0.0543 (k0), V/out 20.0k.
- Cultivation (ana/c3_*.json here, code/c3_hist.py): uniform d3 5e-4 0.7126 (k633) / 0.6752 (k206) / 0.6424 (k68),
  floor 4.65e-7. SI1000 d3 5e-4 0.6971 / 0.6710 / 0.6373. d5 5e-4 uniform 0.227, SI1000 0.186 at all targets.
  d3 2e-3: uniform Y@1e-5 0.0329 (k1, 1.8M attempts), SI1000 0.0455 (k3, 3.6M). d5 2e-3 Ymax 0.003 / 0.001.
- Cloud cultivation sampler works (2033 shots/s per core at uniform d3 2e-3). Seeds 91501-91598 for our cultivation
  runs (91599 burned on a test). Cloud PID 659: uniform d3 2e-3 s91501.

## M2-M4 (06:35-07:30 PDT Oct 17), cloud runs while the worker is stopped
- Cloud runner code/crun.py (cloud only) runs the same job JSON; cloud PIR copies have the C:/qcat paths rewritten
  (LUT md5 identical). Cloud chunk: 4-6 min at 5e-4, 19 min at 2e-3 (laptop 13 and 75). Summaries match the laptop.
- Cloud seeds: 5e-4 from 90049 down, 2e-3 from 90149 down. Laptop seeds go up from 90011 and 90111.
- Cloud cultivation: uniform d3 2e-3 s91501 (4.39M), SI1000 d3 2e-3 s91521 running.
- Uniform d3 2e-3 pooled (6.21M): does not reach 1e-5 (min P 1.47e-5 at Y 0.033, k5).
- s8f 2e-3 (1.2M): Y@1e-5 0.0645 (k1), 3e-6 and 1e-6 only at 0.0544 (k0). s8f 5e-4 (2.4M): 0.6579 (k21) / 0.6563 (k9)
  / 0.6539 (k3). At Y 0.6424 ours k0 of 1.54M against cultivation's P 8.3e-7 (k68).
