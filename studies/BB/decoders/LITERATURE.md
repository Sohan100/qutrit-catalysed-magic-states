# Decoders for bivariate bicycle codes under circuit-level noise

## What we asked

We prepare a T-type magic state inside a qubit bivariate bicycle code, called a BB code below, using a qutrit catalyst and post-selection. We then compare the result with two references: magic state cultivation on the surface code [2409.17595], and logical CCZ state cultivation on bivariate tricycle and bicycle codes [2610.20591], the closest prior work on a post-selected magic-state factory in this code family. The decoder works on stim detector error models, called DEMs below. They come from the depth-7 syndrome circuits of Bravyi et al. [2308.07915] for $[[72,12,6]]$, $[[90,8,10]]$ and $[[144,12,12]]$, decoded over $d$ rounds. The noise is SD6 or SI1000 with $10^{-4} \le p \le 10^{-2}$. We want three things from a decoder:
- the lowest logical error rate we can get,
- a per-shot confidence we can post-select on,
- $10^5$ to $10^6$ decoded shots per point on a few CPU cores.

This review merges three literature sweeps. An adversarial verification pass checked their claims, and a reviewer then checked two rounds of the resulting decision. We kept only claims marked supported or partly supported, and we applied every correction. We also rechecked package, repository and circuit facts against PyPI, the GitHub API, the IBM sweep CSV and the source files, and we read 2601.17757, 2409.17595 and 2610.20591 directly for this revision. When a value appears only as a plotted curve, we say so.

## Short answer

The most accurate decoders published for BB circuit noise are the near-optimal ones: Tesseract, the integer-program decoder, the telescoping decoder and the Cascade neural decoder. On the gross code at $p=10^{-3}$ they sit roughly 10 to 20 times below Relay-BP. None of them can be our workhorse.
- Tesseract and the integer program are open and run on CPUs. But Tesseract took about 7 s per shot on a distance-10 BB circuit under NLR10 noise at $p=2\times10^{-3}$ [2602.02985], and the integer program is slower still.
- The telescoping decoder needs an H100 and Gurobi [2607.28795].
- Cascade has no code release [2604.08358].

Among decoders that do run at Monte Carlo speed on CPUs, the published numbers do not single out a winner.

- Relay-BP is our default. It has the strongest replication record of the cheap decoders. It is on PyPI with sinter support and ships BB test circuits. Groups outside IBM have run it on BB circuits, and IBM's own sweep agrees with them. On matched circuits it beats BP+OSD-CS10 by 4 to 9 times and costs 0.025 CPU-s per gross shot and basis at $p=10^{-3}$.
- GARI-NMS is a co-lead. Its published gross result at $p=10^{-3}$ is 1.2 to 2.7 times below the published XZ Relay-BP values, it ties XYZ Relay-BP, and it is the only message-passing decoder with an SI1000 BB result. Its CPU cost has never been measured, and no second group has reproduced it.
- A CPU escalation hybrid would run Relay-BP or GARI-NMS on every shot and Tesseract only on low-confidence ones. It could approach Tesseract's accuracy at close to Relay-BP's cost. The telescoping decoder shows that this structure works on a GPU. Nobody has built a CPU version.
- Tesseract is the accuracy reference. We run it on stratified subsamples and as the hybrid's escalation stage.

Paired runs on our circuits decide between Relay-BP and GARI-NMS. The workhorse is chosen on per-basis block failures at points with about 100 events, with failures of the magic-state qubit as a secondary check.

The closest prior work uses the same two decoders. The CCZ factory of 2610.20591 decodes its BB ZZ checks with Relay-BP and its escape stage with the telescoping decoder and GARI. It post-selects on stability under prior reweighting plus a veto list, not on a complementary gap. Those vetoes join our soft-output candidates.

Soft output has no single winner either, because the best method depends on how much we reject. On $[[72,12,6]]$ at $p=10^{-3}$, the forced logical gap is best below about 1% rejection, argument reweighting takes over near 5%, and cluster statistics near 30% [2605.20346]. The event we post-select against is any Pauli error on the logical qubit that holds the magic state, so every benchmark shot tracks both $\bar X_0$ and $\bar Z_0$, using Choi-type circuits.

Low $p$ is expensive however we sample it. On $[[72,12,6]]$ we measure $p=10^{-3}$ directly with $10^6$ shots logged by fault count, which gives about 100 block failures. On $[[90,8,10]]$ at $10^{-3}$ we reach about 25% precision by stratified sampling. Below $10^{-3}$ we reweight the measured fault-count curves and then extrapolate. Gross rests on the literature below $4\times10^{-3}$. The ranking holds only where we measured it.

The literature has two open gaps. Nobody has run Relay-BP, GARI-NMS, beam search and Tesseract on identical BB models, and nobody has run Relay-BP on BB codes under SI1000. Our benchmark covers both.

## How to read the numbers

Papers quote logical error rates in several units. We convert them with these rules.

- $P_L$ is the error per shot over $r$ rounds.
- The per-round rate is $\epsilon_r = 1-(1-P_L)^{1/r} \approx P_L/r$, as in [2308.07915]. GARI uses $\epsilon_r = \tfrac12\left[1-(1-2P_L)^{1/r}\right]$ instead [2510.14060].
- The rate per logical qubit per round is $1-(1-\epsilon_r)^{1/k} \approx \epsilon_r/k$. Cascade and the telescoping paper use this one.
- Bases differ between papers.
  - Bravyi's decoder_run.py counts a shot as failed when either the X part or the Z part fails on any of the $k$ logicals, and it appends noiseless cycles after the $d$ noisy ones. So Bravyi's per-cycle values cover both bases.
  - IBM's trmue/relay CSV reports X and Z memory separately.
  - 2601.17757 does not say which observables it counts. We read the paper for this revision: its Appendix A defines failure as the correction's logical class differing from the error's, and nothing more. Its values fit the CSV's single-basis numbers far better than both-bases numbers, as the next section explains, so we treat them as single basis. Our benchmark tests that inference.
  - Ambiguity clustering and GARI report Z memory only.

Noise models differ too. Bravyi et al. put rate $p$ on preparation, measurement, idles and gates, with $p/3$ per single-qubit Pauli and $p/15$ per two-qubit Pauli. That is close to SD6. We read the Relay-repo circuits that Cascade and the telescoping decoder reuse. In the memory circuits, idling data qubits get DEPOLARIZE1($p$) in a few layers of each cycle, measurements and resets flip with probability $p$, and the circuit ends with a noiseless data readout. The repo also ships memory_choi_XZ circuits for $[[72,12,6]]$, gross and $[[288,12,18]]$, with noiseless, [choi]-tagged preparation and readout and 24 observables. 2601.17757 uses the Gong et al. circuits with measurement flips at $p$ and idle depolarizing at $p$ per time step. Only two papers report BB results under SI1000, and both use CZ-H-MZ circuits from the Tesseract repo [2503.10988, 2510.14060].

Baselines differ most of all. "BP+OSD" covers anything from OSD-0 after 30 iterations to OSD-CS10 after $10^4$ iterations, with either split X/Z decoding or joint XYZ decoding. With default OSD column ordering, the joint version is 6 to 19 times worse [2503.10988, NVIDIA CUDA-Q QEC 0.8.0 guide]. NVIDIA reports that ordering columns by the minimum LLR seen across iterations reverses this, but that is vendor data and gives only factors. A claim of "N times better than BP+OSD" means little until we know which BP+OSD was used. Cascade's 4000 times, for example, is measured against the stimbposd defaults: product-sum BP, 30 iterations and OSD-CS60 [2604.08358].

## Accuracy ladder on the gross code at $p=10^{-3}$

The rows are ordered by the both-bases per-round estimate in the last column. We use $\epsilon_r \approx P_L/12$. When only one basis was reported, we double it and say so.

| Decoder and settings | Source | Circuit | Reported value | Unit and bases as reported | Per round, one basis | Per round, both bases |
|---|---|---|---|---|---|---|
| Min-sum BP, $10^4$ iterations | trmue/relay CSV | Relay repo | 1.3e-4 and 7e-5 | per shot, X and Z memory separately | 1.1e-5 and 5.8e-6 | 1.7e-5 |
| BP-LSD-0, 30 iterations | 2601.17757 | Gong | 4.98e-6 | per shot, basis not stated | 4.2e-7 if single | about 8e-7 if single |
| BF-OSD | 2605.25777 | not stated | 2.38e-7 | per round, set against Bravyi's column | about 1.2e-7 | 2.4e-7 |
| BP-OSD-CS10, 80 iterations | trmue/relay CSV | Relay repo | 1.3e-6 and 1.6e-6 | per shot, X and Z separately | 1.1e-7 and 1.3e-7 | 2.4e-7 |
| BP-OSD-CS7, $10^4$ iterations | 2308.07915 | Bravyi | 2e-7 | per cycle, X or Z failure | about 1e-7 | 2e-7 |
| Ambiguity clustering | 2406.14527 | Gong | 9.3e-8, 219 errors | per round, Z only | 9.3e-8 | about 1.9e-7 if X matches Z |
| BP-OSD-CS10, 200 iterations | 2601.17757 | Gong | 9.08e-7 | per shot, basis not stated | 7.6e-8 if single | about 1.5e-7 if single |
| Relay-BP, 300 sets, 1 solution | 2601.17757 | Gong | 2.20e-7 | per shot, basis not stated | 1.8e-8 if single | about 3.7e-8 if single |
| Relay-BP XZ, 300 sets, 5 solutions | trmue/relay CSV | Relay repo | 1e-7 and 2e-7, from 1 to 3 errors | per shot, X and Z separately | 0.8e-8 and 1.7e-8 | 2.5e-8 |
| GARI-NMS, 24 decoders | 2510.14060 | Gong or Relay library | 6.70e-9 | per round, Z memory | 6.7e-9 | about 1.3e-8 if X matches Z |
| Cascade | 2604.08358 | Relay repo | about 1e-10 | per logical qubit per cycle, bases not stated | about 1.2e-9 | not determinable |
| Tesseract short beam | 2604.08358, 2607.28795 | Relay repo | plot only | comparable to Cascade, ties telescoping | about 1e-9 | not determinable |
| Telescoping | 2607.28795 | Relay repo | 9.6e-9, 23 errors in 2.4e9 shots | per shot, X and Z averaged | 8.0e-10 | about 1.6e-9 |

The rows do not share one circuit, so read the table as an ordering with factor-of-two slack. The ordering is clear even so:
- OSD-style decoders sit near $2\times10^{-7}$ per round for both bases.
- Relay-BP and GARI-NMS sit between $10^{-8}$ and $4\times10^{-8}$.
- The near-optimal decoders sit near $1$ to $2\times10^{-9}$.

These numbers cannot separate Relay-BP from GARI-NMS. Two consistency checks support the basis readings. The CSV's 80-iteration OSD-CS10 summed over both bases, $2.4\times10^{-7}$, lands next to Bravyi's both-bases $2\times10^{-7}$. And 2601.17757's values fit only as single-basis numbers. Read as one basis, its 200-iteration BP-OSD value needs a 1.6 times gain over the CSV's 80-iteration runs. Read as both bases, it needs 3.2 times, twice the gain 2507.00254 measured from 100 to $10^4$ iterations. This inference assumes the Gong and Relay-repo circuits give equal per-basis rates, which our Phase 1 tests.

## Decoder families

### BP with OSD-style post-processing

Panteleev and Kalachev introduced BP+OSD for qLDPC codes under code-capacity noise [1904.02703]. Bravyi et al. used it for the BB circuit benchmarks [2308.07915]. Their repo script runs min-sum BP with $10^4$ iterations, then order-7 OSD-CS, with separate X and Z decoders. It sets ms_scaling_factor=0, which in the current ldpc C++ code means $\alpha = 1-2^{-t}$ at iteration $t$. At $p=10^{-3}$ they report $7\times10^{-5}$, $5\times10^{-6}$ and $2\times10^{-7}$ per cycle for both bases on our three codes. Their pseudo-thresholds are 0.0048, 0.0053 and 0.0065. Their values at $p=10^{-4}$, which are $7\times10^{-8}$, $4\times10^{-10}$ and $8\times10^{-13}$, come from a fit, not from simulation.

More BP iterations help a little. On gross at $p=3\times10^{-3}$, OSD-CS10 goes from $2.89\times10^{-4}$ per round after 100 iterations to $2.11\times10^{-4}$ after 1000 and $1.84\times10^{-4}$ after $10^4$ [2507.00254]. OSD time grows fast with $p$. In IBM's sweep, 80 iterations plus OSD-CS10 cost 0.05 CPU-s per gross shot and basis at $p=10^{-3}$, 2.6 to 2.7 s at $4\times10^{-3}$ and 5.1 to 5.4 s at $5\times10^{-3}$. The beam-search paper measured a 99.9th percentile of 289 ms against a 10.6 ms mean at $p=10^{-3}$ [2512.07057].

Two practical traps catch people. The ldpc Python wrappers default to $\alpha=1$ and OSD-0, and stimbposd defaults to product-sum BP, 30 iterations and OSD-CS60, so we pass every setting explicitly. Joint XYZ decoding also hurts BP+OSD. Tesseract's authors trace this to Y errors forming 4-cycles and trapping sets when both detector bases are present [2503.10988].

The relatives of BP+OSD mostly buy speed, not accuracy.

- BP+LSD runs OSD on local clusters. With 30 iterations and LSD-0, it matches Bravyi's OSD-CS7 in plots [2406.18655]. On matched circuits it is about 5 times worse than OSD-CS10 with 200 iterations [2601.17757]. Failure-spectrum fits put its onset weight one below Relay-BP's on BB(6) and BB(12) [2511.15177].
- Ambiguity clustering matches OSD-CS7 at 6 to 27 times the speed [2406.14527]. On gross it gets $2.6\times10^{-4}$ per round at $p=3\times10^{-3}$ and $9.3\times10^{-8}$ at $10^{-3}$. Search snippets of Riverlane's docs say it is proprietary and cloud-only.
- BP+BP+OTF matches BP+OSD-0 at more than 10 times the speed [2409.01440].
- BP-SF comes close to BP1000-OSD10 with lower mean latency, though the paper is inconsistent about how close [2507.00254].
- Windowed GDG matches OSD-CS10, and a (5,2) window slightly beat global OSD-CS10 on gross [2403.18901].
- AutDEC ensembles over code automorphisms. Its BP-only version reaches BP+OSD-0, and with OSD-0 members the paper reports it similar to or better than higher OSD orders [2503.01738].
- BF-OSD matches Bravyi's OSD-CS7 values at $p=10^{-3}$ using about 1% of the OSD query budget [2605.25777]. The paper never states the budget or the BP iteration count, and it has no code.
- The closed-branch decoder is about two orders of magnitude worse than BPOSD-0 at $d \ge 10$ [2402.01532].

At $p=10^{-3}$, plain min-sum BP and uniform-memory BP are 10 to 100 times worse than OSD-CS10. They are baselines only.

### Message-passing ensembles

Relay-BP chains BP runs with disordered memory strengths and keeps the lightest of several converged solutions [2506.01779]. The paper uses $\gamma_0=0.125$, a first leg of 80 iterations and later legs of 60, with memory strengths drawn from $[-0.24, 0.66]$ for gross. At $p=3\times10^{-3}$ on gross, Relay-BP-5 beats BP+OSD-CS10 with $10^4$ iterations by about 10 times, and XYZ-Relay-BP-5 beats it by about 100 times. Within a real-time budget of about 600 iterations, Relay-BP-1 beats it by 3 times.

Matched-circuit numbers come from two places. 2601.17757 decoded 2.56e9 shots on gross at $p=10^{-3}$, measuring $2.20\times10^{-7}$ per shot for Relay-BP, $9.08\times10^{-7}$ for BP-OSD-CS10 and $4.98\times10^{-6}$ for BP-LSD-0. IBM's repo sweep puts XZ Relay-BP 6 to 9 times below OSD-CS10 at $p=2$ to $3\times10^{-3}$. At $3\times10^{-3}$, for example, it gets $3.2\times10^{-4}$ and $4.0\times10^{-4}$ per shot against $2.82\times10^{-3}$ and $3.16\times10^{-3}$. Against XZ, XYZ Relay-BP gains 2 to 3 times at 2 and $3\times10^{-3}$ and 1.1 to 1.5 times at $4\times10^{-3}$. At $10^{-3}$ it shows no gain, and at $5\times10^{-3}$ it is worse. It always costs about 100 times more: 3.2 CPU-s per gross shot at $10^{-3}$ against 0.025 s for XZ, and 137 to 141 s at $5\times10^{-3}$ against about 1.5 s.

Relay-BP is our default because its numbers are the best replicated, not because they are the best. Groups outside IBM have run it on BB circuits: 2601.17757, Cascade, GARI, NTU, CoDecoder and the CCZ factory of 2610.20591. IBM's sweep, its failure-spectrum study [2511.15177] and its FPGA builds [2510.21600, 2511.21660] add to that. It has two weak spots for us.
- The memory-strength interval needs tuning per circuit. Published intervals exist for gross, two-gross and $[[72,12,6]]$ idling, the last being $[-0.19, 0.26]$ [2605.20346]. None exists for $[[90,8,10]]$. GARI's authors ran XYZ-Relay-BP-5 on that code without stating the interval [2510.14060].
- It is not near-optimal. Its fitted onset weight on BB(12) and BB(18) sits well above the minimum-weight bound [2511.15177].

GARI-NMS rewires the full XYZ model to remove the Y-induced 4-cycles. It then runs a randomized ensemble of normalized min-sum decoders [2510.14060]. On gross Z memory at $p=10^{-3}$ it reaches $(6.70 \pm 1.93)\times10^{-9}$ per round. That is about 20 times below a tuned BPOSD-0 baseline, 1.2 to 2.7 times below the published per-basis XZ Relay-BP values, and level with XYZ-Relay-BP-5 run with 301 legs. Under SI1000 at $p=10^{-3}$, its 48-member ensemble lands within 10 times of Tesseract. It averages 1.13 iterations per shot at $10^{-3}$ and 20.8 at $6\times10^{-3}$, and an FPGA build runs at 273 ns per round. The open questions are practical. On a CPU, a shot where no member converges can run 24 times 400 iterations on the full model. The code is research grade, needs Python 3.11 and builds its own circuits. No one else has reproduced it. On published numbers it matches or beats XZ Relay-BP, which makes it a co-lead.

### BP-guided search

IonQ's beam search keeps a beam of partial decimation paths and uses BP to guide it [2512.07057]. It was compared on gross at $p=10^{-3}$ with BP-OSD at 30 iterations plus OSD-CS10. Beam64 with 32 results is 17 times below that baseline. Beam8 is 1.3 times below it, with a 99.9th-percentile runtime 26 times shorter. Mean times are 2.3 to 6.7 ms per 12-round shot on one M3 Pro core. On $[[90,8,10]]$, XYZ beam64 is about 2 times better than XZ for $p=2$ to $4\times10^{-3}$. The soft version rejects shots by the number of BP iterations spent before the first valid correction [2609.26958]. No paper compares beam search with Relay-BP or Tesseract, and the 30-iteration baseline flatters it. The code is licensed CC BY-NC-SA 4.0, and that needs checking with Berkeley Lab before results built on it are published.

BP-DTD, a BP-guided decision tree, beats BP-OSD-CS10 with 100 iterations on gross [2502.16408]. That result covers X errors only, appears only in plots, and has no public code. Tesseract's paper argues that BP-DTD sits about 10 times behind Tesseract. That is an inference across different noise models, not a head-to-head run.

### Most-likely-error and maximum-likelihood decoders

Tesseract runs an A* search for the most likely error, with a beam, a priority-queue limit and an ensemble over detector orders on top [2503.10988]. It is the best-validated open, CPU-only, near-optimal decoder for BB circuit noise. 2503.10988 tested it under SI1000 on $[[72,12,6]]$, $[[90,8,10]]$ and $[[144,12,12]]$ at $p \in \{5\times10^{-4}, 10^{-3}, 2\times10^{-3}\}$. There, Tesseract and an integer-program decoder reach 1 to 2 orders of magnitude lower error than uncorrelated BP+OSD, and 100 times lower at $p=10^{-3}$. With Tesseract the gross code matches 12 copies of a distance-13 to 15 surface code. That is a 14 to 19 times saving in qubits, where BP+OSD gives 10 times. Under NLR10 the saving drops to 4 times. The paper also claims that Tesseract nearly matches the integer program, runs 5 times faster, and hits an error floor at $p=2\times10^{-3}$. All three claims concern surface and color codes, not BB codes. Absolute BB values appear only in plots.

Speed is the catch. 1,000 single-threaded decodes of a distance-10 BB circuit at NLR10 and $p=2\times10^{-3}$ took 7,048 s after recent optimizations, down from 36,853 s [2602.02985]. The paper does not say whether that circuit is $[[90,8,10]]$ or gross. Cascade's "up to 1 s per shot" refers to surface codes, and Cascade's authors could not run Tesseract on $[[288,12,18]]$ [2604.08358]. Two features of the package help us. The Python bindings expose decode_to_errors and cost_from_errors, which makes a forced logical gap easy to build. The same package ships the HiGHS integer program as tesseract_decoder.simplex.SimplexDecoder. The wheels are for Linux and macOS only.

HAMLD contracts a syndrome-selected piece of the error hypergraph to approximate the probability of each logical class [PRR 8, 023191]. Its most useful finding for us is about SI1000 at $p=10^{-3}$: on most BB syndromes there, maximum-likelihood and most-likely-error decoding agree. Degeneracy buys little, so an MLE decoder like Tesseract is close to optimal. HAMLD itself takes weeks on BB models.

The Frontier decoder approximates the maximum-likelihood coset decoder with a pruned dynamic program and returns coset masses directly [2606.20513]. The paper calls it competitive with Tesseract and beam64 on $[[72,12,6]]$ and gross, with a mean retained list under 100 on gross at $p=10^{-3}$. It gives figures only and no wall-clock times. Like the integer program, it is an open CPU alternative to Tesseract that has no independent BB validation.

A certified decoder based on annealed importance sampling decoded 720 syndromes on $[[72,12,6]]$ and agreed with BP+OSD-0 on all of them [2608.25545]. It needs 52 s per decode, and its code is available only on request.

MaxSAT [2410.01673], HyperBlossom [2508.04969], the symmetry-based matching decoder [2602.22770] and tensor-network decoding beyond 2D [2310.10722] have no circuit-level BB results.

### Neural decoders

Cascade is a convolutional decoder on the BB torus and the strongest neural result [2604.08358]. On gross at $p=10^{-3}$ it is about 17 times below tuned Relay-BP and comparable to Tesseract, at around $10^{-10}$ per logical qubit per cycle. Its error falls roughly as $p^{10.8}$ in the waterfall region and bends toward a distance-limited floor near $p^{6.4}$, against $p^{5.4}$ for BP+OSD. Its confidence stays calibrated across $p$. It needs about 40 us per cycle on an H200 and up to 100 H200 GPU-hours of training per code. Its code is not released.

The other neural decoders:
- The recurrent transformer of Blue et al. is 4.5 times below BP-OSD-3 on $[[72,12,6]]$ and 5.4 times above the integer-program decoder [2504.13043]. On gross at $p=10^{-3}$ it is about 7 times worse than BP-OSD-3.
- GraphQEC beats BP-OSD at $p=5\times10^{-3}$, with $9.55\times10^{-5}$ against $1.74\times10^{-3}$ per cycle on gross, after a month of training on 64 RTX 4090s [2502.19971].
- NTU-Transformer reports $1.8\times10^{-7}$ per round per logical qubit on $[[72,12,6]]$ at $p=10^{-3}$, against $3.5\times10^{-7}$ for Relay-BP, a gap of about 2 standard deviations [2606.27119].
- CoDecoder routes unconfident shots to Relay-BP [2610.28748]. On gross at $p=4\times10^{-3}$ it halves the failures of full-model Relay-BP, 234 against 472 in 150,000 shots.

All of these need GPUs and per-code training, which rules them out here.

### Hierarchical decoders

The telescoping decoder runs four stages [2607.28795]:
1. layered BP on the GPU,
2. Relay-BP on the GARI graph, also on the GPU,
3. BP or Relay-BP on the CPU,
4. a Gurobi integer program.

On the Relay-repo gross DEMs at $p=10^{-3}$ it logs 23 errors in 2.4e9 shots. That is $9.6\times10^{-9}$ per shot, or $8.0\times10^{-10}$ per round per basis. At $2\times10^{-3}$ it gets $1.9\times10^{-6}$ per shot. About $6\times10^{-3}$ of shots go past the first stage, about $10^{-7}$ reach the third, and only 2 reached the integer program. It matches Tesseract within error bars and beats Cascade, Relay-BP and BP+OSD, though the competitor curves were digitized from Cascade's paper rather than rerun. It runs at 5.5 to 6.2 us per cycle on one H100 plus one CPU core. The code is open at a7b/yarn under MIT.

Its structure suggests a CPU version. That version would run Relay-BP or GARI-NMS everywhere and escalate to Tesseract only on shots flagged by non-convergence, a high solution weight or disagreement between the two. If about 1% of shots escalate, the added cost would be about 0.1 s per shot. No one has built or measured this. Our Phase 6 does.

## Closest prior work: logical CCZ cultivation on BT and BB codes

Hirasaki and Lee prepare CCZ states directly on bivariate tricycle codes, which have native cup-product CCZ gates, with lifted BB codes as Z-basis ancillas and as memories for the output [2610.20591, v1 14 Oct 2026]. We read the arXiv HTML for this revision.

- Results. Under neutral-atom-motivated noise with single-qubit, CZ and CCZ error rates of 0.01%, 0.1% and 0.5%, the joint infidelity of the output pair is $1.84\times10^{-5}$ at 21.94% acceptance for fault distance 3, and $4.10\times10^{-7}$ at 8.89% for fault distance 4. Against surface-code TT cultivation followed by conversion, their fault-distance-3 factory has a lower spacetime volume per accepted CCZ. At fault distance 4 the surface route has the lower volume, but both direct factories have smaller qubit footprints.
- Codes. They are small: BT $[[27,3]]$ and $[[45,3]]$, lifted BB codes such as $[[36,1]]$ and the escape code $[[54,2,(9,9)]]$, and a $[[162,2,18]]$ memory example. None of our three codes appears.
- Simulation. They simulate exactly by propagating sampled Pauli faults through the native CCZ circuit. The commuting CCZ gates turn those faults into Clifford errors on the ideal state, which keeps a four-term stabilizer decomposition. The method and code come from Isaac Kim, their Ref. [62]. No Clifford proxy is used.
- Decoder model. The decoder's model is approximate. It uses the full correlated DEM of the Clifford escape circuit, but treats incoming BT errors as summed single-site Pauli probabilities. CZ-induced X errors are folded in by halving the X prior and adding it to the Z prior, and CCZ-correlated errors across blocks are ignored.
- Decoders. Relay-BP decodes the BB ZZ checks at the measurement stage, accepting only if the minimum-weight correction has Hamming weight at most two. The telescoping decoder with GARI decodes the BB syndrome history and BT outcomes jointly at the escape stage, and a separate BB-only Relay-BP decoder runs as a cross-check. The X and Z parts are decoded at different stages and linked through vetoes. So "joint" here means joint across blocks, not across bases.
- Post-selection. The decoder runs three passes, raising the priors of the mechanisms it selected to the power 1.2 between passes, and rejects a shot on non-convergence or a change of logical class. A veto list adds auxiliary-decoder disagreement, correction-weight caps and fault patterns that could back-propagate through the homomorphic CNOTs. The paper says this serves the purpose of the complementary gap in cultivation but uses stability under reweighting instead, and it gives no reason for the choice.
- Code availability. We found no code or data statement.

What it means for us:
- Its two decoders are our two leads, which supports running GARI-NMS on every shot.
- Its split between an approximate decoder model and an exact simulation is the template for our qutrit case.
- Its vetoes cost little, so we score them next to the forced gap and 3R-LEC.
- As a comparator it differs from us in target state, noise model and codes. We can compare acceptance against infidelity and spacetime volume per accepted state, not raw error rates.

## Soft output and post-selection

| Method | Base decoder | Extra decodes per shot | Best BB evidence | Code |
|---|---|---|---|---|
| Solution or correction weight | any | 0 | Cluster statistics beats it by up to about 100 times at $p=3\times10^{-3}$ and 30% abort [2510.05795] | trivial |
| Cluster statistics, LLR 2-norm fraction | BP-LSD | 0 | Gross, about 1000 times lower error at 1% abort for $p=10^{-3}$ [2510.05795] | ldpc-post-selection, MIT |
| Argument reweighting, 2R-LEC and 3R-LEC | any | 1 to 2 per decoding problem, so 2 to 4 with split decoding | Gross at $p=10^{-3}$: BP-OSD goes from 9.08e-7 to 1.41e-8 at 1.44e-5 rejection, Relay-BP from 2.20e-7 to 1.60e-8 at 1.83e-6 [2601.17757] | repo has no license file |
| Reweighting stability with vetoes | Relay-BP and telescoping with GARI | 2 more passes plus an auxiliary decoder | CCZ factory on BT and BB codes, 1.84e-5 joint infidelity at 21.94% acceptance [2610.20591] | no statement found |
| Forced gap | any, tested with Relay-BP | $K+1$ for $K$ tracked observables, so 25 for a $k=12$ block. For one logical qubit, 3 joint decodes give the exact minimum gap, or 2 extra with split decoding | $[[72,12,6]]$ at $p=10^{-3}$, about 3.5e-8 per round at 1% post-selection, flat beyond 1% [2605.20346] | not released |
| Iteration cutoff | beam search | 0 | Gross at $p=10^{-3}$, 78 times suppression at 0.1% rejection [2609.26958] | not released |
| GNN post-selector | BP-LSD | 0, plus a trained network | $[[72,12,6]]$ at $p=10^{-3}$, about 3717 times at 10% rejection, against 70.6 times for cluster statistics [2610.00504] | announced at conorcarty/MPNN4QEC |
| Neural confidence | Cascade | 0 | $[[72,12,6]]$ at $p=5.5\times10^{-3}$, about 2e-3 per cycle at 95% acceptance, where cluster statistics needs 5% acceptance [2604.08358] | not released |
| Syndrome classifier | BP-OSD | 0, plus a trained classifier | Gross, about the same as syndrome-weight filtering [2607.19563] | not checked |

Five points matter for us.

First, the ranking flips with the rejection rate. On $[[72,12,6]]$ at $p=10^{-3}$, forced gap reaches about $3.5\times10^{-8}$ per round at 1% post-selection and then flattens. Argument reweighting overtakes it near 5%, and cluster statistics near 30% [2605.20346]. That paper read its comparison values from other papers' figures, and those figures report error over 6 rounds rather than per round, so the margin it states at 1% is less firm than it looks. In 2601.17757 Table II, the cluster-statistics criterion, labeled ECS there, needs $3.14\times10^{-4}$ rejection for 10 times suppression on gross, while 3R-LEC needs $1.05\times10^{-5}$.

Second, our failure event is not the one these papers measure. A T-type state is damaged by X, Y and Z errors on its logical qubit, so a shot fails if either $\bar X_0$ or $\bar Z_0$ is wrong. A memory-Z run sees only $\bar Z_0$, half the channel. Most published soft-output numbers use block failure or a single basis. Our benchmark uses Choi circuits that carry both observables in every shot. With split decoding the two sector scores combine into one failure probability, $q = 1-(1-q_X)(1-q_Z)$. Because the sector weights add, that equals the sum over the three wrong classes. The combined score rejects roughly twice as many shots as one sector at the same threshold.

Third, the cost of forced gap follows what we track. 2605.20346 counts one observable per logical Pauli type, so an idling 12-logical block has $K=24$ and costs 25 decodes. Tracking one logical qubit means $K=2$. With joint decoding, one run forcing $\bar X_0$ with $\bar Z_0$ free and one forcing $\bar Z_0$ with $\bar X_0$ free reach all three wrong classes. So 3 decodes give the exact minimum gap, up to the decoder's own suboptimality, and a 4th is needed only for separate class weights. With split decoding it is 2 extra decodes on top of the two sector baselines. A heuristic forced run can come out lighter than the baseline. We then take the lighter solution as the prediction and count how often that happens. This is the closest multi-logical analog of the complementary gap that cultivation post-selects on [2409.17595].

Fourth, cheap scores are already strong. The iteration count from soft beam search gives 78 times suppression on gross at 0.1% rejection, at no extra cost [2609.26958]. 3R-LEC on Relay-BP gives about 14 times at $1.83\times10^{-6}$ rejection [2601.17757]. Trained post-selectors do better still, but they must be retrained for each code and each $p$ [2610.00504].

Fifth, large suppression factors need many base failures. After 100 times suppression, a point with 100 base failures keeps about one. Of our direct points, only $[[72,12,6]]$ at SD6 $3\times10^{-3}$ has enough logical-0 failures to measure 10 times, and none can measure 100 times. We report those values as bounds.

## What this means for our circuits

Failure event. We score logical-0 failure, meaning $\bar X_0$ or $\bar Z_0$ wrong. Every benchmark shot comes from a Choi circuit that noiselessly entangles the logical qubits with reference qubits, so both observables are measured in one shot. The Relay repo already ships such circuits for $[[72,12,6]]$ and gross. We build the others the same way and check them against the repo's. The workhorse is chosen on per-basis block failure, which has several times more events, and logical-0 is the secondary check.

Building the injection DEM. Stim builds a DEM only for Clifford circuits, and our scheme has a non-Clifford step and a qutrit. Cultivation handled the first problem by replacing every T gate with an S gate and simulating the S version at scale [2409.17595]. Its Assumption 3.1 doubles the S-version error rate to estimate the T version, which state-vector simulations supported at small sizes but which was not checked at distance 5. The authors also tried Pauli twirling and dropped it, because it gave logical error rates of order $p$. 2610.20591 instead propagates sampled faults through the native circuit and feeds the decoder an approximate model. We combine the two:
- Decoders are chosen and tuned on a Clifford proxy DEM. In it the T-type step becomes its S-type stand-in, and the qutrit catalyst becomes a qubit performing the matching Clifford map at the same fault locations. Qutrit faults enter as summed qubit Pauli priors on the locations the catalyst touches, taken from one exact simulation of the catalyst gadget.
- Final infidelity and acceptance come from native fault propagation, decoded with the proxy-DEM decoder. The difference between the two runs measures the cost of the model mismatch.

X/Z separability. Memory DEMs split into X and Z parts, which is what lets XZ Relay-BP and split BP+OSD run. The proxy of an $H_{XY}$-type check measures $\bar Y_0$, and a $\bar Y_0$ detector is flipped by both X-type and Z-type faults, so the injection DEM will not split. Our proxy P0, a repeated noisy $\bar Y_0$ check on $[[72,12,6]]$, shows how many detectors are mixed. Phase 1 compares staged split decoding against joint GARI-NMS on it. Staged decoding handles one sector first and the mixed detectors in the second stage, much as 2610.20591 decodes its bases at different stages. If staged decoding loses 1.5 times or more, a joint-decoding budget replaces the split one, and the choice comes down to GARI-NMS, XYZ beam64 and the hybrid. XYZ Relay-BP costs about 100 times more than XZ, and joint BP+OSD is 6 to 19 times worse than split.

Low $p$. At $10^{-7}$ per shot, 100 failures need $10^9$ shots. 2601.17757 and 2607.28795 could afford that, and we cannot. Fault-count stratification, $P_L(p) = \sum_w \pi_w(p) f(w)$, helps less at $10^{-3}$ than one might hope. On $[[72,12,6]]$ about 80% of shots at $10^{-3}$ carry three or more faults. Our model puts most of the failure mass at $w$ = 5 to 11, where $f(w)$ is about $5\times10^{-5}$ to $2\times10^{-3}$. Optimal allocation then saves only about 1.7 times over direct sampling. So:
- On $[[72,12,6]]$ we measure $10^{-3}$ directly, with $10^6$ shots that log each shot's fault count. That gives about 100 block failures and the $f(w)$ curve for $w \le 12$ in one run.
- On $[[90,8,10]]$, 100 block failures at $10^{-3}$ would take about $7\times10^6$ direct shots, or 65 core-hours of Relay-BP. Stratified sampling at 25% precision costs about 6 core-hours per decoder.
- Below $10^{-3}$ we reweight the measured $f(w)$. Below the lowest weight with 10 failures we fit the failure-spectrum ansatz of 2511.15177, with the onset from a minimum-weight search, and label the result as extrapolation.
- For gross, the relevant failure fractions need the multi-seeded splitting of 2511.15177, which has no released code and no stated cost. So our gross ranking holds only at $p \ge 4\times10^{-3}$ under SD6 and $p \ge 2\times10^{-3}$ under SI1000, and lower $p$ rests on the literature.

SI1000 is the biggest gap. Only Tesseract, uncorrelated BP+OSD and GARI have BB results under it. Our SI1000 points sit at $2\times10^{-3}$ and $3\times10^{-3}$, where failures are plentiful, plus one 2503.10988 point per code for calibration.

Relay-BP needs a short tuning sweep for $[[90,8,10]]$ and for SI1000, with a confirmatory check at the operating point, since the best interval may move with $p$. Tour de gross notes that tuning moves idle error rates on gross by orders of magnitude [2506.03094].

Environment. relay-bp ships a single Linux wheel, for Python 3.14, plus an sdist that needs Rust. Tesseract ships Linux and macOS wheels and no sdist. Neither has a Windows build, so the work runs in WSL2 Ubuntu 24.04 or on the lab nodes. GARI-NMS gets its own Python 3.11 environment. All decoders exchange data through shot files.

## Decoder table

| Decoder | Family | Best BB circuit-level evidence | Soft output | Code and license | Fits $10^5$ to $10^6$ CPU shots | Our call |
|---|---|---|---|---|---|---|
| Relay-BP | Memory-BP ensemble | 2.20e-7 against 9.08e-7 for OSD-CS10 on gross at $10^{-3}$ [2601.17757] | Weight, iterations, forced gap, reweighting, vetoes | relay-bp 0.2.2, Apache-2.0, cp314 Linux wheel or sdist | Yes for XZ, 0.025 s per gross shot and basis at $10^{-3}$ | Default |
| GARI-NMS | Rewired XYZ min-sum ensemble | 6.70e-9 per round on gross Z memory at $10^{-3}$, within 10 times of Tesseract under SI1000 [2510.14060] | Convergence, iterations, agreement, joint forced gap | astra-decoders/gari-nms, Apache-2.0, Python 3.11 | Unknown on CPU | Co-lead |
| CPU escalation hybrid | Relay-BP or GARI-NMS, then Tesseract | Telescoping shows the structure works on GPU [2607.28795] | Escalation score, Tesseract gap | our script | Likely if about 1% escalate | Build and test |
| Tesseract | A* most-likely-error search | 100 times below BP+OSD at $10^{-3}$ under SI1000 [2503.10988] | Forced gap via decode_to_errors and cost_from_errors, untested | tesseract-decoder, Apache-2.0, Linux and macOS wheels only | No above $10^{-3}$ | Reference, audit, escalation stage |
| Integer program | Exact most-likely error, HiGHS | Joint claim with Tesseract, 1 to 2 orders below BP+OSD [2503.10988] | Exact forced gap possible, untested | SimplexDecoder in tesseract-decoder | No | Spot checks only |
| Beam search | BP-guided beam | 17 times below BP30+OSD-CS10 on gross [2512.07057] | Iteration cutoff [2609.26958] | ionq-publications/BeamSearchDecoder, CC BY-NC-SA 4.0, needs an LBL license check | Yes, 2 to 7 ms per gross shot | Benchmark |
| BP+OSD-CS10 | BP plus OSD | 9.08e-7 per gross shot at $10^{-3}$, likely one basis [2601.17757] | Weight, 3R-LEC | ldpc MIT, stimbposd Apache-2.0 on GitHub | Only at low $p$, 2.6 to 2.7 s per gross shot and basis at $4\times10^{-3}$ with 80 iterations | Baseline |
| BP+LSD-0 | BP plus local OSD | 4.98e-6 per gross shot at $10^{-3}$ [2601.17757] | Cluster statistics | ldpc, ldpc-post-selection MIT | Yes, about 12 ms per gross shot at $3\times10^{-3}$ | Soft-output reference |
| Frontier | Pruned ML coset search | Competitive with Tesseract on gross, plots only [2606.20513] | Coset masses | aleverrier/frontier, Apache-2.0 per GitHub | Unknown | Pilot |
| Telescoping | GPU BP, Relay-BP, Gurobi IP | 9.6e-9 per gross shot at $10^{-3}$ [2607.28795] | None described | a7b/yarn, MIT | No, needs GPU and Gurobi | Reference, hybrid template |
| Relay-BP and telescoping with GARI, reweighting-stability vetoes | Post-selection pipeline | CCZ factory on BT and BB codes, 1.84e-5 at 21.94% acceptance and 4.10e-7 at 8.89% [2610.20591] | Class change under reweighting, auxiliary-decoder disagreement, weight caps | No statement found | Uses Relay-BP, so yes; telescoping stage needs GPU | Soft-output template, comparator |
| Cascade | Convolutional network | 17 times below Relay-BP on gross at $10^{-3}$ [2604.08358] | Calibrated logits | Not released | No, GPU | Out |
| CoDecoder | Neural router plus Relay-BP | 234 against 472 failures on gross at $4\times10^{-3}$ [2610.28748] | Uncalibrated margin | a85tract/CoDecoder, Apache-2.0 | No, GPU | Out |
| Ambiguity clustering | BP plus cluster OSD | Matches OSD-CS7 at 6 to 27 times the speed [2406.14527] | None | Proprietary | n/a | Out |
| BP+BP+OTF | BP plus Tanner forest | Matches BP+OSD-0 [2409.01440] | None | Ima96/BPOTF, ensemble not yet in repo | Yes | Out |
| GDG | Guided decimation in windows | Matches OSD-CS10 [2403.18901] | None | gongaa/SlidingWindowDecoder, MIT | Yes | Circuit builder only |
| BP-SF | Syndrome-flip BP | Close to BP1000-OSD10 [2507.00254] | None | Dies-Irae/BP-SF, MIT | Yes | Out |
| AutDEC | Automorphism ensemble | BP+OSD-0 level, higher with OSD-0 members [2503.01738] | None | autdec on PyPI, MIT | Slow, serial | Out |
| BF-OSD | Best-first OSD | Matches OSD-CS7 values [2605.25777] | None | No code | n/a | Out |
| BP-DTD | BP-guided decision tree | Beats BP100-OSD-CS10 on gross, X only [2502.16408] | None | No code | n/a | Out |
| Closed-branch | BP plus branch search | Two orders worse than BPOSD-0 at $d \ge 10$ [2402.01532] | None | On request | n/a | Out |
| HAMLD | Hypergraph contraction | 8.54e-4 on $[[72,12,6]]$ under SI1000 at $10^{-3}$ [PRR 8, 023191] | Class probabilities | kechen666/hamld | No, weeks | Out |
| AIS-ML | Sampling ML with certificate | Agrees with BP+OSD-0 on 720 syndromes [2608.25545] | Partition functions | On request | No, 52 s per shot | Out |
| Transformer of Blue et al. | Neural | 4.5 times below BP-OSD-3 on $[[72,12,6]]$, 7 times worse on gross [2504.13043] | Sigmoid outputs | Not found | No | Out |
| GraphQEC | Temporal GNN | 18 times below BP-OSD on gross at $5\times10^{-3}$ [2502.19971] | Not reported | Fadelis98/graphqec-paper | No, GPU | Out |
| NTU-Transformer | Neural | 1.8e-7 against 3.5e-7 for Relay-BP on $[[72,12,6]]$ [2606.27119] | Not discussed | Project page only | No | Out |
| Plain BP and Mem-BP | Message passing | 10 to 100 times worse than OSD-CS10 [trmue/relay CSV] | Convergence flag | ldpc, relay-bp | Yes | Baseline only |
| Symatch, HyperBlossom, MaxSAT, tensor networks | Matching, hypergraph, exact, tensor network | No circuit-level BB results | n/a | various | n/a | Out |

## Open gaps and leads

- No study runs Relay-BP, GARI-NMS, beam search, the telescoping decoder and Tesseract on identical DEMs with tuned settings. The telescoping comparison uses curves digitized from Cascade's paper.
- Nobody has published SI1000 BB results for Relay-BP, Cascade, the telescoping decoder, BP-LSD or any of the soft-output methods.
- No MLE-class decoder has BB results above $p=4\times10^{-3}$, and Tesseract has none above $2\times10^{-3}$.
- Nobody has published a soft output from Tesseract or the integer program on BB codes.
- Nobody has built or measured a CPU escalation hybrid.
- Published soft-output studies score block failure or one basis, not X and Z failure of a single logical qubit.
- No paper compares reweighting stability with vetoes, as 2610.20591 uses, against the forced gap on the same circuits.
- No published BB magic-state scheme with a qutrit catalyst exists, so how to model qutrit faults inside a qubit DEM is our own design choice.
- The verifiers raised leads we have not checked: IonQ's single-CPU streaming beam-search decoder [2608.25027], SymBreak [2412.02885], low-weight syndrome errors in BP [2603.19126] and the QuBA Bayesian decoder [2510.06257]. Vegapunk, from MICRO 2025, was not readable.

## Revision notes

These changes answer the second review.
- Event counts. The workhorse is now chosen on per-basis block failures at decision points with about 100 expected events, and logical-0 failure is the secondary check. Points at $5\times10^{-3}$ and $10^{-2}$ are reported but kept out of the decision. Phase 1 measures the logical-0 to block ratio.
- Soft points. A suppression factor counts as measured only with at least 10 accepted failures, and otherwise as a bound. S2 and S3 are gone as separate soft points. S0 is new: $[[72,12,6]]$ at $10^{-3}$ from a $10^6$-shot run logged by fault count, calibrated against 2605.20346 and 2601.17757 Table II.
- Fault-count sampling. Phase 7 now computes each DEM's weight distribution and sets $w_{\max}$ to 19 for $[[72,12,6]]$ and 30 for $[[90,8,10]]$ from the tail criterion. The review's 14 and 24 would leave tails of about half the expected block $P_L$. High-weight configurations are priced as typical shots at the matching $p$, BP-OSD stops at $w=8$, and validation happens at $10^{-3}$. We also state the honest gain at $10^{-3}$, about 1.7 times.
- Closest prior work. 2610.20591 now has its own section, a table row and a comparator role. We checked its decoder roles, reweighting rule, vetoes and simulation method, and we correct one point of the review: it decodes jointly across blocks, while X and Z are decoded at different stages.
- Injection DEM. Its construction is now stated: a Clifford proxy for the decoder, native fault propagation for the final number. The proxy P0 and the staged-versus-joint test run in Phases 0 and 1, and a priced joint-decoding budget with its own drop order is added.
- Forced gap. Three joint decodes give the exact minimum gap, and the 4th decode only tests the per-class sum. Lighter forced runs replace the prediction and are counted. The appended row uses a minimum-weight observable representative, and split decoding's $q$ formula equals the per-class sum.
- Hybrid. Relay-BP failures outside the escalation set are counted on the full file, and Tesseract's failures inside it come from stratified samples drawn across the whole file.
- Basis question. 2601.17757's text was read and does not state a basis. Calibration (a) is now weak evidence, and (c') tests Gong versus repo circuits so the CSV can settle the question by inference.
- Tuning. A confirmatory interval check now runs at the operating point.
- Costs. The $5\times10^{-3}$ costs are traced to CSV rows, one scaling rule covers every decoder, and the $10^{-2}$ Relay cost is derived from the CSV's Mem-BP rows. The case-control weights are fixed, and the Cascade floor is restored.
- Budget. The total is now 133 core-hours with reserve, with a drop order down to about 60 before reserve.

## Sources

- [1904.02703] Panteleev and Kalachev. BP+OSD for degenerate qLDPC codes. Quantum 5, 585 (2021).
- [2005.07016] Roffe et al. BP+OSD-CS and the ldpc package.
- [2104.13659] Kuo and Lai. Memory belief propagation. npj Quantum Inf. 8, 111 (2022).
- [2108.10457] Gidney, Newman, Fowler and Broughton. Honeycomb memory paper that defines SD6 and SI1000.
- [2308.07915] Bravyi et al. BB codes, syndrome circuits and the BP-OSD baseline. Nature 627, 778 (2024). Repo sbravyi/BivariateBicycleCodes, decoder_run.py.
- [2310.10722] Tensor-network decoding beyond 2D. PRX Quantum 5, 040303.
- [2402.01532] deMarti iOlius and Etxezarreta Martinez. Closed-branch decoder.
- [2403.18901] Gong, Cammerer and Renes. Sliding-window GDG decoder and BB circuit builder.
- [2406.14527] Wolanski and Barber. Ambiguity clustering.
- [2406.18655] Hillmann, Berent et al. Localized statistics decoding. Nat. Commun. 16, 8214 (2025).
- [2409.01440] deMarti iOlius et al. BP+BP+OTF decoder.
- [2409.17595] Gidney, Shutty and Jones. Magic state cultivation. Read for this revision: the S-gate proxy, Assumption 3.1, the abandoned Pauli-twirling attempt and the complementary-gap post-selection.
- [2410.01673] MaxSAT decoders for CSS codes.
- [2502.16408] Decision-tree decoders, including BP-DTD.
- [2502.19971] GraphQEC temporal GNN decoder.
- [2503.01738] Koutsioumpas, Sayginel, Webster and Browne. Automorphism ensemble decoding, AutDEC.
- [2503.10988] Beni, Higgott and Shutty. Tesseract search decoder.
- [2504.13043] Blue, Avlani, He, Ziyin and Chuang. Recurrent transformer decoder for BB codes. Quantum 10, 2149 (2026).
- [2506.01779] Müller et al. Relay-BP. Repo trmue/relay with the gross-code LER sweep CSV, rechecked for this revision at $p$ = 4 and $5\times10^{-3}$, and the bicycle_bivariate test circuits.
- [2506.03094] Yoder et al. Tour de gross.
- [2507.00254] Wang, Li and Mueller. BP-SF. HPCA 2026.
- [2508.04969] HyperBlossom and Hyperion.
- [2510.05795] Lee, English and Bartlett. Cluster-statistics post-selection. npj Quantum Inf. 12, 96 (2026).
- [2510.14060] Maan, Garcia-Herrero, Paler and Savin. GARI-NMS. Nat. Commun. (2026), DOI 10.1038/s41467-026-70556-3.
- [2510.21600] Maurer et al. Real-time FPGA decoding of the gross code memory.
- [2511.15177] Beverland, Carroll, Cross and Yoder. Fail fast: techniques to probe rare events in quantum error correction.
- [2511.21660] FPGA-tailored Relay-BP and filtered-OSD.
- [2512.07057] Ye, Wecker and Delfosse. Beam search decoder.
- [2601.17757] Xie et al. Argument-reweighting post-selection. PRL 137, 110601. Read for this revision: App. C.1 noise, App. C.2 decoder settings, and the absence of a basis statement.
- [2602.02985] Tesseract implementation speedups.
- [2602.22770] Symatch matching decoder for BB codes.
- [2604.08358] Gu, Bonilla Ataides, Lukin and Yelin. Cascade.
- [2605.20346] Wills, Yoder and Chuang. Forced-gap post-selection.
- [2605.25777] Banfi et al. BF-OSD.
- [2606.20513] Leverrier and Urbanke. Frontier decoder.
- [2606.27119] NTU foundation decoders.
- [2607.19563] Haug, Canabarro and Aolita. Machine-learned syndrome post-selection.
- [2607.28795] Bhardwaj et al. High-rate qLDPC processors, telescoping decoder in Appendix I.
- [2608.25545] Certified decoding of qLDPC codes with annealed importance sampling.
- [2609.26958] Aydin, Tham, Delfosse and Ye. Soft beam search.
- [2610.00504] GNN post-selector, FMPNN.
- [2610.20591] Hirasaki and Lee. Logical CCZ state cultivation, v1 14 Oct 2026. Read for this revision: abstract results, Section IV simulation method, Appendix A decoding and post-selection.
- [2610.28748] CoDecoder.
- PRR 8, 023191 (2026), DOI 10.1103/ydb8-vd3x. HAMLD.
- NVIDIA CUDA-Q QEC 0.8.0 guide to min-LLR OSD, nvidia.github.io/cudaq-qec.
- PyPI metadata checked on 25 Oct 2026: relay-bp 0.2.2, tesseract-decoder 0.1.1.dev20261021032048, ldpc 2.4.1, stim 1.16.0, stimbposd 0.2.0.
- Repositories: quantumgizmos/ldpc, stimbposd, seokhyung-lee/ldpc-post-selection, quantumlib/tesseract-decoder, trmue/relay, astra-decoders/gari-nms, ionq-publications/BeamSearchDecoder, gongaa/SlidingWindowDecoder, aleverrier/frontier, a7b/yarn.
