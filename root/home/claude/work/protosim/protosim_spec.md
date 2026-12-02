# protosim: circuit-level simulation of one catalysed pass (spec v1, 2026-10-03)

Single source of truth for every agent of this study. If something here is wrong, ambiguous or impossible, say so in
your report instead of silently deviating. All work lives under `@QCAT_ROOT@/root/home/claude/work/protosim/`. Machine: 2 CPUs, 7 GB
RAM, g++ 13, Python 3.11 with numpy 2.4, scipy 1.17, stim 1.16, pymatching 2.4, ldpc 2.4 (`from ldpc import
BpOsdDecoder`; sinter was copied in by hand, do not reinstall). Other agents share the two CPUs, so keep any single
test run under about 10 CPU minutes during development and never run two heavy jobs at once.

Background you must read: the document `@QCAT_ROOT@/root/home/claude/work/doc3/doc.tex` (sections "The logical controlled charge
conjugation" and "Code set 1/2/3"), the threshold-study spec `@QCAT_ROOT@/root/home/claude/work/thresh/thresh_spec.md` (qutrit gate
and frame conventions, noise models, Steane EC), `@QCAT_ROOT@/root/home/claude/work/thresh/steane/README.md` and
`@QCAT_ROOT@/root/home/claude/work/thresh/circuits/README.md`. We reuse their conventions and code wherever possible.

## 0. Goal

Simulate exactly, at the circuit level, one pass of the catalysed factory that makes ONE logical magic state
$\ket{\omega^2}_L=(\ket0_L+\omega^2\ket1_L)/\sqrt2$, for

1. the three code sets of the document as written ("baseline"):
   * set 1: Shor $[[49,1,7]]$ + colour $[[7,1,3]]_3$ (7 blocks of 7, 14 rounds),
   * set 2: bivariate bicycle $[[42,6,6]]$, row $\ell=1$ expanded by $\mathrm{Rep}_{19}$ + $[[19,1,6]]_3$ (14 rounds),
   * set 3: rotated surface $[[25,1,5]]$, one column expanded by $\mathrm{Rep}_{11}$ + Golay $[[11,1,5]]_3$ (10 rounds),
2. redesigned passes (Sec. 7) that try to beat cultivation and distillation,

under hybrid versions of SD6 and SI1000 (Sec. 3) at $p\in\{5\times10^{-4},10^{-3},2\times10^{-3}\}$ (more later).
Metrics: output infidelity $1-F$ of the accepted states, acceptance, qubits, qutrits, ticks, and expected qudit-ticks
per accepted state with early termination. Benchmarks we compare with are in the project docs
`claude/sota-magic-state-benchmarks-2026-10-02.md` and `claude/si1000-replication-2026-10-02.md`.

## 1. Conventions

**Qubits.** Frame bits $(x,z)$ for $X^xZ^z$. `H`: swap $x,z$. `CX c t`: $x_t\mathrel{\oplus}=x_c$,
$z_c\mathrel{\oplus}=z_t$. `CZ a b`: $z_a\mathrel{\oplus}=x_b$, $z_b\mathrel{\oplus}=x_a$. `R`: reset to $\ket0$, `RX`:
reset to $\ket+$, both clear the frame. `M`: $Z$ basis, outcome flipped by $x$. `MX`: $X$ basis, outcome flipped by $z$.
`X`, `Z`: Pauli gates.

**Qutrits.** Exactly as `thresh_spec.md` Sec. 1 (`SUM`, `SUMINV`, `CZ`, `CZINV`, `F`, `FINV`, `R`, `RX`, `M`, `MX`),
with the prefix `T` in this IR: `TSUM`, `TSUMI`, `TCZ`, `TCZI`, `TF`, `TFI`, `TR`, `TRX`, `TM`, `TMX`. Additional
one-qutrit gates: `TX`, `TXI`, `TZ`, `TZI` (Paulis $\hat X^{\pm1}$, $\hat Z^{\pm1}$) and `TC` $=\hat C=F^2$, which maps
$\ket j\to\ket{-j}$ and the frame $(x,z)\to(-x,-z)$. Paulis multiply as $\hat Z^b\hat X^a=\omega^{ab}\hat X^a\hat Z^b$.
An `MX` outcome $k$ means the post-measurement state $F\ket k=\ket{\omega^k}$, whose $\hat X$ eigenvalue is
$\omega^{-k}$. Here $\ket{\omega^k}=\sum_j\omega^{jk}\ket j/\sqrt3$, $\hat X\ket{\omega^k}=\omega^{-k}\ket{\omega^k}$ and
$\hat Z\ket{\omega^k}=\ket{\omega^{k+1}}$.

**Hybrid gate.** `CC r q t` is $C\hat C=\ket0\!\bra0_q\otimes1+\ket1\!\bra1_q\otimes\hat C_t$ with control qubit `q`
and target qutrit `t`, where `r` is the branch bit (Sec. 4) carried by `q`. It is not Clifford. Facts used below:
$C\hat C\,X_q=(X_q\otimes\hat C_t)\,C\hat C$, $Z_q$ commutes with $C\hat C$,
$C\hat C\,(1\otimes P_t)=(\Pi^0_q\otimes P_t+\Pi^1_q\otimes\hat CP_t\hat C)\,C\hat C$ for a qutrit Pauli $P$,
$\hat C\hat X^a\hat Z^b\hat C=\hat X^{-a}\hat Z^{-b}$, and the expansion
$\hat C=\tfrac13\sum_{a,b\in\mathbb Z_3}\omega^{2ab}\hat X^a\hat Z^b$ ($\hat Z^b$ applied first). Check the expansion
numerically before relying on it.

**Codes.** A qutrit CSS catalyst $[[n_2,1,d_2]]_3$ has $H_X$ (rows are $\hat X$-type checks $\hat X(h)$), $H_Z$ (rows
$\hat Z(h)$), $x_L$, $z_L$ with $x_L\cdot z_L=1\pmod 3$, schema of `@QCAT_ROOT@/root/home/claude/work/thresh/codes/codes.json`.
Logical basis $\hat Z_L\ket j_L=\omega^j\ket j_L$, $\hat X_L\ket j_L=\ket{j+1}_L$ with $\hat X_L=\hat X(x_L)$,
$\hat Z_L=\hat Z(z_L)$, and $\ket j_L\propto\sum_{g\in{\rm row}H_X}\ket{g+jx_L}$. The catalyst starts in
$\ket{\omega}_L=\sum_j\omega^j\ket j_L/\sqrt3=\hat Z_L\ket+_L$, whose $\hat X_L$ eigenvalue is $\omega^2$. Transversal
$\hat C^{\otimes n_2}=\hat C_L$ maps $\ket j_L\to\ket{-j}_L$ with no phase. The shift step applies $\hat X_L$ physically
(`TX`/`TXI` on the support of $x_L$ with the exponents of $x_L$).

**The ideal pass.** $\ket+_L\ket\omega_L\to\omega^2\ket{\omega^2}_L\ket\omega_L$. The final check measures every catalyst
qutrit with `TMX`; with outcome string $m$ (after removing $\hat Z$ errors), $\lambda=x_L\cdot m\bmod3$, and the pass is
accepted iff $\lambda=1$ ($\hat X_L$ eigenvalue $\omega^{-1}=\omega^2$). The fidelity of an accepted output is
$F=|\langle\omega^2|\psi\rangle|^2$ for the logical qubit state $\psi$ defined in Sec. 6.

**Failure physics you should know** (doc Sec. "Fault tolerance" plus what we found since):
1. An $\hat X_L^{\pm1}$ error on the catalyst between the two logical $C\hat C$ gates changes the output to
   $\ket{\omega}=X\ket{\omega^2}$ or to $\ket+$ and is invisible to the final check. A single $\hat Z_L^{\pm1}$ error is
   always caught by the final check, a pair of them is not.
2. Any qutrit error present on the catalyst when a layer acts is conjugated by $\hat C$ in the branches where the
   control is 1, so the next syndrome measurement measures that control bit, which is a $Z$ error with probability 1/2
   on that column qubit. This is why the catalyst is corrected physically before every layer.
3. A $Z$ error on any copy of a repetition block is a $Z$ error on the column qubit. Blocks that live long collect
   $Z$ errors on all $n_2$ copies, and the outer code has no $X$ checks during the window. This is the expected failure
   of the baseline.
4. An $X$ error on a control flips its control bit. If it flips the same block in both gates, the output is
   $X\ket{\omega^2}$ (Pauli-equivalent, undetected by the catalyst); if it flips one gate only, the catalyst ends in
   $\ket{\omega^2}_L$ and the final check rejects.

## 2. Codes and data

* Set 1 outer: Shor $[[49,1,7]]$. Blocks $B_r$, $r=1..7$, qubits $7(r-1)+i$, $i=0..6$. $Z$ checks $Z_iZ_{i+1}$ inside
  blocks (42), $X$ checks $X^{\otimes7}_{B_r}X^{\otimes7}_{B_{r+1}}$ (6). $\bar Z=Z$ on qubit 0 of every block,
  $\bar X=X^{\otimes7}$ on $B_1$. Catalyst `colour_7_1_3` from `thresh/codes/codes.json`.
* Set 2 outer: `@QCAT_ROOT@/root/home/claude/work/bb42_data.json` ($H_X=H_Z$, 21 checks of weight 8, rank 18). Logical $\ell=1$ is
  "L row 0" (columns 0,3,...,18): $\bar Z_1=Z$, $\bar X_1=X$ on those 7 qubits. Catalyst `qr_19_1_6`.
* Set 3 outer: rotated surface $[[25,1,5]]$, the qubit version of `thresh/circuits/surface.py` (data $q=5r+c$, same
  plaquettes, same N-shaped schedules, $Z$ checks without signs). $\bar Z=Z$ on one column, $\bar X=X$ on one row.
  Pick the column so that every column qubit lies in as many $Z$ checks as possible and record which. Catalyst
  `golay_11_1_5`.
* Redesign catalysts: qutrit rotated surface codes with $d_X\times d_Z$ data (rectangular, $\hat X_L$ of weight $d_X$),
  built like `thresh/circuits/surface.py` and written to `protosim/codes/qsurf_<dX>x<dZ>.json` in the codes.json
  schema plus geometry. Verify $k=1$, $d_X$, $d_Z$, non-factoring, and that $\hat C^{\otimes n}$ preserves the code.

## 3. Noise models (hybrid)

Ideal circuits are made of ticks. Two modules: `Q` (all qubits) and `T` (all qutrits). Ops of one tick act on disjoint
qudits. A qudit is live from its first reset (or allocation as a prepared state) to its last measurement; a live qudit
not acted on in a tick is idle in that tick. Ops or whole ticks can be flagged `noiseless` (used for the ideal final
round and logical bookkeeping only).

**SD6(p).** Every two-qudit gate (`CX`, `CZ`, `TSUM`, `TSUMI`, `TCZ`, `TCZI`, `CC`) is followed by the two-qudit
depolarizing channel of its type at $p$: `QDEP2` (15 Paulis), `TDEP2` (80), `HDEP2` (35 non-identity qubit-qutrit
Paulis). Every one-qudit gate (`H`, `X`, `Z`, `TF`, `TFI`, `TX`, `TXI`, `TZ`, `TZI`, `TC`) and every idle tick gets
`QDEP1` (3) or `TDEP1` (8) at $p$. `R`: `QXERR(p)` after, `RX`: `QZERR(p)` after, `M`: `QXERR(p)` before, `MX`:
`QZERR(p)` before. Qutrit `TR`/`TRX`/`TM`/`TMX`: `TXERR`/`TZERR` at $p$ (shift by 1 or 2, each $p/2$) as in
thresh. CX, SUM, RX, MX are native.

**SI1000(p).** Native two-qudit gates are `CZ` (qubits), `TCZ`/`TCZI` (qutrits) and `CC` (hybrid). Compile first:
each tick holding `CX` or `TSUM`/`TSUMI` becomes three ticks (`H`/`TF` on the targets, the `CZ`/`TCZ`/`TCZI` layer,
`H`/`TFI` on the targets; ops of other kinds in that tick go to the middle sub-tick), `RX` becomes `R` then `H`
(`TRX`: `TR` then `TF`), `MX` becomes `H` then `M` (`TMX`: `TFI` then `TM`). Then cancel `H H` and `TF TFI`
(`TFI TF`) on the same qudit when nothing acts on it in between, and delete empty ticks. Noise: `CZ`, `TCZ`, `TCZI`,
`CC`: two-qudit depolarizing at $p$. One-qudit gates: $p/10$. Idle: $p/10$. Reset: flip at $2p$. Measurement: flip at
$5p$ before. Resonator idle: a qudit idle in a tick that contains a reset or measurement **in its own module** gets an
extra one-qudit depolarizing at $2p$ (module-local rule). Option `resonator=global` applies it across modules (for a
sensitivity check only).

**EM3.** The EM3 model has two-body Pauli measurements as its only entangling operation, and $C\hat C$ cannot be built
from Clifford measurements. We do not simulate EM3 unless every other item is done; then only as "EM3 on the qubit
side with a native $C\hat C$ at $p$", clearly labelled.

`CC` is native in both models. Record this assumption in every report.

## 4. The engine: exact hybrid simulation by frames and branches (agent E)

### 4.1 State

* **Qubit Pauli frame** $(x,z)\in\mathbb Z_2^{2n_q}$ and **qutrit Pauli frame** $(x,z)\in\mathbb Z_3^{2n_t}$, with the
  usual propagation through Clifford ops and noise.
* **Branch bits.** The outer code's $\bar Z$ (the operator the pass acts on) is $Z$ on $w$ column qubits. Its ideal
  state is $\ket\Psi=\ket+_L$ of the outer code with $Z$-gauge 0 (Sec. 4.5), and $\ket\Psi=\sum_{v\in\{0,1\}^w}\ket{\Psi_v}$
  with $\ket{\Psi_v}=\Pi_v\ket\Psi$, $\Pi_v$ the projector on column bits $v$, $\|\Psi_v\|^2=2^{-w}$. Every qubit whose
  ideal $Z$ value equals a column bit (the column qubit and its copies) carries that branch bit; `CC r q t` names it.
* **Catalyst state Q.** The joint ideal state is $\sum_v\ket{\Psi_v}\otimes\ket{\phi_v}$, with one catalyst vector
  $\ket{\phi_v}$ per branch, $\sum_v\|\phi_v\|^2=1$. Each $\ket{\phi_v}$ is a dict
  $\{\sigma\mapsto\psi_\sigma\in\mathbb C^3\}$ meaning $\sum_\sigma E_\sigma\ket{\mathrm{code}(\psi_\sigma)}$, where
  $\sigma=(\sigma_x,\sigma_z)=(H_Za,\,H_Xb)$ labels the syndrome class, $E_\sigma=\hat X(a(\sigma_x))\hat Z(b(\sigma_z))$
  is a fixed canonical representative ($a(\cdot)=P_x\sigma_x$, $b(\cdot)=P_z\sigma_z$ with fixed linear right inverses
  $P_x$ of $H_Z$ and $P_z$ of $H_X$), and $\ket{\mathrm{code}(\psi)}=\sum_j\psi_j\ket j_L$. Branches with identical
  dicts may share storage. The true state is (frames) $\cdot$ (this ideal state).

### 4.2 Exactness argument (why frames plus Q is exact)

Within a branch every catalyst operation is Clifford, so Pauli faults can be pushed through Clifford ops as frames. The
only places where the frame must touch Q are the non-Clifford `CC` layers and the measurements whose ideal outcome
depends on Q. A Clifford syndrome-extraction circuit with ideal ancillas acting on any data state implements the
projective measurement of its checks, and Pauli faults inside it commute to the end as outcome flips plus a data Pauli.
So a check measurement equals (projective measurement of the check on Q) + (the frame's flip of the record). Implement
exactly this; do not approximate.

### 4.3 Operations on Q

1. **Pauli on Q** (frame folding, corrections): $\hat X(a)\hat Z(b)$ applied to class $\sigma$ gives class
   $\sigma'=\sigma+(H_Za,H_Xb)$ and logical action $\hat X_L^{\ell}\hat Z_L^{m}$ with phase, from
   $a+a(\sigma_x)=a(\sigma'_x)+g+\ell x_L$, $b+b(\sigma_z)=b(\sigma'_z)+h+mz_L$ ($g\in{\rm row}H_X$, $h\in{\rm row}H_Z$,
   $\ell=(a+a(\sigma_x)-a(\sigma'_x))\cdot z_L$, $m=(\cdot)\cdot x_L$) and the commutation phases $\omega^{\dots}$ of
   reordering to $E_{\sigma'}\hat X_L^\ell\hat Z_L^m$. Get every phase right; the validator will catch errors.
2. **$\hat C_L$** on a branch: $\sigma\to-\sigma$, $\psi_j\to\psi_{-j}$, no phase.
3. **$\hat C$ on a set $B$ of qutrits, common to all branches** (from control $X$ errors, Sec. 4.4). Exact. Recommended:
   if $\min(|B|,n_2-|B|)\le4$ expand $\hat C_B$ (or $\hat C_L\hat C_{B^c}$) into Paulis with the expansion of Sec. 1 and
   apply each (at most $9^4$ terms per class). Otherwise keep $\hat C_B$ lazy (it commutes with every Q operation
   except measurements, after conjugating Paulis) and resolve it at the next joint syndrome measurement by the coset
   method: for a class state $E_\sigma\ket{\mathrm{code}(\psi)}$, $\Pi_\tau\hat C_B E_\sigma\ket{\mathrm{code}(\psi)}=
   E'_\sigma P_0\ket{\mathrm{code}(M_\tau\psi)}$, where $P_0$ is any Pauli on $B$ with the right syndrome, $K_B$ is the
   group of zero-syndrome Paulis on $B$ (stabilizer and logical parts), and $M_\tau=\sum_{k\in K_B}c_{P_0k}(\text{phase})
   L(k)$. Sample $\tau$ exactly (propose $P_0$ uniformly on $B$, accept with probability $\|M_\tau\psi\|^2/(|K_B|\,9^{-|B|})^2$
   scaled correctly, or any other exact method), jointly over branches. If a case arises that you cannot handle
   exactly, flag the shot `unsupported`, count it, and never drop it silently.
4. **Joint projective measurement of catalyst checks.** All `QLINK_CAT` records of one group (Sec. 4.6) are resolved
   together: sample the class outcome with probability $\sum_v\|\Pi\phi_v\|^2$, project every branch, renormalize
   jointly. Ideal record of an $\hat X(h)$ check $=-h\cdot b$, of a $\hat Z(h)$ check $=h\cdot a$, for the class's
   representative $(a,b)$ (these match the circuits `TRX`, `TSUM^{h}`(anc$\to$data), `TMX` and `TR`,
   `TSUM^{h}`(data$\to$anc), `TM`).
5. **Steane blocks** (`QLINK_CATBLOCK`): the $n_2$ `TM` records of an $\ket+_L$ ancilla block after `SUM`(data$\to$A)
   have ideal value $a(\sigma_x)+c$ with $c$ uniform in $\ker H_Z$, and Q is projected on $\sigma_x$. The $n_2$ `TMX`
   records of a $\ket0_L$ block after `SUM`(B$\to$data) have ideal value $-b(\sigma_z)+c'$ with $c'$ uniform in
   $\ker H_X$, and Q is projected on $\sigma_z$. Neither reveals logical information. Check the signs against
   `thresh/steane/README.md` ("$m_B=z_B-z_D$").
6. **Outer $X$ checks with column overlap** (`QLINK_OUTX mask`): the ideal value of an $X$ check $S$ whose column
   overlap is `mask` is sampled from $\langle S\rangle=\sum_v\langle\phi_{v\oplus\mathrm{mask}}|\phi_v\rangle$ (with the
   normalization above), and the update is $\phi_v\leftarrow(\phi_v\pm\phi_{v\oplus\mathrm{mask}})/2$, renormalized.
   This follows from $S\ket{\Psi_v}=\ket{\Psi_{v\oplus\mathrm{mask}}}$. With mask 0 the value is 0.
7. **Final check** (`QLINK_FINAL` on the `TMX` of all $n_2$ catalyst data in code order): sample the ideal string $m$
   exactly from $P(m)=\sum_v|\langle m|\phi_v\rangle|^2$ (fast path: if every branch holds one class, $P$ is uniform on
   cosets, sample $(\sigma_z,\lambda)$ then $m$; general case: enumerate $m$ over the relevant cosets of $\ker H_X$).
   Record = $m$ + frame flips. Then compute $\gamma_v=\langle m|\phi_v\rangle$ (complex), the Walsh coefficients
   $\hat g(u)=2^{-w}\sum_v(-1)^{u\cdot v}\gamma_v$, sample the coset $\{u,u\oplus\mathbf1\}$ with probability
   $\propto|\hat g(u)|^2+|\hat g(u\oplus\mathbf1)|^2$, add $Z^u$ to the qubit frame on the `BRANCHQ` qubits, and store the
   logical output $\psi_{\rm out}\propto\hat g(u)\ket+_L+\hat g(u\oplus\mathbf1)\ket-_L$ (normalized, in the basis
   $\{\ket\Psi,\bar Z\ket\Psi\}$). After this op Q is gone and later `QLINK_OUTX` records are frame-only. Derivation:
   $\sum_v\gamma_v\Pi_v=\sum_u\hat g(u)Z^u$ on the column, and the outer $X$ checks distinguish the cosets.

### 4.4 `CC` layers

A layer is a maximal run of `CC` ops with the same branch bit `r` between two other Q events. Every catalyst data qutrit
must be targeted exactly once per layer (the generator guarantees it; the engine asserts it). At the first `CC` of a
layer fold the whole catalyst data frame into Q. At each `CC r q t` record the control's frame bit $x_q$ at that moment,
and move the qutrit frame on `t` accumulated since the fold (faults that hit `t` before its `CC`) into a pending Pauli
$P_t$. At the end of the layer, with $X_1=\{t:x_{q(t)}=1\}$: for every branch apply $\hat C_{X_1}$ (common), then
$\hat C_L$ if $v_r=1$, then $P_t^{(-1)^{s_t(v)}}$ with $s_t(v)=v_r\oplus x_{q(t)}$. Faults on `t` after its `CC` stay in
the frame. The `HDEP2` after a `CC` splits into a qubit frame part and a qutrit frame part.

### 4.5 Gauges and random outcomes

The outer code is prepared from `RX` on all data; its $Z$ checks are random at first. Take $Z$-gauge 0 without loss of
generality: Z-check records have ideal value 0 and their flips come from the frame. Catalysts prepared from `TRX` with a
gauge-fixing correction are handled the same way (ideal 0, the correction applies the flip pattern). `MX` on copies of
a repetition block (strip) has ideal value 0 in the engine (the protocol's $Z^c$ correction then cancels the random
part exactly). The catalyst's initial logical state is `init=plus` or `init=omega` in the `CATALYST` line.

### 4.6 IR (`.pir`, text, `#` comments)

```
PIR 1
QUBITS 120
QUTRITS 40
CATALYST <code_json_path> <code_name> init=plus t0 t1 ... t_{n2-1}   # catalyst data in code order
BRANCHES 5
BRANCHQ 0 12          # qubit carrying branch bit 0 at the final check (one line per bit)
OUTER <json_path>     # outer code data for post-processing (checks, logicals, data qubit ids)
TICK                  # starts a new tick; ticks are numbered from 0
R 1 2 3               # qubit ops: R RX H X Z CX(pairs) CZ(pairs) M MX
TR 5                  # qutrit ops: TR TRX TF TFI TX TXI TZ TZI TC TSUM TSUMI TCZ TCZI TM TMX
CC 0 12 30 0 15 31    # triples: branch-bit qubit qutrit
CQZ 17 12             # classical control: if qubit record 17 is 1 apply Z to qubit 12 (frame op). Also CQX.
QLINK_CAT g7 Z 0:1 1:2 4:1     # applies to the next TM/TMX op (single target): group id, type, catalyst-position:coef
QLINK_CATBLOCK Z      # applies to the next TM op on n2 qutrits (TMX for type X)
QLINK_OUTX 0 1 1 0 0  # applies to the next M/MX op (single target): column mask
QLINK_FINAL           # applies to the next TMX on all catalyst data
CATLOGICAL ZL 1       # ideal logical op on Q (XL, ZL, CL with a power), no noise
DET 3 PS T 1:40 2:57  # detector id, tags (comma list, e.g. PS,XS,ZS,CAT), Q or T, coef:record pairs
RTDEC LUT3 tab7 ...   # real-time decoder call, executed at this point (Sec. 4.7)
OFFLINE_BEGIN 4 50    # block id, max attempts: a verified-ancilla factory (Sec. 4.7)
OFFLINE_END 4 1:310 1:311 ...  # accept iff these Z3 (or Z2) record combinations are all 0, else rerun the block
QDEP1 0.001 1 2 3     # noise ops: QDEP1 QDEP2 QXERR QZERR TDEP1 TDEP2 TXERR TZERR HDEP2(pairs qubit qutrit)
```

Records are numbered globally in the order measurement ops execute (multi-target ops in target order). Detectors are
$\mathbb Z_2$ (type Q) or $\mathbb Z_3$ (type T) combinations whose noiseless value is deterministically 0. `PS` marks a
detector used for strict post-selection; the engine may abort a shot at the first firing `PS` detector when run with
`abort=1` and must report the tick of abort.

### 4.7 Real-time decoders and factories

* `RTDEC` ops read records and apply Pauli corrections to the frame (as the protocol applies them physically in a
  correction tick, whose gate noise the generator writes as ordinary noise ops). Required kinds: `LUT3` (syndrome = list
  of $\mathbb Z_3$ linear forms of records, or majority/mode over repeated forms; table file maps syndrome to a list of
  (qutrit, $x$, $z$)), `LUT2` (same for qubits over $\mathbb Z_2$), and `REPMAJ` (repetition-block majority correction).
  Table files are written by the generator (JSON). Keep the format simple and documented.
* `OFFLINE_BEGIN/END`: a block that touches only its own fresh qutrits (a verified-ancilla factory). Execute it, check
  the acceptance condition, and on failure reset those qutrits' frames and records and rerun (up to the max, then flag
  the shot). The block's internal ticks do not advance the main clock; its idle noise is written explicitly by the
  generator. Allowed in direct sampling only (Sec. 4.8).

### 4.8 Modes and outputs

`engine/protosim <file.pir> <mode> key=value ...`:

* `zero`: noiseless, many shots with all random ideal outcomes drawn: every detector must be 0, the final check must
  give $\lambda=1$, and $F=1$ after the post-processing of Sec. 6. Report any violation with its location.
* `direct`: Monte Carlo with every noise op sampled independently (geometric skipping). Keys `shots`, `seed`,
  `abort` (0/1), `out`, `maxsec`.
* `strat`: exactly `k` noise locations fire per shot, chosen with probability $\propto\prod o_i$ ($o_i=r_i/(1-r_i)$,
  sample $k$ with replacement $\propto o_i$ and reject repeats), each with a Pauli from its channel's conditional
  distribution. Not allowed with `OFFLINE` blocks. Also print the list of all location rates (or a histogram of
  distinct rates) so that Python can form $P(k\text{ faults};p)$.
* `single`: every location times every Pauli of its channel, one fault per shot, deterministic where possible (sample
  the random ideal outcomes several times). Report the faults that end in an accepted shot with $F<1-10^{-9}$ under
  strict post-selection, and those that end with a logical error after correction (Sec. 6) if a decoder is given.
* `trace`: one shot with a given fault list (`faults=file`: location index and Pauli) and a seed; print every random
  choice the engine makes (ideal outcomes, coset sampling, offline retries), the probability of each choice, the final
  frames and $\psi_{\rm out}$. Used by the validator.

Per-shot output (binary or JSON lines, documented): shot id, number of fired locations, status (accepted under strict
PS / completed / aborted / unsupported), abort tick, fired detector ids (all of them if not aborted), final qubit frame
restricted to the outer data qubits, catalyst final record string, $\psi_{\rm out}$ (2 complex numbers), and counters.
Aggregate output: counts per status and timing. Speed target: at least $10^4$ shots/s for the set-3 redesign with
`abort=1` at $p=10^{-3}$ on one core.

## 5. Independent validation (agent V)

A dense state-vector simulator written without looking at the engine's source: it reads the PIR (noiseless ops), takes
a fault list and the engine's `trace` of random choices, replays the circuit exactly on a full state vector (qubits and
qutrits as tensor factors, `CC` as a gate, faults as Pauli insertions), computes the probability of every forced choice
and the final logical state by an ideal decoding of the outer code (project on the syndrome the engine reports, then
read the logical qubit), and compares with the engine: probabilities to $10^{-10}$ relative, the final logical state up
to global phase to $10^{-9}$ in fidelity. Tiny instances (at most about $2^6\cdot3^{12}$ amplitudes):

1. outer code with column $w=2$ (for example qubits 1,2 with $X$ check $X_1X_2$, $\bar Z=Z_1Z_2$), catalysts
   colour $[[7,1,3]]_3$ with one ancilla qutrit per check measurement (reused), and the toy $[[4,1,2]]_3$ with
   $H_X=(1,1,1,1)$, $H_Z=((1,2,0,0),(0,0,1,2))$ for Steane blocks;
2. fault classes: none; control $X$ before, during and after a layer (spatial and sequential controls); fan-out source
   errors giving $\hat C_B$ with $|B|\ge5$ on the colour code (the lazy path); catalyst Paulis before and inside layers;
   outer $X$ checks with column overlap measured while the catalyst is entangled; Steane blocks; final check with
   several classes per branch; the shift; $\hat C_L$ compensation.

Report every disagreement with a minimal reproducer. Also cross-check the engine's `zero` and `single` modes on small
protocol circuits from agent G.

## 6. Post-processing: fidelity, decoders, policies (agent G1)

The output logical state of a shot is $\bar X^a\bar Z^b\psi_{\rm out}$ in the basis $\{\ket\Psi,\bar Z\ket\Psi\}$, where
$(a,b)$ is the logical part of the residual qubit frame after the ideal final round and the decoder's correction.
$\ket{\omega^2}=[(1+\omega^2)\ket+_L+(1-\omega^2)\ket-_L]/2$ in that basis, $\bar Z\ket\pm=\ket\mp$, $\bar X\ket\pm=\pm\ket\pm$.
Every protocol ends with one noiseless round of all outer checks (the "ideal final round", as in the pre-escape numbers
of cultivation papers). Policies:

1. `correct`: decode the outer code (pymatching on a stim "mirror" circuit of the qubit side for the surface code,
   BP+OSD for the BB code, majority votes for the Shor code as the document says) in both sectors; decode the final
   catalyst string with the catalyst's lookup table; accept iff $\lambda=1$.
2. `strict`: accept iff no detector fired anywhere (outer, catalyst, flags, ideal final round) and the final catalyst
   string has zero syndrome and $\lambda=1$.
3. intermediate policies (decided later, for example a complementary-gap cut on the outer code).

The stim mirror circuit has the qubit-side ops of the PIR with the qubit marginals of every hybrid channel as
independent Pauli channels and an extra $Z$ channel on column controls at each layer (rate estimated from the catalyst
error rate), plus detectors that match the PIR detectors one to one. It is only a decoding model.

Infidelity estimate: $\sum(1-F)/N_{\rm acc}$ over accepted shots, with a bootstrap error. Acceptance: $N_{\rm acc}/N$.
Stratified estimates: $P_{\rm fail}(p)=\sum_kP(k;p)f_k$ and $A(p)=\sum_kP(k;p)a_k$ with $f_k$ the mean of
$(1-F)\cdot1_{\rm acc}$ and $a_k$ the acceptance among $k$-fault shots, conditional infidelity $P_{\rm fail}/A$.

Resources: qubits, qutrits (including factories), ticks, and expected qudit-ticks per accepted state with early
termination at the first firing PS detector. Restarts: a failed outer preparation restarts only the outer preparation,
a failed catalyst preparation only the catalyst preparation; report both the joint acceptance and the factored one.

## 7. Protocols (agents G1, G2)

### 7.1 Baseline (the document as written), per set

1. Outer preparation: `RX` on all outer data; $d_{\rm eff}$ rounds of the outer $Z$ checks (set 1: build each block by
   `RX` on qubit 0 and a `CX` fan-out tree, then $d_{\rm eff}$ rounds of the inner checks).
2. Catalyst preparation: a verified $\ket+_L$ from the Steane factory of `thresh_spec.md` Sec. 6 (four encoders), then
   $\hat Z_L$ as physical gates, then one Steane EC round and its correction tick.
3. Expand (sets 2, 3): fan out every column qubit onto $n_2-1$ fresh copies with a `CX` tree of depth
   $\lceil\log_2n_2\rceil$, all blocks at once.
4. Correct: $d_{\rm eff}$ rounds of the $Z$ checks of the expanded code (inner $Z_iZ_{i+1}$ on copies and the lifted
   outer $Z$ checks with the column qubit itself as the block's representative), real-time decoding (per inner check
   majority over rounds and a repetition-code correction of the copies; per lifted outer check majority over these
   rounds compared with the preparation majority, then an outer lookup that corrects whole blocks), correction tick.
5. Gate 1: for $r=1..w$: one `CC` tick (copy $i$ of block $r$ onto catalyst qutrit $i$), one Steane EC round (four
   data ticks: `TSUM`(D$\to$A), `TM` A, `TSUM`(B$\to$D), `TMX` B, ancillas from factories), lookup decoding, one
   correction tick on all catalyst data.
6. Shift: $\hat X_L$ gates, one tick.
7. Gate 2: as gate 1.
8. Strip: `MX` on all copies, `CQZ` on the column qubits, copies released.
9. Outer EC: $d_{\rm eff}$ rounds of all outer checks (set 1 also its weight-14 $X$ checks with one ancilla each).
10. Catalyst final check (`QLINK_FINAL`), then the ideal final round of the outer code (noiseless).

$d_{\rm eff}$ is 3, 6, 5 for sets 1, 2, 3. Schedules of the outer checks: surface as in thresh (N orders), BB with one
ancilla per check (design a valid order, verify determinism with stim, report the circuit distance of a $d$-round
memory found with `stim`'s `search_for_undetectable_logical_errors`), Shor with one ancilla per check.

### 7.2 Redesign knobs (set 3 first, then set 2)

* `control`: `spatial` (doc) or `seq:m` ($m$ controls per layer: the column qubit plus $m-1$ copies; control $k$ drives
  its group of catalyst qutrits one per tick; groups chosen so that no group contains the support of any nontrivial
  catalyst logical, verified by enumeration).
* `blocks`: `upfront` (doc) or `jit` (copies made right before a layer and removed right after it).
* `strip`: `mx` (doc) or `unfan` (`CX` back to the copies and `TM`-like `M` on the copies as flags, with ideal value 0;
  flags measured right away or deferred to the end).
* `outer_ec`: `none`, `zmid:k` ($k$ rounds of $Z$ checks between the gates), `zevery:L`, or `nonstraddle` (full rounds
  between layers with the straddling $X$ check left out; its `QLINK_OUTX` masks follow from the column).
* `catalyst`: `golay_steane`, `qr19_steane`, `colour7_steane` or `qsurf:dX:dZ` (one full syndrome cycle per layer, one
  `QLINK_CAT` group per cycle, preparation by `TRX` plus $k$ cycles and a gauge-fixing correction, then $\hat Z_L$).
* `prep_rounds`, `final_rounds`, `cat_prep_cycles`.

The generator must give every circuit: zero-noise check passed (engine `zero`), the list of PS detectors, a stim
mirror, the resource counts, and a short JSON description of its knobs.

## 8. Files and agents

* `core/` (agent E): `ir.py` (builder API below, writer, reader, noise passes, SI1000 compiler), `run.py` (driver and
  output reader), `README.md`.
* `engine/` (agent E): C++17 source, build line, `README.md`.
* `validate/` (agent V): dense simulator, comparison harness, results, `README.md`.
* `gadgets/` (G1 qubit side, G2 catalyst side), `protocols/` (G1), `post/` (G1), `codes/` (G2), `README.md` each.
* `runs/`, `analysis/`, `report/`: production (main session).

**Builder API** (agent E implements it first and announces it; G1 and G2 code against it):

```python
from core.ir import Circuit, NoiseModel
c = Circuit()
q = c.qubit('name')                     # new qubit id (module Q)
t = c.qutrit('name')                    # new qutrit id (module T)
c.set_catalyst(code_dict, data_ids, init='plus')     # code_dict in codes.json schema
c.set_branches(w); c.branch_qubit(r, q)
c.set_outer(outer_dict)                 # checks, logicals, data ids, column, for post-processing
recs = c.op(tick, 'M', [q1, q2], link=None, noiseless=False)   # returns record handles for measurements
c.op(tick, 'CX', [c0, t0, c1, t1])      # pairs flattened
c.op(tick, 'CC', [(r, q, t), ...])
c.op(tick, 'TM', [a], link=('CAT', 'g7', 'Z', {0: 1, 1: 2}))
c.op(tick, 'MX', [a], link=('OUTX', mask_bits))
c.op(tick, 'TM', a_block, link=('CATBLOCK', 'Z')); c.op(tick, 'TMX', cat_ids, link=('FINAL',))
c.op(tick, 'CQZ', [(rec, q), ...])
c.catlogical(tick, 'ZL', power=1)       # applied after the ops of that tick
c.detector([(coef, rec), ...], kind='Q'|'T', tags=('PS', ...))
c.rtdec(tick, kind, **args)             # executed after the ops of that tick
c.offline_block(...)                    # a factory, see Sec. 4.7
c.write(path, NoiseModel('SD6'|'SI1000', p, resonator='module'))
```

Ticks are absolute integers, so gadgets that run in parallel on disjoint qudits are placed at the same ticks. The noise
pass adds idles for every live qudit not acted on, and the SI1000 compiler rewrites ticks while keeping record handles,
detectors, links and RT decoders attached to the right ops.

## 9. Reporting rules

Every agent ends with a report: what was built, entry points, tests run and their results, known limits, and anything
in this spec that was wrong. Never claim a number you did not compute; mark estimates as estimates.
