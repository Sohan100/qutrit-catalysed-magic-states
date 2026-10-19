# codes/ : catalyst codes for protosim (agent G2)

| file | what it is |
|---|---|
| `qsurf.py` | qutrit rotated surface codes with `d_X x d_Z` data: geometry, checks, logicals, syndrome schedule, verification, writer (`python3 qsurf.py 3x3 5x5 ...`) |
| `qsurf_<dX>x<dZ>.json` | one code each, a one-entry list in the `thresh/codes/codes.json` schema plus `geometry`, `checks_passed`, minimum-weight logical supports. Written: 3x3, 5x3, 3x5, 5x5, 7x3, 7x5, 7x7, 9x3, 9x5 |
| `codetools.py` | GF(3) linear algebra, `load_code`, `check_code`, `contains_logical_support`, `min_weight_logicals`, `propose_groups` (works for every code, not only qsurf) |
| `steane_logicals.json` | minimum-weight logical supports of `colour_7_1_3`, `golay_11_1_5`, `qr_19_1_6` (the codes themselves stay in `thresh/codes/codes.json`) |

`load_code(name)` looks in `protosim/codes/*.json` first and then in `thresh/codes/codes.json`, and returns the
entry with `_path` set to its file. The Steane catalysts use the thresh entries, whose `z_L` is already scaled so
that `x_L . z_L = 1`.

## qsurf geometry (`qsurf_<dX>x<dZ>`)

The layout is `thresh/circuits/surface.py` with `n_r = d_Z` rows and `n_c = d_X` columns.

* Data `(r, c)` at position `q = r*n_c + c` (code order), coordinate `(x, y) = (c, r)`, row 0 on top.
* Plaquette `(i, j)` covers NW `(i,j)`, NE `(i,j+1)`, SW `(i+1,j)`, SE `(i+1,j+1)`. It is X type if `i+j` is even
  and Z type if odd. Weight-2 Z plaquettes sit on the top and bottom rows, weight-2 X plaquettes on the left and
  right columns. The ancilla of `(i, j)` sits at `(j+0.5, i+0.5)`.
* X checks are `X` on the plaquette. Z checks are `Z^h` with `h_q = (-1)^(r+c)`, stored as 1 or 2.
  `geometry.h` lists the signs per position.
* `X_L = X` on row 0 (weight `d_X`), `Z_L = Z^h` on column 0 (weight `d_Z`), `x_L . z_L = 1`. X strings end on
  the left and right boundaries, Z strings on the top and bottom ones.
* `geometry.checks[i]`: type, row in `HX` or `HZ`, plaquette, support (positions), coefficients, ancilla
  coordinate and its schedule. `geometry.schedule.ticks[k]` lists the four gate ticks of a cycle: Z checks use
  `TSUM` (h = +1) or `TSUMI` (h = -1) from data to ancilla in the order NW, NE, SW, SE, X checks `TSUM` from
  ancilla to data in the order NW, SW, NE, SE (thresh schedule, hooks perpendicular to the logical they could
  damage). Every data qutrit appears at most once per tick (checked).

Checks run for every file at build time (`checks_passed`): full-rank `H_X`, `H_Z`, commutation, `k = 1`,
`x_L . z_L = 1`, nontrivial logicals, non-factoring, and invariance under `C^n`. Distances come from enumerating
boundary-to-boundary paths in the check graph (a minimum-weight logical of a surface code is a simple path, since
a Y junction or a second cycle only adds weight). Where `ker H` has dimension at most 14 the result is checked
against exhaustive enumeration of `ker H` (all supports identical): 3x3, 5x3, 3x5, 5x5, 7x3, and the X type of 9x3.

Non-factoring is tested exactly: the algebra `{a : a o row(H_X) in row(H_X), a o row(H_Z) in row(H_Z)}` is the
kernel of the linear system `N diag(h) a = 0` (N a basis of `ker H`, h every check row), and it has dimension 1
(the constants) for every code here. By Randriambololona (doc Lemma A) only `s = +-1` then preserve the code.

| code | n | rX | rZ | dX | dZ | min-weight supports X / Z | non-factoring | LUT covering radius X / Z | 3 groups (sizes) |
|---|---|---|---|---|---|---|---|---|---|
| qsurf_3x3 | 9 | 4 | 4 | 3 | 3 | 8 / 8 | yes | 3 / 3 | 3, 3, 3 |
| qsurf_5x3 | 15 | 6 | 8 | 5 | 3 | 21 / 16 | yes | 6 / 4 | 5, 5, 5 |
| qsurf_3x5 | 15 | 8 | 6 | 3 | 5 | 16 / 21 | yes | 4 / 6 | 5, 5, 5 |
| qsurf_5x5 | 25 | 12 | 12 | 5 | 5 | 52 / 52 | yes | 8 / 8 | 9, 8, 8 |
| qsurf_7x3 | 21 | 8 | 12 | 7 | 3 | 55 / 24 | yes | 8 / 6 | 7, 7, 7 |
| qsurf_7x5 | 35 | 16 | 18 | 7 | 5 | 169 / 84 | yes | no table | 12, 12, 11 |
| qsurf_7x7 | 49 | 24 | 24 | 7 | 7 | 296 / 296 | yes | no table | 17, 16, 16 |
| qsurf_9x3 | 27 | 10 | 16 | 9 | 3 | 144 / 32 | yes | no table | 9, 9, 9 |
| qsurf_9x5 | 45 | 20 | 24 | 9 | 5 | 549 / 116 | yes | no table | 15, 15, 15 |
| colour_7_1_3 | 7 | 3 | 3 | 3 | 3 | 6 / 6 | yes | 2 / 2 | 3, 2, 2 |
| golay_11_1_5 | 11 | 5 | 5 | 5 | 5 | 66 / 66 | yes | 2 / 2 | 4, 4, 3 |
| qr_19_1_6 | 19 | 9 | 9 | 6 | 6 | 42 / 42 | yes | 5 / 5 | 7, 6, 6 |

The lookup tables live in `../gadgets/luts/` (see `../gadgets/README_catalyst.md`). Codes with `r > 13` get
sparse tables on demand.

## Logical supports and the `seq:m` rule (spec Sec. 7.2)

`contains_logical_support(code, S)` is True iff the set `S` contains the support of a nontrivial logical of X type,
Z type or mixed type. It is a rank test: an X-type logical supported in `S` exists iff `z_L[S]` is not in the row
space of `H_Z[:, S]`, because `ker H_Z = row H_X + span x_L` and `(ker A)^perp = row A`. The Z type is the same with
`H_X` and `x_L`. A mixed logical `X(a)Z(b)` is nontrivial iff `X(a)` or `Z(b)` is, so it adds nothing. The test
agrees with exhaustive enumeration of all logicals on every code where that is feasible.

`propose_groups(code, m, seed=0)` returns a partition of the positions into `m` groups of balanced size (sizes
differ by at most 1, so a sequential layer takes `ceil(n/m)` ticks), none of which contains a logical support. It
uses consecutive positions when every group is smaller than `min(d_X, d_Z)`, then geometric colourings
`(a r + b c) mod m` for qsurf, then a seeded local search. Every group it returns passes the rank test. For the
table above the groups were also checked by enumerating all logicals where `ker H` has dimension at most 14.

**m = 1 and m = 2 are impossible for every code with k >= 1.** By the cleaning lemma, if a set contains no logical
support, its complement contains supports of both logical types. So any partition into two groups has a bad group.
`propose_groups` raises `ValueError` for `m < 3`. The smallest valid `m` is 3 for every code here.

## Rebuild

```
python3 qsurf.py 3x3 5x3 3x5 5x5 7x3 7x5 7x7 9x3 9x5      # about 3 s
python3 ../gadgets/luts.py                                  # dense lookup tables, about 20 s
```
