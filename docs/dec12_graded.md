# Certified interpolation node counts for graded CW packets (December 12)

This note extends [graded_cw.md](graded_cw.md). The graded packets there use
`3td + 1` interpolation nodes, where `d` is the largest grade of a surviving
puzzle triple. That count is valid but crude. For packets that keep all
balanced row tuples, a stored rational certificate gives a smaller exact
bound on the total grade. The engine re-derives the certificate from the
puzzle rows and potentials each time the entry is loaded. This lowers the
two existing graded entries and gives a new graded construction on the
`(23, 7)` puzzle, which is strictly below exponent 2.65 at a much smaller size.

## Statement

Fix a puzzle of width `w`, integer potentials `p_0, p_1, p_2`, and the
`full_balanced_interpolation` packet. It has `t` components in each cyclic
orientation and keeps every balanced row tuple. In orientation `o`, the
mode-`h` zero mask of a row is the set of positions holding the letter
`((h + o) mod 3) + 1`. A component triple `(i, j, k)` survives when its three
masks have equal pairwise intersections. Its grade is
`p_o[i] + p_{o+1}[j] + p_{o+2}[k]`, with indices mod 3. Put

```
delta_h(r) = (number of letters ((h + o) mod 3) + 1 in row r) - w/3.
```

A selected tuple is balanced: in each mode it has exactly `wt` zeros. So the
deltas of its `3t` components sum to zero in every mode. For any rational
3-vectors `lam`, `mu`, `nu`, the total grade of a surviving block triple
`(U, V, W)` therefore equals

```
sum over components c of [ g_c - lam . delta(i_c) - mu . delta(j_c) - nu . delta(k_c) ]
    <= t (b_0 + b_1 + b_2),
b_o = max of the bracket over all surviving orientation-o component triples (diagonal included).
```

The existing grading replay shows that each component has grade 0 on the
diagonal and at least 1 off it. A surviving off-diagonal block triple thus
has total grade between 1 and `D' = floor(t (b_0 + b_1 + b_2))`. The engine's
weights `(-1)^(j-1) binomial(E, j)` at the nodes `j = 1, ..., E` cancel every
grade from 1 to `E - 1` and keep grade 0. So `E = D' + 1` nodes give the same
exact direct sum, and the packet costs

```
P = (D' + 1) (q + 1)^(3wt)        instead of        (3td + 1) (q + 1)^(3wt).
```

This argument uses balance. The engine accepts a certificate only for the
`full_balanced_interpolation` family.

## Stored certificate and replay

The packet section of the proof object can carry an optional field:

```
"degree_certificate": {
  "kind": "balanced-shape-multipliers-v1",
  "multipliers": {"lam": [...], "mu": [...], "nu": [...]},   # exact rationals, "p/q" strings
  "orientation_bounds": [b_0, b_1, b_2],                       # exact rationals
  "total_grade_bound": D'
}
```

`graded_packet_core.certify_total_grade` does the following:

1. It replays the grading (`replay_grading`).
2. It enumerates every surviving component triple in each of the three
   orientations.
3. It computes each `b_o` exactly with `Fraction` and requires equality with
   the stored values.
4. It computes `D'` and requires equality with the stored bound and `D' <= 3td`.

The packet then uses `E = D' + 1` nodes. Without the field, nothing changes:
`E = 3td + 1`, as before. The `expected.interpolation_factor` and
`expected.rank` fields of the object must match the replayed values.

## Entries

**(14,6) puzzle (C1).** This is the catalogue's existing graded packet: 14
rows, width 6, degree-203 potentials, `t = 11`, `q = 6`. The certificate is
`lam = (-152/5, 17/5, 0)`, `mu = (0, -152/5, 17/5)`, `nu = (0, -17/5, -169/5)`.
There are 535 surviving triples per orientation, and `b_o = 478/5` in all three
orientations. So `D' = floor(33 * 478/5) = 3154` and `E = 3155`, instead of
`6700`. The outer scheme, the capacity and the three packets are unchanged:

```
n = 96 * 9^12 * 6^66 = 61824963926467154607577478621859448520988554355302234359653728256
R = 3 * 3155 * 7^198            (was 3 * 6700 * 7^198; ratio 0.470896)
log_n R = 2.643964428           (was 2.649012577)
```

The companion padded entry follows the convention of graded_cw.md. It is the
smallest size `c` with `R^20 < c^53`, which moves down with the lower rank:

```
c = 44014643168028352270054649864027318833587914968077400825329748254   (was 58481954604699954390651197457640736657662025144749186797412271422)
```

**(23,7) puzzle (C2).** This is a new entry. It uses the 23-row, width-7
Anderson–Le puzzle (rows as in `checks/graded/grading/al_puzzles.py`) with the
degree-1056 integer potentials of the November grading run, which are stored
in the proof object. The packet has `t = 9` and `q = 6`. The capacity is
34439671351676133332304256262246582, recomputed by the engine's dynamic
program. The certificate is `lam = (0, 109, 379/3)`, `mu = (379/3, 0, 109)`,
`nu = (109, 379/3, 0)`. There are 1775 surviving triples per orientation, and
`b_o = 641` in each. So `D' = 27 * 641 = 17307` and `E = 17308`, instead of
`28513`.

The outer scheme has side `138 * 8^12`. It is the current LITA(138) scheme
(934,011 calls) served by the zero-trimmed power-36 `S_8` packet of the
catalogue entry `6597069766656`. That packet has 323,156 rows and rank
22527768312183649740712054999744512. The outer uses three copies of it, and
only the last copy is partially filled (287,699 calls). The outer rank is
`3 * 22527768312183649740712054999744512`, and two graded packets cover it:

```
n = 138 * 8^12 * 6^63 = 100112361183118554288120594598685905958912145767184767373017088
R = 2 * 17308 * 7^189
log_n R = 2.649379263
c = 96819914811227532080841019732136683281618700090492637004359062   (smallest c with R^20 < c^53)
```

The padded size is about `9.68e61`. That is 604 times smaller than the
smallest strict sub-2.65 size of the previous release (`5.85e64`). With the
crude `28513` nodes, this recipe would not be below 2.65 at all, so the
certificate is essential here.

The outer is stored inside the graded proof object as a `mixed_square` base.
It contains the LITA(138) recipe (an `exact-rectangular-recipe-v1` node with
operation `lita_current`) and the classical leaf of side `8^12`. It also holds
three references `{proof, index}` to packet 0 of the hash-checked proof object
`176636ee…`, which is the root of entry `6597069766656`; the packet rows are not
copied. On load, `graded_square.ReferencedMixedOuter` resolves the references,
checks the `S_q` local identity exactly at `q = 8`, and rebuilds the outer with
`general_square.MixedSquare`. That rebuild replays the LITA rank, the support
audit and trimmed rank of every packet, the covered calls and the leaf charge.
The stored side, rank and per-packet usage must match.

## Checks

- `python -m cwschemes verify N` for the four entries replays the following:
  the grading, the degree certificate, the balanced capacity, the packet and
  outer counts (for C2, including the full mixed outer rebuild) and the strict
  threshold. As before, it does not expand the enormous square tensor.
- `tests/test_dec12_graded.py`:
  - End-to-end test on the `(5, 4)` puzzle (degree 18, `t = 1`, `q = 1`) with
    the engine's own `GradedPacket.coefficient`. The certificate gives 18 nodes
    instead of 55. The direct-sum identity holds exactly at 18 nodes, modulo
    three primes, over all slot triples. The exact maximal total grade (found by
    brute force) is 3: the identity holds with 4 nodes and fails with 3.
  - Corrupted multipliers, bounds or potentials are rejected, and so is a
    certificate on a family other than `full_balanced_interpolation`.
  - Without the certificate, the C1 object reverts to `3 * 6700 * 7^198`.
  - The C1 and C2 counts, the crop minimality `(c - 1)^53 <= R^20`, and the
    C2 outer structure are checked, and corrupted C2 outers are rejected.
- `checks/dec12_graded_build.py` builds the four proof objects and replays
  them through the engine before writing anything.

## Provenance

The sharper bound was found by the cw_large track of the December 12 round
(claims C1 and C2). Its own exact checkers are `check_graded_degree.py` and
`check_cross265.py`, and it also gave a CP-SAT computation of the exact optima.
An independent Opus verifier rewrote the following from scratch and found
both claims valid:

- the enumeration of surviving triples and the certificate check, with exact
  Fractions;
- the capacity count;
- the LITA(138) and packet arithmetic;
- the `q = 1` end-to-end test on the `(5, 4)` puzzle.

The verifier's CP-SAT maxima, 3149 for (14,6) and 17273 for (23,7), are not
exactly certified, so they are not used. The ranks above rest only on the
replayed multiplier certificates. The receipt is `checks/dec12_graded.json`.
