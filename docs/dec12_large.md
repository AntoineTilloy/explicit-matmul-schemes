# December 2026: large sizes (n = 524,288 to 2.7 × 10^13)

All entries below compute square matrix multiplication exactly over Q, without commutativity. They come from three research tracks of December 2026, each checked by an independent verifier before integration: larger Ruzsa–Szemerédi sets for the Strassen-tensor (S_q) packets (track rs_corner), symmetry-quotient units of S_q packets (track wild_asymptotic), and a 120-row power-12 CW support (track cw_large). The objects are built by [checks/dec12_large/build_dec12_large.py](../checks/dec12_large/build_dec12_large.py); the build record is [checks/dec12_large/build.json](../checks/dec12_large/build.json) and the verification receipt [checks/dec12_large.json](../checks/dec12_large.json).

| n | previous rank | new rank | construction |
|---:|---:|---:|---|
| 524,288 | 3,553,475,611,226,568 | 3,426,890,305,183,713 | ⟨8;336⟩, 3 power-12 Pair-Schur packets on the 120-row support (q = 16) |
| 1,048,576 | 23,632,519,764,429,112 | 21,650,377,062,314,430 | ⟨16;2236⟩, 18 such packets + 76 leaves of size 65,536 |
| 8,388,608 | 5,840,735,512,742,068,224 | 5,204,923,958,729,694,208 | ⟨4;48⟩, one F21-quotient unit of the power-21 S_8 packet |
| 16,777,216 | 38,504,147,814,171,982,542 | 34,823,836,618,237,487,104 | ⟨8;336⟩, two Z7-quotient units + 24 leaves of size 2^21 |
| 240,619,650; 240,945,152 | 42,618,086,121,773,987,519,250 | 42,444,722,434,461,570,067,565 | LITA(42), 9 power-24 S_7 packets, padded from 42·7^8 |
| 528,108,169; 536,870,912 | 355,833,665,201,619,305,486,442 | 318,929,108,606,472,998,092,800 | ⟨32;14196⟩, 4 power-24 S_8 packets |
| 5,125,781,250 | 141,527,608,453,420,992,406,066,758 | 140,709,678,612,683,631,942,951,207 | LITA(30), 2 power-21 CW packets + 159 rebuilt leaves |
| 5,873,299,070; 5,905,580,032 | 218,462,923,665,918,232,159,736,019 | 174,404,567,472,119,647,874,056,192 | LITA(44), 3 power-27 S_8 packets |
| 8,053,063,680 | 468,523,431,475,285,365,452,988,598 | 406,961,896,519,605,624,865,030,144 | LITA(60), 7 power-27 S_8 packets |
| 10,847,773,692 | 999,890,642,088,501,413,992,105,581 | 999,771,863,764,525,176,292,185,069 | LITA(28), 1 pruned power-27 S_9 packet |
| 12,310,160,190 | 1,459,677,509,200,058,173,953,355,584 | 1,237,564,727,390,028,645,984,447,610 | LITA(44), 1 pruned power-30 S_7 packet, padded from 44·7^10 |
| 13,468,840,704; 13,947,137,604 | 1,999,777,625,038,419,124,331,158,713 | 1,999,532,761,836,534,411,962,432,202 | LITA(36), 2 pruned power-27 S_9 packets |
| 6,597,069,766,656 | 22,527,768,312,183,649,740,712,054,999,744,512 | 22,527,473,348,546,685,784,582,493,736,796,160 | LITA(96), 1 pruned power-36 S_8 packet |
| 27,113,235,502,176 | 999,989,287,389,515,119,218,241,063,598,638,155 | 999,983,337,566,999,269,151,749,376,754,559,926 | LITA(96), 1 pruned power-36 S_9 packet |

## Larger S_q packet supports

A power-N S_q packet, N = 3m, holds one independent ⟨q^m⟩ product per row, and a set of rows is a valid support exactly when each weight class t is a tripartite Ruzsa–Szemerédi (RS) set on the C(m,t) t-subsets of each kind ([construction.md](construction.md#strassen-tensor-s_q-packets)). The packet capacity is M(N) = Σ_t RS(C(m,t)).

The new RS sets come from zero-sum triples of equal-norm vectors.

- **Lemma A.** A linear triple system H on a set V with no triangle (three triples meeting pairwise in three distinct points) gives an RS set of 6|H| rows on V (all orderings of each triple).
- **Lemma B.** Let S be a set of vectors of equal norm, for example the roots of a simply-laced root system. Then the triples {a, b, c} ⊆ S with a + b + c = 0 form such a system, and every restriction to X_A × X_B × X_C is still an RS set. Proof: pairwise inner products −μ/2 force |a + b + c|² = 0, and the third vector is unique.
- New labels attached to antipodal pairs (a, −a) of a frame of orthogonal roots extend a cover. Every instance used here is certified by the exhaustive checker, not by this argument.

The witnesses used (E6, E7, E8, D_n covers, their sub-configurations, frame extensions and the Kneser system K(12,4)) give RS(28) ≥ 272, RS(56) ≥ 806, RS(70) ≥ 1328, RS(84) ≥ 1716, RS(126) ≥ 4032, RS(45) ≥ 612, RS(120) ≥ 3524, RS(210) ≥ 9578, RS(252) ≥ 14076, RS(220) ≥ 10681, RS(495) ≥ 34650, RS(792) ≥ 85770 and RS(924) ≥ 108729. Hence

```text
M(24) = 3,550     [1, 32, 272, 806, 1328, 806, 272, 32, 1]
M(27) = 12,314    [1, 36, 372, 1716, 4032, 4032, 1716, 372, 36, 1]
M(30) = 41,594    [1, 44, 612, 3524, 9578, 14076, 9578, 3524, 612, 44, 1]
M(36) = 373,359   [1, 60, 1153, 10681, 34650, 85770, 108729, 85770, 34650, 10681, 1153, 60, 1]
```

An outer scheme of size K with R_K products and P = ⌈R_K / M(N)⌉ packets gives R(K q^m) ≤ P (q+1)^N. The stored objects use the existing `zero-trimmed-v1` packets: the full packets keep every row, and the last packet (or a single packet) keeps the middle weight classes first ([construction.md](construction.md#strassen-tensor-s_q-packets)), which removes more identically-zero terms. For example, at 536,870,912 = 32 · 8^8 the size-32 explicit outer (14,196 products) uses 3 full packets and one packet of 3,546 rows: 318,929,108,606,472,998,092,800 < 4 · 9^24. At 13,947,137,604 two packets of 9,833 rows beat one full and one partial packet. The RS witnesses of the power-24, 27 and 30 supports are stored in [checks/dec12_large/rs_sets.json](../checks/dec12_large/rs_sets.json), with the convention of [checks/sq/rs_sets.json](../checks/sq/rs_sets.json); the power-36 rows are rebuilt from the track's witness files, whose SHA-256 digests are in the build record. As before, the rows themselves are the proof object and the checker does not use the RS sets.

Sizes 240,945,152 and 240,619,650 are now paddings of 242,121,642 = 42 · 7^8. Both remain strictly below exponent 2.7. With the new rank, the smallest size where this scheme crosses R^10 < n^27 is n = 240,256,665 (recorded in build.json; not a catalogue entry in this branch).

## Symmetry-quotient units of S_q packets

**Statement.** Let R be a valid power-N S_q packet support (N = 3m), and G a group of permutations of range(m) acting identically on the m coordinates of each kind. Suppose that G maps R onto itself and that no row is fixed by a non-identity element. Then the J = |R|/|G| row orbits give J independent ⟨q^m⟩ products. Their exact rank is the number of G-orbits of non-trimmed choice vectors:

```text
rank = (1/|G|) Σ_g Σ_{Q admissible, gQ = Q} q^{c(g) − c_Q(g)}          (Burnside)
untrimmed: (1/|G|) Σ_g (q+1)^{c(g)}
```

Here c(g) is the number of cycles of g on the N coordinates and c_Q(g) the number of those cycles inside the special mask Q. A mask Q is admissible when (Q_0 ∪ Q_2) ⊆ A_u, (Q_0 ∪ Q_1) ⊆ B_v and (Q_1 ∪ Q_2) ⊆ C_w for some rows u, v, w, which is the zero-trimming rule of `zero-trimmed-v1`.

**Proof.** All coordinates of one kind carry the same local decomposition of S, so permuting coordinates maps the term with choice vector s to the term g·s, with (g·s)_{g(i)} = s_i, and permutes the rows. Give the representative row r_h of each orbit an input pair (X_h, Y_h), give the rows g·r_h the transported inputs, and give all other rows zero. The total input is G-invariant, so u_s(x) v_s(y) is constant on each G-orbit O of terms and is computed once. No commutativity is used: u is applied to the left input and v to the right one. Since R is a valid support, the restricted tensor is the direct sum of the rows, so the output at r_h is

```text
X_h Y_h = Σ_O u_O(X) v_O(Y) Σ_{s ∈ O} w_s |_{r_h}.
```

Freeness makes the J input pairs independent. Trimming removes a G-invariant set of terms whose X, Y or Z factor vanishes on every row. The proof is that of the Z4-quotient units ([construction.md](construction.md#z4-quotient-packets)), applied to a local tensor that needs no correction terms.

**Coefficients.** For a unit term with representative s and a packet variable v at a representative row (the wiring of `CompactPacket.matrix_variable`), the input coefficient is Σ_{g ∈ G} u_s(g⁻¹v) = |Stab s| Σ_{s' ∈ O} u_{s'}(v), and likewise for V. The output coefficient is Σ_{s' ∈ O} w_{s'}(v). All coefficients are integers.

**Term order.** Terms are ordered first by the G-canonical special mask: the smallest integer in the G-orbit of Q, with masks in increasing order. For a canonical mask Q with stabilizer H, position j ∈ range(m) carries the letter s_j (q+1)² + s_{m+j} (q+1) + s_{2m+j}, so a term is a word of m letters, and the H-orbits of these words are ranked explicitly. An orbit is ranked by its smallest letter a, then by the H-canonical set P of positions carrying a, then recursively on the remaining positions under the stabilizer of P, with letters greater than a. Every count in this ranking is a Burnside sum. The ranking is exact and invertible (`rank_of`), and the checker tests the round trip.

**Units used.**

| support | |G| | rows | J | q | unit rank (trimmed) | untrimmed (q+1)^21-count |
|---|---:|---:|---:|---:|---:|---:|
| F21 = ⟨x+1, 2x⟩ on Z_7, classes t = 2..5 (147, 378, 378, 147) | 21 | 1,050 | 50 | 8 | 5,204,923,958,729,694,208 | (9^21 + 6·9^3 + 14·9^9)/21 |
| Z7 = ⟨x+1⟩ on Z_7, classes t = 1..6 (21, 147, 378, 378, 147, 21) | 7 | 1,092 | 156 | 8 | 15,615,237,518,694,585,344 | (9^21 + 6·9^3)/7 |

- 8,388,608 = 4 · 8^7 uses ⟨4;48⟩ on one F21 unit: 48 of its 50 products, with zero input on the other two.
- 16,777,216 = 8 · 8^7 uses ⟨8;336⟩ with two Z7 units (312 products) and 24 leaves of size 2^21. The leaf is ⟨8;336⟩ on one power-18 S_8 packet with 336 of its 364 rows, pruned and zero-trimmed, of rank 149,723,399,202,013,184. Strassen on the new size-2^20 entry gives 151,552,639,436,201,010, so the packet leaf is used. The research claim, with the catalogue leaf 7·R(2^20), was 35,200,738,357,813,261,504.

**Format.** Inside a `cw-mixed-square-v1` packet list, a unit is written `{"local_tensor": "strassen-completion-v1", "compression": "zero-trimmed-quotient-v1", "q", "m", "group", "rows", "rank"}`. `group` lists generators: permutations of range(m) applied to each kind. `rows` is the whole G-invariant support in stored order; the representative of each orbit is its first row. Unit product h is the h-th orbit. Readers must reject other compression values.

## The 120-row power-12 CW support

The balanced power-12 support `N12_120_A4reg` has 120 rows with a regular A4 symmetry, against 109 rows in the catalogue's support. It was found by this project on 2026-09-26 and not used until now. It passes the CW support audit. Its `pair-schur-v1` packet has rank 1,142,296,768,394,571 at q = 16 (the 109-row packet: 1,141,503,637,597,850), and is used through the existing packet path.

- 524,288 = 8 · 16^4: three packets cover all 336 products of ⟨8;336⟩, with no leaf.
- 1,048,576: 18 packets and 76 size-65,536 leaves under the explicit size-16 outer.
- 5,125,781,250 = 30 · 15^7: the same support appears at q = 20 and q = 10 in the leaf tree, together with zero-trimmed power-21 S_9 packets (the 1,124-row November support, stored here as an input file) and Z4(15) units:
  LITA(30) × (2 P21cw(15) + 159 [LITA(36) × (17 S21(9) + 558 [LITA(30) × (99 P120(20) + 9 [⟨16⟩ × (18 P120(10) + 76 [⟨3;23⟩ × (3 Z4(15) + 2 R(3456)|3375)])])])]).

## Verification

`cwschemes verify <n>` runs the existing S_q, CW, Z4 and composition checks on every packet reachable from the entry. For quotient units it also checks the following (`sq_quotient.check` and `end_to_end`):

- **Support.** The S_q audit of the whole support. The support is invariant under every group element, the group acts freely on the rows, and there are exactly J = |R|/|G| orbits.
- **Trimming.** The downset tables are rebuilt independently, by enumerating the subsets of every row mask. Randomly drawn masks are classified both by the tables and by a direct scan of the rows.
- **Counts.** An independent Burnside computation over all admissible masks gives the unit rank. It must equal the end of the orbit index and be at most the untrimmed Burnside count.
- **Orbit index.** For random terms, `rank_of(unrank(t)) = t`, also after moving the representative by a random group element, and every unranked term is admissible.
- **Exact unit entries.** At sampled entries (valid entries, a changed contracted label, random product triples), the unit tensor equals the trimmed packet tensor summed over the transported inputs, Σ_{g1,g2} T(g1 x, g2 y, z). This is evaluated exactly over Q with the coordinate-wise factorisation of the packet sum.
- **Complete check at q = 1.** The same support and group at q = 1 give a unit with 19,953 (F21) or 59,852 (Z7) terms. Every coefficient is built through the unit's own reader, the whole tensor is contracted exactly, and it must equal J independent 1 × 1 products. Its exactness bound is recorded.

`tests/test_dec12_large.py` adds complete tensors at q = 2 for Z3 and S3 units at m = 3, including terms with non-trivial stabilizers. The counts agree with the independent verifier's own enumeration (4,208 and 2,260 terms). The test file also covers a complete composed square with a partly used unit, rejection of non-invariant, non-free and tampered units, and the catalogue ranks.

Validity at the entries' q rests on the uniform local identity, the q-independent support and group checks and the statement above, as for the S_q packets. No target tensor of these sizes is expanded.

## Provenance

- RS sets and capacities: track rs_corner. Its witnesses were re-checked by an exhaustive checker, and the verifier built the actual supports at N = 24, 27 and 30 and found no cross triple. The build re-checks every witness as an RS set, audits every support with the package audit, and enumerates cross triples independently for N ≤ 30.
- Quotient units: track wild_asymptotic, with supports `supp_F21_v3.json` and `supp_Z7_v2.json`. An independent verifier re-proved the lemma, re-counted the orbits, and evaluated the complete quotient algorithm at q = 1 on these supports and at q ≤ 3 on small supports, including S3. The orbit index and the coefficient reader are new in this release, and are checked as described above.
- 120-row support and the 5,125,781,250 tree: track cw_large. The verifier recomputed every packet rank with the engine classes.
- Entries 10,847,773,692, 13,468,840,704, 13,947,137,604, 6,597,069,766,656 and 27,113,235,502,176 are re-priced on the larger supports with the same outers.
