# Explicit matrix multiplication schemes

This is the result of an auto-research experiment with Opus 5.5 and GPT6 Astra, aimed at finding explicit fast matrix multiplication algorithms. The objective was to see if insights from the record asymptotic constructions, which use the Coppersmith-Winograd tensor but give galactic algorithms, could be brought down to explicit algorithms with decent exponents. In a nutshell, it is difficult to do much better than Strassen, but one can improve on the state of the art. Most remarkably, to get an exponent below $2.7, i.e. a matmul algo with $\leq n^{2.7}$ multiplications, requires "only" slightly more than $n\geq 5.10^8$, which is not yet completely galactic. I am still hopeful the exponent can be brought down with more grind.

The auto-research loop ran for a few days, with fairly rare pointers from me. Everything in this repo, apart from the beginning of this README, has been written by Opus 5.5 and GPT6 Astra. Please fork and improve!

Most schemes use Coppersmith–Winograd (CW) tensor restrictions, rational compression and composition with published algorithms. Every coefficient is accessible as an exact rational number.

Between sizes 1,024 and 65,536, the best entries now come from second-order regular-orbit CW packets: a Γ-invariant packet with one multiplication per group orbit, for Γ = A₄ (power 6, computing ⟨4q²⟩) or S₃ × S₃ (power 9, computing ⟨2q³⟩). Size **1,024** needs **174,356,590** multiplications (effective exponent **2.737747**; the November Z4 entry needed 198,674,072), size **9,826** needs **68,616,517,500** (exponent **2.714280**) and size **65,536** needs **13,298,526,769,110**. An eight-product Z4 unit on a 32-row support gives **16,384** (**291,745,663,488**), **10,976** and **32,768**. The Z4-quotient packet with coordinate-8 refinement and gauged Strassen cancellations is still used inside mixed outer schemes ([Z4-quotient schemes](#z4-quotient-schemes-sizes-1024-to-65536)). Pair-Schur recursive CW leaves and a 120-row power-12 CW support lower the medium-large CW towers, e.g. **524,288** (exponent **2.716096**) and **1,048,576** (**2.713001**).

Strassen-tensor packets (`S_q` packets) with stronger tripartite Ruzsa–Szemerédi supports, exact zero-factor trimming (`zero-trimmed-v1`), middle-weight boundary pruning and, since December, symmetry-quotient units further improve the large regime. Size **8,388,608** now needs **5,204,923,958,729,694,208** multiplications (one F21-quotient unit of a power-21 S₈ packet under ⟨4;48⟩; exponent **2.703243**). Size **12,310,160,190** reaches **2.685021** in one pruned power-30 S₇ packet, and a single power-36 packet reaches **2.679754** at size **6,597,069,766,656** (96 · 8¹²) and **2.679931** at **27,113,235,502,176** (96 · 9¹²), the two lowest exponents below 10⁶¹. Graded CW packets with certified interpolation node counts lower the strict sub-2.65 crossing by about **604×** to **≈ 9.68 × 10⁶¹** (natural **≈ 1.00 × 10⁶²**, exponent **2.649379**), and the natural width-6 graded entry at **≈ 6.18 × 10⁶⁴** to exponent **2.643964**. See [Strassen-tensor packets](#strassen-tensor-packets-sizes-8388608-to-27113235502176) and [December 2026 additions](#december-2026-additions).

![Effective exponents of our saved schemes: detail and wider size range](figures/exponents.svg)

The panels show small sizes (through 16,384), medium sizes (through 10¹⁴),
and large sizes (the full catalogue).
All use logarithmic size axes. The main figure contains only rational schemes
valid over R and C; characteristic-two results remain separate.

The exponent of a finite scheme is **logₙ R**, where R counts bilinear scalar multiplications. Additions and multiplications by fixed constants are excluded. These are algebraic reference constructions; the counts do not establish a practical speedup over numerical matrix multiplication libraries.

## Quick start

Requires Python 3.11 or newer. From a checkout:

```bash
python -m pip install .
cwschemes info 16384
```

```python
import cwschemes

s = cwschemes.load(16384)
assert s.n == 16384
assert s.rank == 291745663488
u = s.coefficient("U", term=0, row=0, col=0)  # fractions.Fraction
print(u)
```

No search needs to be rerun. All required scheme data is included, compressed and hash-checked. Resources are unpacked on demand into `~/.cache/cwschemes`; set `CWSCHEMES_CACHE` to choose another directory. The full coefficient arrays are never allocated. For the enormous graded entries, coefficients have an explicit finite slot-sum definition, whose evaluation is generally computationally prohibitive. Their default coefficient query guard prevents accidentally starting such a sum; see [coefficient access](docs/graded_cw.md#ordered-blocks-and-coefficient-access).

First use of a construction can take minutes to build exact intermediate tables. Subsequent queries reuse those tables. See the [release checks](checks/summary.json) for measured verification results.

## Catalogue

| Square size | Multiplications | Effective exponent |
|---:|---:|---:|
| [14](schemes/14.json) | 1,593 | 2.793942453 |
| [16](schemes/16.json) | 2,236 | 2.781676118 |
| [32](schemes/32.json) | 14,196 | 2.758639372 |
| [81](schemes/81.json) | 195,252 | 2.772144103 |
| [488](schemes/488.json) | 26,771,008 | 2.762836616 |
| [686](schemes/686.json) | 70,074,681 | 2.766101760 |
| [844](schemes/844.json) | 122,067,978 | 2.763382231 |
| [1,024](schemes/1024.json) | 174,356,590 | 2.737746565 |
| [2,048](schemes/2048.json) | 1,220,496,130 | 2.744074598 |
| [8,192](schemes/8192.json) | 41,980,312,822 | 2.714537990 |
| [9,826](schemes/9826.json) | 68,616,517,500 | 2.714280070 |
| [16,384](schemes/16384.json) | 291,745,663,488 | 2.720422875 |
| [65,536](schemes/65536.json) | 13,298,526,769,110 | 2.724770729 |
| [524,288](schemes/524288.json) | 3,426,890,305,183,713 | 2.716095865 |
| [8,388,608](schemes/8388608.json) | 5,204,923,958,729,694,208 | 2.703242730 |
| [240,256,665](schemes/240256665.json) | 42,444,722,434,461,570,067,565 | < 2.7, exactly checked |
| [240,619,650](schemes/240619650.json) | 42,444,722,434,461,570,067,565 | 2.699788787 |
| [536,870,912](schemes/536870912.json) | 318,929,108,606,472,998,092,800 | 2.692330412 |
| [10,847,773,692](schemes/10847773692.json) | 999,771,863,764,525,176,292,185,069 | 2.690481763 |
| [12,310,160,190](schemes/12310160190.json) | 1,237,564,727,390,028,645,984,447,610 | 2.685020800 |
| [13,947,137,604](schemes/13947137604.json) | 1,999,532,761,836,534,411,962,432,202 | 2.691208898 |
| [6,597,069,766,656](schemes/6597069766656.json) | 22,527,473,348,546,685,784,582,493,736,796,160 | 2.679754402 |
| [27,113,235,502,176](schemes/27113235502176.json) | 999,983,337,566,999,269,151,749,376,754,559,926 | 2.679930527 |
| [≈ 9.68 × 10⁶¹ (cropped)](docs/dec12_graded.md) | ≈ 1.83 × 10¹⁶⁴ | < 2.65, exactly checked |
| [≈ 1.00 × 10⁶²](docs/dec12_graded.md) | ≈ 1.83 × 10¹⁶⁴ | 2.649379263 |
| [≈ 6.18 × 10⁶⁴](docs/graded_cw.md) | 3 · 3,155 · 7¹⁹⁸ | 2.643964428 |

See [catalogue.json](catalogue.json) for all 323 sizes, or run `cwschemes list`.

Below size 1,024, extending the canonical rectangular closure from dimension 256
to **1,024** — together with generalized uneven block substitution into sparse
exact schemes (`⟨3⟩:23`, `⟨4⟩:48`, `⟨5⟩:93`, `⟨6⟩:153`, `⟨14⟩:1593`, `⟨16⟩:2236`),
dynamic serendipitous block products, unbounded odd LITA (`N ≥ 9`), and 19
CRT-certified rational rectangular primitives — improved **217 square counts at
sizes 81–1,010** in November (166 by more than one product), including 17 previous
catalogue entries; size **844** fell from **125,566,678** to **122,067,978**
(**2.79%**). See [rectangular.md](docs/rectangular.md) and
[extended_rectangular.md](docs/extended_rectangular.md). In December, a rectangular
family obtained by restricting odd LITA, used as closure primitives, and the
second-order A₄ and S₃ × S₃ packets with their paddings, borderings and Strassen
doublings lower **183** of the entries between 81 and 1,010 and add sizes 65, 69,
73, 77 and the packet sizes 256, 324, …, 968. Size **81** falls from 200,124 to
**195,252** (**2.43%**), **488** from 28,101,649 to **26,771,008** (**4.74%**, four
borderings of the A₄ packet at 484), and re-closing the remainder blocks of
**686** with the new primitives lowers it from 70,079,906 to **70,074,681**. See
[dec12_small.md](docs/dec12_small.md) and [dec12_mid.md](docs/dec12_mid.md).

![Verified improvements over R and C through size 1,024](figures/small1024.svg)

The first sub-2.7 size **in this catalogue** is now **240,256,665**, padded from a natural size-242,121,642 (42 · 7⁸) S_q packet construction: the current LITA size-42 outer scheme (30,251 calls) in 8 full and 1 boundary-pruned zero-trimmed power-24 S₇ packets of a 3,550-row Ruzsa–Szemerédi support. Its rank R = 42,444,722,434,461,570,067,565 satisfies

```text
240,256,664^27 <= R^10 < 240,256,665^27.
```

This is the strict threshold for this particular scheme, 0.15% below the November threshold of 240,619,650 (rank 42,618,086,121,773,987,519,250, from the explicit size-32 outer, 9 power-18 CW packets at q = 14 and 75 recursive size-7,529,536 leaves). The sizes 240,619,650 and 240,945,152 are kept as paddings of the same S_q scheme. A sub-2.7 construction at size 1,024 remains open.

## December 2026 additions

The December update lowers 229 existing entries, adds 19 sizes and drops one (the cropped width-6 graded size, replaced by a smaller cropped size of the same packet): 323 entries in all. Each new primitive is an exact rational object that `cwschemes verify` re-checks; the per-entry tables, recipes and verification commands are in the four receipts `checks/dec12_*.json` and in [checks/dec12_final.json](checks/dec12_final.json).

- **Rectangular LITA family.** Restricting the odd LITA scheme on each leg gives exact rational schemes for ⟨2D+t_I, 2D+t_J, 2D+t_K⟩, t ∈ {−1, 0, 1}; as primitives of the rectangular closure they give 97 of the lowered entries between 81 and 686 and add sizes 65, 69, 73 and 77. See [dec12_small.md](docs/dec12_small.md).
- **Second-order A₄ and S₃ × S₃ packets.** Regular-orbit CW packets with zero-sum completion, sign functionals on a sheet space and Möbius corrections, with one multiplication per group orbit: A₄ at power 6 computes ⟨4q²⟩, S₃ × S₃ at power 9 computes ⟨2q³⟩. With padding, bordering and Strassen doubling, these packets and the eight-product unit below give 113 lowered entries from 253 to 65,536 (including 1,024, 9,826 and 65,536) and the new packet sizes 256, 324, …, 1,444. See [dec12_mid.md](docs/dec12_mid.md).
- **Eight-product Z4 unit.** A 32-row Z4-invariant power-9 support with 8 row orbits gives the units used at 10,976, 16,384 and 32,768. See [dec12_mid.md](docs/dec12_mid.md).
- **S_q symmetry quotients and larger RS supports.** F21- and Z7-invariant power-21 S_q supports give quotient units (8,388,608 and 16,777,216); new Ruzsa–Szemerédi sets give larger S_q supports at powers 24, 27, 30 and 36, which lower the entries from 240,619,650 to 2.7 × 10¹³ and move the first sub-2.7 size to 240,256,665. See [dec12_large.md](docs/dec12_large.md).
- **120-row power-12 CW support.** A balanced power-12 support with 120 rows and regular A₄ symmetry, used through the existing Pair-Schur packets, gives 524,288, 1,048,576 and the inner levels of 5,125,781,250. See [dec12_large.md](docs/dec12_large.md).
- **Balanced-shape graded node counts.** For graded packets that keep all balanced row tuples, a stored rational multiplier certificate bounds the total grade, so fewer interpolation nodes are needed (3,155 instead of 6,700 for the width-6 packet). This lowers the existing graded entries and gives a new (23, 7) graded construction whose cropped size ≈ 9.68 × 10⁶¹ is strictly below 2.65. See [dec12_graded.md](docs/dec12_graded.md).

The ranks are what the engine certifies; they are not claimed to be optimal, and the caveats above about practical speed apply unchanged.

## Strassen-tensor packets (sizes 8,388,608 to 27,113,235,502,176)

These entries (`cw-mixed-square-v1` packets with `"local_tensor": "strassen-completion-v1"`) replace the CW local tensor by Strassen's tensor Str_q = Σₜ (x₀yₜzₜ + xₜy₀zₜ), t = 1, …, q.

- **Local completion.** S(a,b,c) = Σₜ (a₀+aₜ)(b₀+bₜ)cₜ − a₀b₀ Σₜ cₜ has rank q+1 and integer coefficients. It equals Str_q + Σₜ aₜbₜcₜ, so its only error lies on the all-positive block.
- **Packet and zero trimming.** Coordinate i of a power-N packet (N = 3m) carries S(x,y,z), S(y,z,x) or S(z,x,y) for i // m = 0, 1, 2. Each row is a zero-mask partition (A,B,C) with m coordinates per letter and only the two letters its kind allows. The packet is a direct sum of ⟨q^m⟩ products with **no corrections**. With `"compression": "zero-trimmed-v1"`, local digit q terms whose special-choice masks fail the 2D row-mask downset conditions have an identically zero factor over Q and are omitted; when an outer scheme uses fewer than M rows, keeping middle-weight classes `t ≈ m/2` prunes extreme corners and removes up to 118× more zero terms.
- **Supports.** The support condition is a tripartite Ruzsa–Szemerédi (RS) condition in each weight class, so the row count is Σₜ RS(C(m,t)). Rebuilt supports give **364** rows at power 18 (classes 1, 18, 90, 146, 90, 18, 1); the December supports, built from zero-sum triples of equal-norm vectors, give **3,550** rows at power 24, **12,314** at power 27, **41,594** at power 30 and **373,359** at power 36 (November: 10,172 and 329,690 at powers 27 and 36).
- **Quotient units.** A power-21 support invariant under a group acting freely on its rows (F21 or Z7) gives one multiplication per orbit (`zero-trimmed-quotient-v1`): one F21-quotient unit under ⟨4;48⟩ gives `8,388,608`, two Z7-quotient units under ⟨8;336⟩ give `16,777,216`.
- **Sizes.** Explicit size 32 (14,196 calls) fills 3 full and 1 boundary-pruned power-24 S₈ packets (`536,870,912`, padded `528,108,169`); current LITA size 42 (30,251 calls) fills 9 power-24 S₇ packets (natural size 242,121,642, served padded at `240,256,665`, `240,619,650` and `240,945,152`). LITA size 28 (9,846 calls) fits in 1 pruned power-27 S₉ packet (`10,847,773,692`); size 36 (19,666 calls) in 2 pruned power-27 S₉ packets of 9,833 rows (`13,947,137,604` and padded `13,468,840,704`); size 44 in 1 pruned power-30 S₇ packet (`12,310,160,190`, padded from 44 · 7¹⁰); size 96 (323,156 calls) in 1 pruned power-36 S₈ or S₉ packet (`6,597,069,766,656` and `27,113,235,502,176`). In November, `8,388,608` used 39 zero-trimmed power-18 S₈ packets of 364 rows (rank 5,840,735,512,742,068,224); that object is still bundled and tested. See [dec12_large.md](docs/dec12_large.md).

The asymptotic ancestor is Strassen's laser-method analysis with Salem–Spencer sets (*J. reine angew. Math.* 375/376, 1987). `cwschemes verify <n>` audits the support, replays the exact local identity and zero-trimming count, and checks sampled exact packet entries; see [the construction](docs/construction.md#strassen-tensor-s_q-packets) and [verification scope](docs/verification.md#strassen-tensor-s_q-packets).

## Z4-quotient schemes (sizes 1,024 to 65,536)

These constructions (`cw-z4-gauged-square-v1`, or `z4-quotient-v1` units inside a mixed outer scheme) share one 28-row power-9 CW support invariant under Z4, with separate exact finite-q relation witnesses for every q in `{3, 8, 9, …, 20}`.

- **Packet and coordinate-8 refinement.** The 28 rows form 7 free Z4-orbits, with Möbius corrections on 36 sunflower kernels. Coordinate 8 is fixed by Z4; splitting its ordinary labels into `{1}` and centered `{2, …, q}` preserves Z4 equivariance while exposing additional pair-(0, 2) output-mode relations (`1,883` kept refined patterns from `2,311` nonzero initial patterns).
- **Odd input character and gauged cancellations.** Using χ(g) = −1 on both inputs and the even output character leaves input factors equivariant and removes generator-fixed columns, giving closed-form unit rank

  ```text
  R7_odd,split8(q) = (q^9 + 17q^8 + 122q^7 + 392q^6 + 493q^5 + 123q^4 - 10q^3 - 2q^2) / 4.
  ```

  In the permuted and signed Strassen square embedding (`⟨2q³⟩` for q = 8, …, 20, plus padded 4,096, 5,324 and 13,500), an additional **q² + q** input factors vanish over Q (`72` at q = 8, `306` at q = 17). In November this gave `1,024` at **198,674,072** and `9,826` at **74,352,302,450**; in December the second-order packets replace every gauged square in the catalogue (the two November objects stay bundled and tested by hash).
- **Composite outers.** In November, sizes `10,976` and `16,384` placed 7 refined odd units inside Strassen squared, `32,768` placed 48 units inside `⟨8;336⟩` and `65,536` placed 927 units inside current LITA size 24. Since December, a 32-row Z4-invariant support with 8 row orbits gives an **eight-product unit**; `10,976` and `16,384` place 6 such units inside `⟨4;48⟩` and `32,768` places 42 inside `⟨8;336⟩` (`16,384` = 6 · 48,624,277,248); `65,536` is a second-order S₃ × S₃ packet. See [c4_recompression.md](docs/c4_recompression.md), [real_character.md](docs/real_character.md) and [dec12_mid.md](docs/dec12_mid.md).

## Explicit schemes at sizes 14, 16 and 32

These three entries store every coefficient explicitly (sparse rational factor matrices, format `explicit-qcsr-square-v1`). They are points of the exact (γ, r₀) parameter family of the [LITA](https://github.com/khoruzhii/lita) row–column aggregation scheme. Two of LITA's three parameter views are unchanged; the third is re-anchored so that one more raw term vanishes (at size 32: 14,314 raw terms − 104 vanishing − 14 merged = 14,196). The same choice gives one product fewer than the pinned LITA counts 1,594, 2,237 and 14,197. The newer upstream revision [472a79f](https://github.com/khoruzhii/lita/tree/472a79fbc8248423a97bebb3aacbc89e769b9b3e) also attains the saved ranks; these three entries are not claimed as improvements over that revision.

`cwschemes verify 32` evaluates the algorithm on random matrices modulo 2³¹−1; `cwschemes verify 32 --exact` checks every tensor coefficient modulo enough primes to certify equality over Q (a few minutes of CPU at size 32).

## Verify

```bash
# Integrity, exact support/completion identities, counts and coefficient queries:
cwschemes verify 16384
cwschemes verify --all

# Reconstruct and check the rational compression relations as well:
cwschemes verify 10976 --exact
cwschemes verify 16384 --exact

# S_q packet entries: support audit, zero trimming, local identity, sampled packet entries:
cwschemes verify 6597069766656

# Verify the strict sub-2.7 threshold entry:
cwschemes verify 240256665 --exact
```

The default checks are not advertised as a full reduction proof. `--exact` additionally rebuilds the relevant Gram matrices and checks the supplied rational relations, or checks exact zero-factor norms. It can take substantially longer and use more memory, especially for refined orbit proofs. Verification must run without Python's `-O` flag.

The mathematical basis consists of the documented CW identities, group projections, composition rules and published primitive schemes. This is an arithmetic certificate checker, not a formal proof-assistant development. Read [verification.md](docs/verification.md) for the precise scope and the release checks actually performed.

## Literature comparison

The main figure displays our saved R/C schemes; the three explicit small schemes are drawn as diamonds, the CW quotient schemes (Z4 quotients, the eight-product Z4 unit and the second-order orbit packets) as squares, the rectangular compositions as triangles, the Strassen-tensor packet schemes as hexagons and the graded schemes as stars. All 323 saved points beat their stated pinned comparison in [counts.csv](comparisons/counts.csv). The catalogue does not claim globally optimal ranks or independently established records.

- Up to 16,384, the comparison data uses the same product, padding and scalar-peeling closure for published constructions alone and for published constructions augmented with our saved schemes.
- At larger sizes, each comparison is one explicit published construction, not an exhaustive literature optimum.

The comparison pins [LITA](https://github.com/khoruzhii/lita/tree/c1dd9225df98676e385b53ae7517ff2ea0ec5779) at rank **14,197** for size 32 and includes its even and applicable odd families; the explicit size-14, 16 and 32 entries are one below these pinned counts. Other sources are the [Lille catalogue](https://fmm.univ-lille.fr/) and the documented [Schwartz–Zwecher recompression](https://arxiv.org/abs/2508.01748). Existing scheme certificates retain the exact primitive versions with which they were constructed.

The saved points have [exact comparison recipes](comparisons/recipes.json). [Source revisions](comparisons/sources.json), [all point counts](comparisons/counts.csv), and the [dense finite closure](comparisons/closure.csv) are included.

To rebuild the figures from these pinned inputs:

```bash
python -m pip install '.[plot]'
python comparisons/build.py
python comparisons/small1024.py
```

Characteristic-two experiments are secondary leads toward faster rational schemes.
Their counts, certificates and separate figure are in
[characteristic2/](characteristic2/README.md); the best saving here is **2.43%**
at size 243. No corresponding R/C lift is claimed.

## Format and reuse

The public API uses the direct-output convention

```text
C[i,j] = Σₜ W[t,i,j] (Σₐᵦ U[t,a,b] A[a,b]) (Σ꜀𝒹 V[t,c,d] B[c,d]).
```

Scheme descriptors point to immutable compressed objects. Shared proof objects and recursive leaves are stored once; no files from the discovery repository are required. See [format.md](docs/format.md), [construction.md](docs/construction.md) and the [small runnable example](examples/strassen.py).

The original search programs, cluster launchers, logs and experimental dependencies are deliberately absent. Third-party source and seed provenance is documented in [third_party.md](docs/third_party.md). See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff) for reuse and citation.
