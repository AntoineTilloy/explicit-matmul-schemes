# Rectangular LITA family and the squares 65–686 (December 12)

This update adds a family of rectangular rational schemes obtained by
restricting the odd LITA scheme, and uses it as a primitive of the
rectangular closure. 100 catalogue entries between 81 and 686 get fewer
products through it, sizes 65, 69, 73 and 77 are added, and six stale entries
(see below) are replaced by already computed closure recipes: 110 entries in
all. The largest relative gains are at the sizes `4D+1` from 81 to 125,
for example size 81 drops from 200,124 to **195,252** products (−2.43%) and
size 125 from 675,304 to **664,094** (−1.66%).

## The family

Let `N = 2D+1` and let `L(N)` be the odd LITA scheme of
[`sources/lita_odd_current.py`](../sources/lita_odd_current.py), written as a
trilinear identity `sum_r u_r(A) v_r(B) w_r(Z) = tr(A B Z)` with `A, B, Z`
of size `N × N`. Choose for each of the three index spaces (legs `I, J, K`)
matrices `P_L, Q_L` with `Q_L^T P_L = Id` and substitute

```text
A = P_I A' Q_J^T,   B = P_J B' Q_K^T,   Z = P_K Z' Q_I^T .
```

Then `tr(A B Z) = tr(A' B' Z')`, so the restricted products
`(P_I^T u_r Q_J)(A') (P_J^T v_r Q_K)(B') (P_K^T w_r Q_I)(Z')` form a scheme
for `<n_I, n_J, n_K>`. This is the whole proof of correctness: a restriction
of a valid scheme is valid. The legs are restricted by a type `t_L`:

| `t_L` | `P_L`, `Q_L` | dimension |
|---|---|---:|
| `+1` | identity | `2D+1` |
| `0` | `x_e = -sum_{c != e} sigma_c x_c` with `e = 0`; `Q` keeps the other coordinates | `2D` |
| `-1` | the same with `e = p_L`, `p = (2, 3, 4)` for `(I, J, K)`, and coordinate `D+1+p_L` dropped from `P` and `Q` | `2D-1` |

Here `sigma = (1, …, 1, 2-D, 1, …, 1)` (the entry `2-D` at coordinate `D`).
Products with an identically vanishing restricted factor are dropped, and
products with two proportional factors are merged, until nothing changes.
For `t` in `{0,1}^3` nothing merges. The scheme `G(D; t)` multiplies
`<2D+t_I, 2D+t_J, 2D+t_K>` with

```text
rank G(D; t) = 16 C(D+1, 3) + a D^2 + b D + c
```

| class of `t` (up to rotation) | `a, b, c` | | class | `a, b, c` |
|---|---|---|---|---|
| `(1,1,1)` (odd LITA) | 18, 28, 3 | | `(-1,0,1)` | 14, 14, −1 |
| `(0,1,1)` | 16, 23, 2 | | `(-1,1,0)` | 14, 13, 0 |
| `(0,0,1)` | 14, 19, 1 | | `(-1,0,0)` | 12, 12, −2 |
| `(0,0,0)` | 12, 16, 0 | | `(-1,-1,1)` | 14, 8, −1 |
| `(-1,1,1)` | 16, 16, 0 | | `(-1,-1,0)` | 12, 8, −4 |
| | | | `(-1,-1,-1)` | 12, 4, −6 |

`D >= 4` for `t` in `{0,1}^3`, `D >= 5` when a leg has `t = -1`. For example
`<40,40,41>` (`D = 20`, `t = (0,0,1)`) has 27,261 products, against 27,984
for the square-plus-slab recipe of the November closure. An extra unit on one
leg costs about `2D^2` products instead of the `4D^2` of a slab.

The rank formula is not used by the engine: the engine counts. For
`t` in `{0,1}^3` the formula is an upper bound for every `D` (each sigma
restriction kills an explicit list of product groups whose factor vanishes
identically: the leg's own `2D(D+1)` column corrections, `2(D-1)` edge
products, two vertex products, one boundary heptad and, if one or two legs are
restricted, `D` column corrections of the neighbouring leg), and the count on
the generated object equals it at every `D` that is used here. The classes
with a `-1` leg are exact fits checked by counting at every `D` used.

A further reduction of the `-1` classes by eliminating linear dependencies
between products exists (2 to 6 products per `-1` leg at small `D`). It is not
used here: every leaf below has its plain merged rank.

## Code

- [`sources/lita_rect_current.py`](../sources/lita_rect_current.py): the
  generator (`rect_lita(D, t)`, `rect_lita_rank(D, t)`, a command line that
  writes the sparse rational CSR format of the LITA generators). It reads the
  unmodified odd LITA generator, with its `N < 32` guard lifted in memory as
  the catalogue already does for odd LITA leaves. The same file is installed
  as `cwschemes/_engine/sources/lita_rect_current.py`.
- `cwschemes/_engine/rect_lita_family.py`: the engine object behind the new
  recipe operation `lita_rect_family` (fields `D`, `t`, `tensor`, `rank`,
  `source_sha256`, `odd_source_sha256`). Both source hashes are checked. The
  scheme is regenerated on first use, its product count is compared with the
  declared rank, and coefficients are returned in the output convention of
  the other recipe nodes. `Recipe.audit()` regenerates and counts every family
  node, and `python -m cwschemes verify <n>` reports
  `rectangular_lita_family_objects` and `rectangular_lita_family_ranks_counted`.

## The square recipes

The squares are composed by the operations of the November rectangular
closure (see [rectangular.md](rectangular.md) and
[extended_rectangular.md](extended_rectangular.md)): unequal Strassen
splits, generalized unequal block substitution into the exact `<3,3,3>:23`,
`<4,4,4>:48`, `<4,4,4>:49`, `<6,6,6>:153` and `<16,16,16>:2236` schemes,
two-size block templates, serendipitous blocks, axis splits, padding and
tensor products. The family enters as additional primitives. The table was
rebuilt incrementally: the converged November `L = 1024` table, restricted to
sides at most 512, is the starting point, the family's merged ranks are added
for `D <= 64`, and all November operations are iterated (block templates up to
side 128) until no value changes (four passes).

Every catalogue certificate is a complete `exact-rectangular-recipe-v1` DAG
down to primitives: the family, current LITA even and odd, classical blocks,
and frozen exact rational coefficient files. Where a value of the starting
table is used, its November recipe is expanded from the November closure
record; no node refers to a table value.

The typical recipe at `n = 4D+1` is one unequal Strassen split with blocks
`2D+1` and `2D` on every axis. Its seven calls are one odd LITA square
`<2D+1>` and three rotations each of `G(D; (0,1,1))` and `G(D; (0,0,1))`:

```text
R(4D+1) <= 112 C(D+1, 3) + 108 D^2 + 154 D + 12.
```

At size 81 (`D = 20`) this is `29,043 + 3 × 28,142 + 3 × 27,261 = 195,252`.
Larger sizes use the same leaves inside the block substitutions, for example
`137 = 35 + 34 + 34 + 34` in Strassen's square applied twice (853,292),
`292 = 4 × 73` with `<4,4,4>:48` (7,022,592), `229` with `<6,6,6>:153` and
blocks `39, 38` (3,583,680). At 685 and 686 the four ordinary remainder blocks
of the compressed fixed-quotient CW square are replaced by re-closed recipes
(70,079,906 → 70,074,681); the CW part is unchanged.

Six of the replaced entries do not use the family at all: 106, 171, 187, 195,
211 and 267. The catalogue entries there were above the November closure
values (for example 171: 1,641,699 against `48 × R(43)` = 1,592,112), which
were never packaged. Their recipes are November closure recipes, certified
the same way.

## Checks

- Family, exact: the full tensor identity over Q (residues modulo primes below
  `2^20` whose product exceeds twice a rigorous bound on the cleared
  identity) for all 27 types at `D = 5` and `D = 6`, with the count equal to
  the formula; a corrupted coefficient fails. The package tests repeat this
  for six classes at `D = 5`.
- Family, every leaf used: regenerated from the generator and counted (in the
  engine and in the end-to-end check).
- Recipes, every entry: evaluation of the whole DAG on random matrices modulo
  `2^31 − 1` by a C++ evaluator that counts the multiplications; the result
  equals `AB` and the count equals the rank (the November `cpp_verify`
  procedure, with a reader for the new leaf added).
- New primitive coefficient files (three outer bases: `<4,4,4>:48`,
  `<4,4,4>:49`, `<6,6,6>:153`): full exact tensor check over Q.
- `python -m cwschemes verify <n>` for every changed entry.

The large leaves (up to `G(39; ·)`, from odd LITA of size 79) rest on the
validity of odd LITA at that size, which the catalogue already assumes for its
unbounded odd LITA leaves. Above size 33 odd LITA has been checked by random
evaluation, not exhaustively.

Receipt: [`checks/dec12_small.json`](../checks/dec12_small.json).
Tests: `tests/test_dec12_small.py`.

## Provenance

Family and closure: research track `rect_lita` (December 11), construction by
restriction of odd LITA, incremental re-closure of the November table. An
independent verifier re-derived the family from the catalogue generator
(counts at `D = 5, 6, 7, 12, 16`, and `20, 31, 39` for three classes; exact
identity at `D = 5, 6, 7, 12` and four classes at `D = 16`) and the recipes of
about a dozen sizes. The entries here were rebuilt from scratch with merged
ranks only, and certified as described above.

Not integrated: 329 and 409. Their claimed improvements (10,005,360 and
17,952,123) need the dependency-reduced `-1` leaves; with merged ranks the
re-closure does not beat the catalogue there.

## Entries

| n | previous | new | saving |
|---:|---:|---:|---:|
| 65 | (new) | 106,284 |  |
| 69 | (new) | 125,234 |  |
| 73 | (new) | 146,304 |  |
| 77 | (new) | 169,606 |  |
| 81 | 200,124 | 195,252 | 4,872 (2.43%) |
| 85 | 228,721 | 223,354 | 5,367 (2.35%) |
| 89 | 259,910 | 254,024 | 5,886 (2.26%) |
| 93 | 293,803 | 287,374 | 6,429 (2.19%) |
| 97 | 330,512 | 323,516 | 6,996 (2.12%) |
| 101 | 370,149 | 362,562 | 7,587 (2.05%) |
| 105 | 412,826 | 404,624 | 8,202 (1.99%) |
| 106 | 424,690 | 417,893 | 6,797 (1.60%) |
| 109 | 458,655 | 449,814 | 8,841 (1.93%) |
| 113 | 507,748 | 498,244 | 9,504 (1.87%) |
| 117 | 560,217 | 550,026 | 10,191 (1.82%) |
| 125 | 675,304 | 664,094 | 11,210 (1.66%) |
| 133 | 798,832 | 792,914 | 5,918 (0.74%) |
| 137 | 861,480 | 853,292 | 8,188 (0.95%) |
| 141 | 936,536 | 934,504 | 2,032 (0.22%) |
| 145 | 1,006,608 | 998,112 | 8,496 (0.84%) |
| 146 | 1,038,699 | 1,023,190 | 15,509 (1.49%) |
| 149 | 1,089,184 | 1,087,048 | 2,136 (0.20%) |
| 153 | 1,167,096 | 1,158,412 | 8,684 (0.74%) |
| 154 | 1,203,382 | 1,187,242 | 16,140 (1.34%) |
| 157 | 1,257,544 | 1,255,304 | 2,240 (0.18%) |
| 161 | 1,343,712 | 1,334,976 | 8,736 (0.65%) |
| 162 | 1,384,573 | 1,366,764 | 17,809 (1.29%) |
| 165 | 1,442,384 | 1,440,040 | 2,344 (0.16%) |
| 169 | 1,537,224 | 1,528,588 | 8,636 (0.56%) |
| 171 | 1,641,699 | 1,592,112 | 49,587 (3.02%) |
| 173 | 1,644,472 | 1,642,024 | 2,448 (0.15%) |
| 177 | 1,748,400 | 1,740,032 | 8,368 (0.48%) |
| 178 | 1,798,990 | 1,778,168 | 20,822 (1.16%) |
| 181 | 1,864,576 | 1,862,024 | 2,552 (0.14%) |
| 185 | 1,978,008 | 1,970,092 | 7,916 (0.40%) |
| 186 | 2,033,284 | 2,011,618 | 21,666 (1.07%) |
| 187 | 2,104,959 | 2,042,544 | 62,415 (2.97%) |
| 189 | 2,103,464 | 2,100,808 | 2,656 (0.13%) |
| 193 | 2,226,816 | 2,219,552 | 7,264 (0.33%) |
| 194 | 2,286,898 | 2,264,612 | 22,286 (0.97%) |
| 195 | 2,364,873 | 2,296,464 | 68,409 (2.89%) |
| 197 | 2,361,904 | 2,359,144 | 2,760 (0.12%) |
| 201 | 2,495,592 | 2,489,196 | 6,396 (0.26%) |
| 202 | 2,560,780 | 2,537,620 | 23,160 (0.90%) |
| 205 | 2,640,664 | 2,637,328 | 3,336 (0.13%) |
| 209 | 2,785,104 | 2,779,808 | 5,296 (0.19%) |
| 211 | 2,946,273 | 2,865,552 | 80,721 (2.74%) |
| 213 | 2,940,512 | 2,937,544 | 2,968 (0.10%) |
| 217 | 3,096,120 | 3,086,420 | 9,700 (0.31%) |
| 218 | 3,172,036 | 3,144,108 | 27,928 (0.88%) |
| 221 | 3,262,216 | 3,259,144 | 3,072 (0.09%) |
| 225 | 3,429,408 | 3,426,168 | 3,240 (0.09%) |
| 226 | 3,490,607 | 3,480,520 | 10,087 (0.29%) |
| 229 | 3,606,544 | 3,583,680 | 22,864 (0.63%) |
| 233 | 3,785,736 | 3,781,920 | 3,816 (0.10%) |
| 234 | 3,873,196 | 3,840,068 | 33,128 (0.86%) |
| 237 | 3,974,264 | 3,970,456 | 3,808 (0.10%) |
| 241 | 4,165,872 | 4,131,556 | 34,316 (0.82%) |
| 242 | 4,246,597 | 4,223,520 | 23,077 (0.54%) |
| 245 | 4,366,144 | 4,360,792 | 5,352 (0.12%) |
| 249 | 4,570,584 | 4,565,520 | 5,064 (0.11%) |
| 253 | 4,755,112 | 4,732,496 | 22,616 (0.48%) |
| 257 | 4,967,232 | 4,958,412 | 8,820 (0.18%) |
| 258 | 5,061,910 | 5,044,458 | 17,452 (0.34%) |
| 261 | 5,225,456 | 5,210,792 | 14,664 (0.28%) |
| 265 | 5,456,808 | 5,388,948 | 67,860 (1.24%) |
| 266 | 5,561,936 | 5,503,086 | 58,850 (1.06%) |
| 267 | 5,633,862 | 5,581,104 | 52,758 (0.94%) |
| 269 | 5,629,424 | 5,623,848 | 5,576 (0.10%) |
| 273 | 5,861,856 | 5,853,668 | 8,188 (0.14%) |
| 274 | 5,969,495 | 5,948,892 | 20,603 (0.35%) |
| 277 | 6,190,605 | 6,103,360 | 87,245 (1.41%) |
| 281 | 6,450,552 | 6,439,832 | 10,720 (0.17%) |
| 282 | 6,579,849 | 6,503,544 | 76,305 (1.16%) |
| 285 | 6,604,664 | 6,597,248 | 7,416 (0.11%) |
| 289 | 6,857,472 | 6,848,976 | 8,496 (0.12%) |
| 290 | 6,989,715 | 6,953,128 | 36,587 (0.52%) |
| 291 | 7,121,634 | 7,022,592 | 99,042 (1.39%) |
| 292 | 7,176,079 | 7,022,592 | 153,487 (2.14%) |
| 293 | 7,267,792 | 7,200,664 | 67,128 (0.92%) |
| 297 | 7,552,291 | 7,528,840 | 23,451 (0.31%) |
| 298 | 7,558,835 | 7,553,975 | 4,860 (0.06%) |
| 305 | 7,959,456 | 7,950,772 | 8,684 (0.11%) |
| 306 | 8,107,558 | 8,064,116 | 43,442 (0.54%) |
| 313 | 8,666,008 | 8,618,836 | 47,172 (0.54%) |
| 314 | 8,792,400 | 8,776,202 | 16,198 (0.18%) |
| 315 | 8,848,521 | 8,834,208 | 14,313 (0.16%) |
| 316 | 8,848,992 | 8,834,208 | 14,784 (0.17%) |
| 321 | 9,173,184 | 9,164,448 | 8,736 (0.10%) |
| 331 | 10,147,102 | 10,132,080 | 15,022 (0.15%) |
| 332 | 10,147,596 | 10,132,080 | 15,516 (0.15%) |
| 337 | 10,504,032 | 10,495,396 | 8,636 (0.08%) |
| 338 | 10,664,091 | 10,627,852 | 36,239 (0.34%) |
| 339 | 10,859,514 | 10,720,992 | 138,522 (1.28%) |
| 345 | 11,442,976 | 11,429,856 | 13,120 (0.11%) |
| 346 | 11,493,186 | 11,476,303 | 16,883 (0.15%) |
| 347 | 11,494,748 | 11,485,099 | 9,649 (0.08%) |
| 348 | 11,494,748 | 11,489,866 | 4,882 (0.04%) |
| 369 | 13,538,592 | 13,530,676 | 7,916 (0.06%) |
| 370 | 13,756,983 | 13,683,108 | 73,875 (0.54%) |
| 371 | 13,962,126 | 13,793,952 | 168,174 (1.20%) |
| 379 | 14,506,569 | 14,496,198 | 10,371 (0.07%) |
| 380 | 14,506,569 | 14,501,340 | 5,229 (0.04%) |
| 388 | 15,563,025 | 15,528,768 | 34,257 (0.22%) |
| 405 | 17,442,322 | 17,440,640 | 1,682 (0.01%) |
| 410 | 17,999,316 | 17,979,795 | 19,521 (0.11%) |
| 411 | 18,001,361 | 17,990,273 | 11,088 (0.06%) |
| 412 | 18,001,361 | 17,995,790 | 5,571 (0.03%) |
| 685 | 70,079,906 | 70,074,681 | 5,225 (0.01%) |
| 686 | 70,079,906 | 70,074,681 | 5,225 (0.01%) |
