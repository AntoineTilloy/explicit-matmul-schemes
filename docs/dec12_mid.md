# December 2026: second-order packets and the eight-product Z4 unit

This update adds three exact rational primitives and the catalogue entries they improve up to size 65,536.
The changed and new entries are listed, with the old and new ranks and the recipe of each, in
[checks/dec12_mid.json](../checks/dec12_mid.json).

## 1. Second-order regular-orbit packets

### Construction

A packet has N = 3n inner coordinates, each indexed by q + 1 values with zero-sum completion: an entry whose
index on some coordinate is the virtual value q stands for minus the sum of the q others. A finite group Γ acts on
the coordinates by a permutation and on a sheet space V = F₂^(3m) by an invertible linear map ρ. The rows are the
Γ-orbit of a base row u₀ = (A₀, B₀, C₀), an ordered partition of the coordinates into three n-blocks. Γ acts
freely on the rows and no two rows share a block in the same leg.

A splitting V = P ⊕ Q ⊕ R into m-dimensional parts gives each row u = g·u₀ its outer coordinates
ξᵘ(l) ∈ [K]³, K = 2^m (the coordinates of ρ_g⁻¹ l), and the sign functionals φ = (φ_x, φ_y, φ_z) give its signs
εᵘ(l) = (−1)^(φ · ρ_g⁻¹ l). All rows read the same matrices X, Y, Z of size K q^n:

    X[(ξ_y, i_B), (ξ_z, i_C)],   Y[(ξ_z, i_C), (ξ_x, i_A)],   Z[(ξ_x, i_A), (ξ_y, i_B)].

For a sheet l and an index tuple i ∈ [q+1]^N the product is

    P_{l,i} = (Σ_u ε_xᵘ(l) X̃_u) (Σ_u ε_yᵘ(l) Ỹ_u) (Σ_u ε_zᵘ(l) Z̃_u).

Summed over all (l, i), a block triple (u, v, w) contributes the product of an outer part (a signed sum over the
sheets) and an inner part. The inner part vanishes when some coordinate is covered exactly twice, by zero-sum
completion. What remains are the rows (the wanted terms), cross partition triples, and sunflowers whose three
blocks meet in a kernel K. The support is admissible when the outer part of every cross triple vanishes. The
sunflowers are removed by correction products P^K: the same three factors restricted to rows whose block in that
leg contains K, with i indexed on the complement of K. With the Möbius coefficients c_K of the realized kernels,

    Σ_{l,i} P_{l,i} − Σ_K c_K (q+1)^{|K|} Σ_{l,i} P^K_{l,i} = |Γ| tr(X P_c Y P_a Z P_b),

where P_a = diag(s_x) ⊗ M^{⊗n} (likewise P_b, P_c), M = I + J is q × q, and s_x, s_y, s_z are the signs of
φ_x + φ_y + φ_z on the parts P, Q and R. Each P_{l,i} is Γ-invariant, so there is one multiplication per Γ-orbit
of (K, l, i), with coefficient |orbit| / |Γ|. A correction product also carries −c_K (q+1)^{|K|}.

The scheme in standard coordinates is obtained with X = A P_c⁻¹, Y = B P_a⁻¹ and Z P_b = Cᵀ. Since
M⁻¹ = I − J/(q+1), the column index of each factor becomes f_j(k) = [j = k] − 1/(q+1) per coordinate, where j is
the completed index. Every coefficient is rational with denominator dividing |Γ| (q+1)^(n+|K|).

### The two packets

| | A₄ (power 6) | S₃ × S₃ (power 9) |
|---|---|---|
| object | `so2/support-a4-…` | `so2/support-s3s3_0-…` |
| N, m, \|Γ\|, sheets | 6, 2, 12, 64 | 9, 1, 36, 8 |
| computes | ⟨4q²⟩ | ⟨2q³⟩ |
| block triples | 36 cross (all killed), 144 singleton sunflowers alive, 12 pair sunflowers killed | 36 cross (all killed); realized kernels: 9 singletons, 18 pairs, 36 triples |
| corrections | 6 singletons, c = 1 | 9 singletons (c = 1), 18 pairs (c = −1) |
| rank, t = q + 1 | B(q) = (16t⁶ + 96t⁵ + 6t⁴ + 12t³ + 8t²)/3 | C(q) = (2t⁹ + 18t⁸ + 36t⁷ + 9t⁶ + 63t⁵ + 54t⁴ + 7t³ + 9t²)/9 |

**Statement.** For every q ≥ 1, R(⟨4q²⟩) ≤ B(q) and R(⟨2q³⟩) ≤ C(q) over Q. For example, B(16) = 174,356,590
at size 1,024 and C(16) = 41,980,312,822 at size 8,192.

Both packets come from track `second_order` (maths2612, A₄ data `a4.json`, S₃ × S₃ data `s3s3_0.json`). An
independent Opus verifier rebuilt them from the mathematical description, without the claimant code, and found
them valid (`maths2612/verify/second_order_opus_verdict.json`). Its checks were exact tensor identities at
n = 16 and n = 36 for A₄ and at n = 16 for S₃ × S₃, the Burnside counts, and negative controls.

### Object and product enumeration

The support object (`cw-second-order-support-v1`) stores only the defining data: the generators (permutation and
ρ columns), u₀, P, Q, R and φ. It also declares the group order, the correction kernels with their coefficients,
the count polynomial and the closed form. Everything declared is recomputed at load, and a mismatch is rejected.

Products are numbered by an explicit unranking that is uniform in q. The kernel orbits come in a fixed order, with
the main family (K empty) first. For a kernel with stabiliser H, an index tuple on the complement D of K is
determined by:

- a set partition π of D (which coordinates carry equal values);
- a k-subset S of [q+1] (the values used), in colex order;
- the order σ in which the blocks of π take these values.

The H-orbits of (l, i) are the binom(q+1, k) subsets S times the H_π-orbits on (σ, l). These orbit lists do not
depend on q; the engine lists them, sorted lexicographically, the first time a product needs them. So the rank
is Σ_π binom(q+1, k_π)·|O_π|. The check requires this to equal the Burnside polynomial identically in t.

The root format `cw-second-order-square-v1` stores `n` (≤ `full_n`, so padded sizes are the same object
restricted), `full_n` = K q^n, `q`, `rank` and the support path. Composite sizes are `cw-mixed-square-v1` objects
with the trivial outer recipe `classical` of size 1. Their leaf is an `Ordinary` recipe tree of `pad`, `peel`
(one-step bordering), `product` with Strassen ⟨2;7⟩ (doubling) and `cw` nodes, all of which already exist.
Bordering adds n² + n(n−1) + (n−1)² = 3(n−1)² + 3(n−1) + 1 classical products for the new row, column and corner.

### Checks (`cwschemes verify <n>`)

For each distinct (support, q) in an entry's tree:

- **Audit.** The group closure and its order; ρ invertible; the free row orbit with distinct blocks per leg; the
  outer tensor of every one of the |Γ|³ block triples, classified by inner coverage; every cross triple killed;
  realized kernels and Möbius coefficients (Γ-invariant, summing to 1 on each realized kernel); the Burnside
  polynomial, the partition-class count and the declared closed form. The rank at q must agree three ways:
  unranking, Burnside and closed form.
- **Exact tensor entries at q.** Sampled entries of the full standard tensor ⟨n,n,n⟩, compared with 0 or 1. The
  sum runs over all products through the orbit sum (1/|Γ|) Σ_(K,l,i), which factors coordinate by coordinate,
  in exact Fractions. Six entries are drawn: valid entries, random entries, and entries placed on an alive
  sunflower block triple, where the correction products must cancel the garbage. With the corrections dropped,
  the sunflower entries fail.
- **Small-q identity, once per support (q = 2).** First, every coefficient of the twisted packet tensor, built
  from the published unranking, is compared with the independently built target |Γ| tr(X P_c Y P_a Z P_b). This
  uses float64 BLAS under a proved bound Σ|c|‖u‖∞‖v‖∞‖w‖∞ < 2⁵², as the independent verifier did. The bounds are
  about 7.9·10⁵ for A₄ and 6.1·10⁷ for S₃ × S₃. Second, the standard-coordinate factors, vectorized, are applied
  to random matrices modulo 1,000,003 and compared with AB. Third, 24 lazy Fraction coefficients are compared
  with the vectorized ones.

At q = 1, dropping the corrections still gives a passing identity. The small-q gate therefore uses q = 2, where
the corrections are needed. The tests check that dropping a correction product fails the q = 2 identity, and that
dropping the corrections fails the exact entries at q = 16. Exactness at the catalogue sizes (q = 8 to 32)
follows from the uniform construction argument above, with the q-independent audit. It is not a full expansion
at those sizes.

## 2. The eight-product Z4 unit

The catalogue's Z4-quotient unit uses a 28-row CW support at power 9 in seven free Z4-orbits: seven independent
⟨q³⟩ products. The 32-row support `z4q/support-<sha16>.json` has eight free orbits of g = (0123)(4567) and uses
the same local tensor, Z4 quotient and odd real input character. It was found in September 2026 and is listed as
`support32_z4.txt` in track `packets_mid`. Its relation object `z4q/relations-32row-zero-…` has a single step,
zero-pattern removal for the pair (0, 1) under mode permutation `perm`. It has no Gram relation step, so its
pattern sets carry no q-dependent rational coefficients. The object lists the q at which its zero patterns were
replayed exactly over Q (`certified_q`).

The retained patterns give the closed form

    4 R8'(q) = q⁹ + 18q⁸ + 144q⁷ + 528q⁶ + 881q⁵ + 474q⁴ + 70q³ − 4q²   (odd character),

which equals the claim of track `packets_mid` ("level 1"; verdict `maths2612/verify/packets_mid_opus_verdict.json`).
In the existing engine, `cw-z4-quotient-relations-v1` objects with an optional `rank_polynomials` field and the
`Support`/`Z4QuotientUnit` classes now accept 32 rows (eight orbits) as well as 28. An outer scheme of rank 8b
feeds b units: ⟨4;48⟩ takes six units, R(4q³) ≤ 6 R8'(q), and Strassen ⊗ ⟨4;48⟩ = ⟨8;336⟩ takes 42,
R(8q³) ≤ 42 R8'(q). The verifier runs the existing Z4 checks: support and relation audit, the rank by orbit
unranking, Burnside and the closed form, exact packet entries and the orbit lemma. With `--exact` it also replays
the relation steps at the unit's q.

The unit is used at q = 14 (size 10,976) and q = 16 (16,384 and 32,768), where it beats the S₃ × S₃ routes. The
pair-(0, 2) Gram elimination and the coordinate-8 refinement of the seven-product unit have not been carried out
on this support. They would need new relation searches.

## 3. Closure and selection

For every catalogue size n ≤ 65,536 the new rank is the smallest of:

- the current catalogue rank;
- the exact-integer closure of B(q) at 4q², C(q) at 2q³, 6 R8'(q) at 4q³ and 42 R8'(q) at 8q³ under zero
  padding, one-step bordering R(n+1) ≤ R(n) + 3n² + 3n + 1, and Strassen doubling R(2n) ≤ 7R(n).

`checks/dec12_mid_build.py` computes this table. It agrees with the verifier's `vcompare.py` on the 114 sizes
improved by packets 1 and 2. Among the primitive-3 sizes, the unit gives 10,976, 16,384 and 32,768; the S₃ × S₃
routes are smaller at 4,000, 5,324, 6,912, 13,500 and 65,536. When several routes give the same rank, the
recipe is chosen in the order base packet, padding, doubling, bordering. The parent sizes of padded, bordered or
doubled entries that were not yet in the catalogue are added as their own entries: the A₄ packets at
256, …, 1,444 and their Strassen doublings at 800 and 968.
