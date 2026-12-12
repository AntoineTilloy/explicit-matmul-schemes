"""
Rectangular LITA family: exact rational schemes for <2D+tI, 2D+tJ, 2D+tK>, t in {-1,0,1}^3.

Each scheme is a linear restriction of the odd LITA scheme of size N = 2D+1
(lita_odd_current.py, in this directory, unmodified):

    A = P_I A' Q_J^T,  B = P_J B' Q_K^T,  Z = P_K Z' Q_I^T,  Q_L^T P_L = Id,

so that tr(A B Z) = tr(A' B' Z') and every product u(A) v(B) w(Z) of odd LITA
becomes a product of the restricted forms P^T u Q, P^T v Q, P^T w Q.
Per leg L (index space of dimension N, coordinates 0..N-1, sigma = 1 except
sigma[D] = 2-D):

    t_L = +1   P = Q = Id                                   (dimension 2D+1)
    t_L =  0   coordinate e = 0 eliminated on the row side: x_e = -sum sigma_c x_c,
               Q = inclusion of the other coordinates       (dimension 2D)
    t_L = -1   the same with e = p_L, p = (2, 3, 4) for legs (I, J, K), and
               coordinate D+1+p_L dropped from P and Q      (dimension 2D-1)

Products with an identically zero restricted factor are dropped, and products
with two proportional factors are merged (iterated to a fixed point).
For t in {0,1}^3 nothing merges; D >= 4. With a -1 leg, D >= 5.

Rank (all D checked by counting on the generated object; see docs/dec12_small.md):
    16 C(D+1,3) + a D^2 + b D + c, (a,b,c) by cyclic class of t:
    (1,1,1) 18,28,3   (0,1,1) 16,23,2   (0,0,1) 14,19,1   (0,0,0) 12,16,0
    (-1,1,1) 16,16,0  (-1,0,1) 14,14,-1 (-1,1,0) 14,13,0  (-1,0,0) 12,12,-2
    (-1,-1,1) 14,8,-1 (-1,-1,0) 12,8,-4 (-1,-1,-1) 12,4,-6

API:
    dims, products = rect_lita(D, t)     # products: (u, v, w, coefficient)
    rect_lita_rank(D, t)                 # closed form above
    python lita_rect_current.py D tI,tJ,tK [output.npz] [--rank-only]
Factor convention of the products: u, v, w are tuples of (flat index, integer)
pairs; u on A' (row-major I x J), v on B' (row-major J x K), w on Z' (row-major
K x I, i.e. the transpose of the output C' = A'B'); the product is
coefficient * u(A') v(B') w(Z').
"""

import argparse
import json
from math import comb, gcd
from pathlib import Path
import sys

import numpy as np

try:
    from . import lita_odd_current as _odd
except ImportError:  # run as a script next to lita_odd_current.py
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import lita_odd_current as _odd

from fractions import Fraction

POINTS = (2, 3, 4)
CLASSES = {
    (1, 1, 1): (18, 28, 3), (0, 1, 1): (16, 23, 2), (0, 0, 1): (14, 19, 1), (0, 0, 0): (12, 16, 0),
    (-1, 1, 1): (16, 16, 0), (-1, 0, 1): (14, 14, -1), (-1, 1, 0): (14, 13, 0), (-1, 0, 0): (12, 12, -2),
    (-1, -1, 1): (14, 8, -1), (-1, -1, 0): (12, 8, -4), (-1, -1, -1): (12, 4, -6),
}


def _check(D, t):
    t = tuple(t)
    if type(D) is not int or len(t) != 3 or any(x not in (-1, 0, 1) for x in t):
        raise ValueError("need an integer D and t in {-1,0,1}^3")
    if D < (5 if -1 in t else 4):
        raise ValueError("D >= 4 (D >= 5 when a leg has t = -1)")
    return t


def rect_lita_rank(D, t):
    t = _check(D, t)
    for r in (t, (t[1], t[2], t[0]), (t[2], t[0], t[1])):
        if r in CLASSES:
            a, b, c = CLASSES[r]
            return 16 * comb(D + 1, 3) + a * D * D + b * D + c
    raise KeyError(t)


def dims(D, t):
    t = _check(D, t)
    return tuple(2 * D + x for x in t)


def _leg(D, tl, L):
    """(position of each kept coordinate, eliminated coordinate or None, sigma of the kept coordinates)."""
    N = 2 * D + 1
    sigma = [1] * N
    sigma[D] = 2 - D
    if tl == 1:
        return {c: c for c in range(N)}, None, None
    e = 0 if tl == 0 else POINTS[L]
    drop = {e} if tl == 0 else {e, D + 1 + e}
    kept = [c for c in range(N) if c not in drop]
    assert sigma[e] == 1
    return {c: a for a, c in enumerate(kept)}, e, tuple(sigma[c] for c in kept)


def _restrict(form, N, row, col, ncol):
    rpos, e, rsig = row
    cpos = col[0]
    out = {}
    for index, value in form.items():
        r, c = divmod(index, N)
        b = cpos.get(c)
        if b is None:
            continue
        if r == e:
            for a, s in enumerate(rsig):
                k = a * ncol + b
                out[k] = out.get(k, 0) - s * value
        else:
            a = rpos.get(r)
            if a is not None:
                k = a * ncol + b
                out[k] = out.get(k, 0) + value
    return out


def _primitive(form):
    """(content, primitive tuple) with the first nonzero entry positive; (0, None) for the zero form."""
    items = sorted((k, v) for k, v in form.items() if v)
    if not items:
        return 0, None
    g = 0
    for _, v in items:
        g = gcd(g, v)
    if items[0][1] < 0:
        g = -g
    return g, tuple((k, v // g) for k, v in items)


def _merge(products):
    """Merge products with two equal primitive factors, iterated to a fixed point. Returns the merge count."""
    merges = 0
    changed = True
    while changed:
        changed = False
        for pair in ((0, 1), (1, 2), (0, 2)):
            other = 3 - sum(pair)
            buckets = {}
            out = []
            for p in products:
                key = (p[pair[0]], p[pair[1]])
                q = buckets.get(key)
                if q is None:
                    buckets[key] = p
                    out.append(p)
                    continue
                merges += 1
                changed = True
                acc = {}
                for form, coefficient in ((q[other], q[3]), (p[other], p[3])):
                    for k, v in form:
                        acc[k] = acc.get(k, 0) + coefficient * v
                items = sorted((k, v) for k, v in acc.items() if v)
                if not items:
                    q[3] = Fraction(0)
                    continue
                den = 1
                for _, v in items:
                    den = den * v.denominator // gcd(den, v.denominator)
                ints = [(k, int(v * den)) for k, v in items]
                g, prim = _primitive(dict(ints))
                q[other] = prim
                q[3] = Fraction(g, den)
            products[:] = [p for p in out if p[3] != 0]
    return merges


def rect_lita(D, t, statistics=None):
    """dims and the list of products [u, v, w, coefficient] of G(D; t)."""
    t = _check(D, t)
    N = 2 * D + 1
    legs = [_leg(D, t[L], L) for L in range(3)]
    n = tuple(len(leg[0]) for leg in legs)
    assert n == dims(D, t)
    slots = ((0, 1), (1, 2), (2, 0))  # (row leg, column leg) of u, v and of w (stored as Z: K x I)
    old = _odd._check_dimension
    _odd._check_dimension = lambda _: None
    products = []
    source = dropped = 0
    try:
        grid = None
        for term in _odd.iter_terms(N):
            source += 1
            factors = []
            coefficient = Fraction(1)
            for (form, g), (rl, cl) in zip(term, slots):
                grid = g
                content, prim = _primitive(_restrict(form, N, legs[rl], legs[cl], n[cl]))
                if not content:
                    break
                factors.append(prim)
                coefficient *= content
            else:
                products.append([factors[0], factors[1], factors[2], coefficient / grid ** 3])
                continue
            dropped += 1
    finally:
        _odd._check_dimension = old
    merges = _merge(products)
    if statistics is not None:
        statistics.update(D=D, t=list(t), N=N, tensor=list(n), source_rank=source, dropped=dropped,
                          merges=merges, rank=len(products))
    return n, products


def save(path, n, products, statistics=None):
    """Sparse rational CSR (U, V row-major inputs; W writes row-major C = AB), as lita_odd_current.py."""
    arrays = {}
    for name, slot in (("u", 0), ("v", 1), ("w", 2)):
        indptr, indices, numerators, denominators = [0], [], [], []
        for p in products:
            entries = []
            for k, v in p[slot]:
                if slot == 2:  # Z'[k, i] -> C'[i, k]
                    k = (k % n[0]) * n[2] + k // n[0]
                value = Fraction(v) * (p[3] if slot == 2 else 1)
                entries.append((k, value))
            for k, value in sorted(entries):
                indices.append(k)
                numerators.append(value.numerator)
                denominators.append(value.denominator)
            indptr.append(len(indices))
        arrays[f"{name}_indptr"] = np.asarray(indptr, dtype=np.int64)
        arrays[f"{name}_indices"] = np.asarray(indices, dtype=np.int32)
        arrays[f"{name}_numerators"] = np.asarray(numerators, dtype=np.int64)
        arrays[f"{name}_denominators"] = np.asarray(denominators, dtype=np.int64)
    arrays["metadata_json"] = np.asarray(json.dumps({
        "coefficient_field": "Q", "format": "fmmp.qcsr.v1", "rank": len(products), "tensor": list(n),
        "is_complete_matrix_multiplication_scheme": True,
        "axis_convention": "U,V read row-major inputs; W writes row-major C=AB.",
        "construction": "rectangular restriction of odd LITA", **({"statistics": statistics} if statistics else {}),
    }, separators=(",", ":")))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **arrays)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("D", type=int)
    parser.add_argument("t", help="tI,tJ,tK with entries in {-1,0,1}")
    parser.add_argument("output", nargs="?")
    parser.add_argument("--rank-only", action="store_true")
    args = parser.parse_args()
    t = tuple(int(x) for x in args.t.split(","))
    if args.rank_only:
        print(f"D={args.D} t={t} tensor={dims(args.D, t)} rank={rect_lita_rank(args.D, t)}")
        return
    stats = {}
    n, products = rect_lita(args.D, t, stats)
    if len(products) != rect_lita_rank(args.D, t):
        raise ArithmeticError("rank differs from the closed form")
    if args.output:
        save(args.output, n, products, stats)
    print(stats)


if __name__ == "__main__":
    main()
