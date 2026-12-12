"""Checks for second-order packets (``second_order_packet``).

* ``audit``: the q-independent data re-derived from the defining support object (group closure and order, free
  row orbit with distinct blocks, outer tensor of every block triple, cross triples killed, realized kernels,
  Moebius coefficients, Burnside count = partition-class count), and the rank at q recomputed three ways
  (unranking ends, Burnside polynomial, declared closed form).
* ``full_twisted_identity``: every coefficient of the twisted packet tensor at a small q, built from the published
  unranking, against the independently built target |Gamma| tr(X Pc Y Pa Z Pb) (float64 BLAS under a proved
  2^52 exactness bound, as in the independent verifier).
* ``standard_random``: the standard-coordinate scheme (all products) applied to random matrices modulo a prime,
  compared with the product AB; the vectorized standard factors are compared with the lazy Fraction
  coefficients at sampled positions.
* ``packet_entries``: exact Fraction value of the full standard tensor at sampled entries at the packet's q
  (sum over all products through the orbit sum, factorized coordinate-wise), against <n,n,n>.
"""
from fractions import Fraction as F
import math
import random
import time
from .second_order_packet import _poly_eval


def audit(p, closed_form=None):
    sup = p.sup
    rec = sup.audit()
    burn = _poly_eval(sup.poly, p.t)
    assert burn == p.rank == sup.count(p.q)
    if closed_form is not None:
        num, den = closed_form
        val = sum(c * p.t ** (len(num) - 1 - e) for e, c in enumerate(num))
        assert val % den == 0 and val // den == p.rank, 'closed-form rank mismatch'
    rec.update(q=p.q, n=p.n, rank=str(p.rank), counts='unranking = Burnside = partition classes' +
               (' = closed form' if closed_form else ''))
    return rec


def _twisted(p):
    """Integer twisted factors (R x dimX^2, float64) and integer coefficients |Gamma| * scale."""
    import numpy as np
    sup, q, t = p.sup, p.q, p.t
    n, K = sup.n, sup.K
    qn = q ** n
    dimX = K * qn
    E1 = np.zeros((t, q), dtype=np.int64)
    E1[:q, :q] = np.eye(q, dtype=np.int64)
    E1[q, :] = -1
    En = np.ones((1, 1), dtype=np.int64)
    for _ in range(n):
        En = np.kron(En, E1)
    Fe = np.kron(np.eye(K, dtype=np.int64), En)
    R = p.rank
    U = np.zeros((3, R, dimX * dimX), dtype=np.float64)
    coef = np.zeros(R, dtype=np.float64)
    spec = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    for term in range(R):
        fi, l, i, stab = p.unrank(term)
        kernel = sup.families[fi].kernel
        s = p.coefficient_scale(fi, stab) * sup.order
        assert s.denominator == 1
        coef[term] = int(s)
        for leg, rcomp, ccomp in spec:
            for gi, r in enumerate(sup.rows):
                if not kernel <= sup.blocksets[leg][gi]:
                    continue
                xi = sup.XI[gi][l]
                ri = xi[rcomp]
                for cc in r[rcomp]:
                    ri = ri * t + i[cc]
                ci = xi[ccomp]
                for cc in r[ccomp]:
                    ci = ci * t + i[cc]
                U[leg, term] += sup.EPS[gi][l][leg] * np.outer(Fe[ri], Fe[ci]).ravel()
    return U, coef, dimX


def full_twisted_identity(p, slab=16, corrupt=False):
    import numpy as np
    t0 = time.monotonic()
    sup, q = p.sup, p.q
    U, coef, dimX = _twisted(p)
    if corrupt:
        coef = coef.copy()
        coef[np.nonzero(coef < 0)[0][:1]] = 0  # drop one correction product
    bound = float(np.sum(np.abs(coef) * np.abs(U[0]).max(1) * np.abs(U[1]).max(1) * np.abs(U[2]).max(1)))
    assert bound < 2.0 ** 52, 'exactness bound exceeded'
    Mq = np.eye(q, dtype=np.int64) + np.ones((q, q), dtype=np.int64)
    Mn = np.ones((1, 1), dtype=np.int64)
    for _ in range(sup.n):
        Mn = np.kron(Mn, Mq)
    Pa, Pb, Pc = (np.kron(np.diag(sup.svec[k]), Mn) for k in range(3))
    D = dimX * dimX
    bad = 0
    for s0 in range(0, D, slab):
        al = np.arange(s0, min(D, s0 + slab))
        Us = U[0][:, al] * coef[:, None]
        rsel = np.nonzero(Us.any(1))[0]
        L = (Us[rsel][:, :, None] * U[1][rsel][:, None, :]).reshape(len(rsel), -1)
        S = (L.T @ U[2][rsel]).reshape(len(al), D, D)
        r1, c1 = al // dimX, al % dimX
        T4 = sup.order * (Pc[c1, :][:, :, None, None, None] * Pa[None, None, :, :, None] * Pb.T[r1][:, None, None, None, :])
        bad += int((S != T4.reshape(len(al), D, D)).sum())
    return dict(q=q, n=p.n, rank=p.rank, entries=D ** 3, mismatches=bad, exactness_bound=bound,
                exact=bad == 0, seconds=time.monotonic() - t0)


def standard_factors_mod(p, prime):
    """Standard-coordinate factor matrices (3, R, n^2) modulo prime, vectorized from the twisted ones."""
    import numpy as np
    sup, q, t = p.sup, p.q, p.t
    U, coef, dimX = _twisted(p)
    tinv = pow(t, -1, prime)
    Minv1 = (np.eye(q, dtype=np.int64) - tinv) % prime  # (I+J)^{-1} = I - J/(q+1)
    Mn = np.ones((1, 1), dtype=np.int64)
    for _ in range(sup.n):
        Mn = np.kron(Mn, Minv1) % prime
    Pinv = [np.kron(np.diag(sup.svec[k]), Mn) % prime for k in range(3)]  # Pa^-1, Pb^-1, Pc^-1
    out = []
    for leg, P in ((0, Pinv[2]), (1, Pinv[0]), (2, Pinv[1])):
        X = U[leg].astype(np.int64).reshape(-1, dimX, dimX) % prime
        Y = np.einsum('trc,kc->trk', X, P) % prime  # transform the column index
        if leg == 2:
            Y = Y.transpose(0, 2, 1)
        out.append(Y.reshape(len(X), -1))
    c = np.array([int(x) % prime for x in coef], dtype=np.int64) * pow(sup.order, -1, prime) % prime
    return out, c


def standard_random(p, prime=1000003, trials=2, samples=24, seed=1):
    import numpy as np
    t0 = time.monotonic()
    (U, V, W), c = standard_factors_mod(p, prime)
    n = p.n
    rng = np.random.default_rng(seed)
    ok = True
    for _ in range(trials):
        A = rng.integers(0, prime, (n, n), dtype=np.int64)
        B = rng.integers(0, prime, (n, n), dtype=np.int64)
        a = (U @ A.ravel() % prime)
        b = (V @ B.ravel() % prime)
        m = a * b % prime * c % prime
        Cm = np.zeros(n * n, dtype=np.int64)
        for s0 in range(0, len(m), 4096):
            Cm = (Cm + (W[s0:s0 + 4096].T @ m[s0:s0 + 4096]) % prime) % prime
        AB = np.zeros((n, n), dtype=np.int64)
        for k in range(n):
            AB = (AB + np.outer(A[:, k], B[k, :]) % prime) % prime
        ok &= bool((Cm.reshape(n, n) == AB).all())
    r = random.Random(seed)
    mism = 0
    for _ in range(samples):
        term, mode = r.randrange(p.rank), r.randrange(3)
        M = (U, V, W)[mode]
        nz = np.nonzero(M[term])[0]
        pos = int(r.choice(list(nz))) if len(nz) and r.random() < 0.8 else r.randrange(n * n)
        row, col = divmod(pos, n)
        v = p.factor_entry(mode, term, row, col)
        got = v.numerator * pow(v.denominator, -1, prime) % prime
        want = int(M[term, pos]) * (1 if mode < 2 else 1) % prime
        if mode == 2:
            want = want * int(c[term]) % prime
        mism += got != want
    return dict(q=p.q, n=n, prime=prime, trials=trials, random_products_ok=ok, lazy_vs_vectorized_samples=samples,
                lazy_mismatches=mism, passed=ok and mism == 0, seconds=time.monotonic() - t0)


def packet_entries(p, samples=4, seed=1, drop_corrections=False):
    """Exact entries of the full standard tensor (all products) at the packet's q."""
    t0 = time.monotonic()
    r = random.Random(seed)
    n = p.n
    recs = []
    sup, q = p.sup, p.q

    def index(outer, blk, digits):
        v = outer
        for c in blk:
            v = v * q + digits[c]
        return v
    for k in range(samples):
        i, j, kk = r.randrange(n), r.randrange(n), r.randrange(n)
        if k % 3 == 0:
            x, y, z = (i, j), (j, kk), (i, kk)
        elif k % 3 == 1:
            x, y, z = (i, j), (r.randrange(n), kk), (i, r.randrange(n))
        else:  # an alive sunflower block triple: the corrections must cancel its garbage here
            u, v, w = r.choice(sup.sunflowers)
            l = r.randrange(sup.nV)
            dg = [r.randrange(q) for _ in range(sup.N)]
            ru, rv, rw = sup.rows[u], sup.rows[v], sup.rows[w]
            xu, xv, xw = sup.XI[u][l], sup.XI[v][l], sup.XI[w][l]
            x = (index(xu[1], ru[1], dg), index(xu[2], ru[2], dg))
            y = (index(xv[2], rv[2], dg), index(xv[0], rv[0], dg))
            z = (index(xw[1], rw[1], dg), index(xw[0], rw[0], dg))
        want = int(x[1] == y[0] and x[0] == z[0] and y[1] == z[1])
        got = p.packet_entry(x, y, z, drop_corrections)
        recs.append(dict(target=want, ok=got == want))
    return dict(q=p.q, samples=samples, targets_one=sum(x['target'] for x in recs),
                mismatches=sum(not x['ok'] for x in recs), passed=all(x['ok'] for x in recs), exact=True,
                seconds=time.monotonic() - t0)
