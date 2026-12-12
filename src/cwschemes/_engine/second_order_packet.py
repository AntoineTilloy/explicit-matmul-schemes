"""Second-order regular-orbit packets (format ``cw-second-order-square-v1``; support objects
``cw-second-order-support-v1``).  See docs/dec12_mid.md.

Construction.  N = 3n inner coordinates, each with q+1 index values completed by zero sum (X~[.., q, ..] =
-sum of the q others).  A finite group Gamma acts on the coordinates (permutation ``perm``) and on the sheet
space V = F_2^{3m} (linear map ``rho``, given by its columns).  Rows are the Gamma-orbit of an ordered base row
u0 = (A0, B0, C0) (a partition of the coordinates into ordered n-blocks); Gamma acts freely on the rows.  The
decomposition V = P + Q + R gives every row its outer coordinates xi^u(l) = coordinates of rho_g^{-1} l in that
basis, and the sign functionals phi = (phi_x, phi_y, phi_z) give its signs eps^u(l) = (-1)^{phi . rho_g^{-1} l}.
All rows read the same matrices X, Y, Z of size K q^n (K = 2^m):
    X[(xi_y, i_B), (xi_z, i_C)],  Y[(xi_z, i_C), (xi_x, i_A)],  Z[(xi_x, i_A), (xi_y, i_B)].
The product of (l, i), l in V, i in [q+1]^N, is
    P_{l,i} = (sum_u eps_x^u X~_u) (sum_u eps_y^u Y~_u) (sum_u eps_z^u Z~_u).
Summing over (l, i), every block triple (u, v, w) contributes (outer part) x (inner part); the inner part vanishes
unless the three blocks partition the coordinates (rows or cross triples) or meet in a kernel K (sunflowers).  The
support object is admissible when the outer part of every cross triple vanishes (q-independent; checked by
``Support``), and the sunflowers are removed by correction products P^K (blocks containing K only, i on the
complement of K) with Moebius coefficients c_K.  Then
    sum_{l,i} P_{l,i} - sum_K c_K (q+1)^{|K|} sum_{l,i} P^K_{l,i} = |Gamma| tr(X Pc Y Pa Z Pb),
with Pa = diag(s_x) (x) M^{(x)n}, Pb = diag(s_y) (x) M^{(x)n}, Pc = diag(s_z) (x) M^{(x)n}, M = I + J (q x q),
s = signs of the combined functional phi_x + phi_y + phi_z on the P, Q, R parts.  P_{l,i} is Gamma-invariant,
so one product per Gamma-orbit of (K, l, i), with coefficient |orbit| / |Gamma|.

Standard coordinates.  Substituting X = A Pc^{-1}, Y = B Pa^{-1}, Z Pb = C^T turns the identity into
<Kq^n, Kq^n, Kq^n>.  Per coordinate, M^{-1} = I - J/(q+1) maps a completed index j to the row vector
f_j(k) = [j = k] - 1/(q+1).  Hence every coefficient is an exact rational with denominator dividing
|Gamma| (q+1)^(n + |K|).

Products are enumerated by an explicit q-uniform unranking: for every Gamma-orbit of kernels (main family K = {}
first) with stabiliser H, an index tuple i on the complement D of K is a set partition pi of D (equal values), a
k-subset S of [q+1] (the values used) and an ordering sigma of the blocks of pi by value.  H-orbits of (l, i) are
the binom(q+1, k) choices of S times the H_pi-orbits of (sigma, l) (q-independent, listed in lexicographic order).
"""
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
import hashlib
import json
import math
from .. import _resources

FORMAT = 'cw-second-order-square-v1'
SUPPORT_FORMAT = 'cw-second-order-support-v1'


def _popc(x):
    return bin(x).count('1')


def _rho_apply(cols, l):
    r = 0
    j = 0
    while l:
        if l & 1:
            r ^= cols[j]
        l >>= 1
        j += 1
    return r


def _gf2_rank(cols, dim):
    rows = list(cols)
    r = 0
    for bit in range(dim):
        piv = next((k for k in range(r, len(rows)) if rows[k] >> bit & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for k in range(len(rows)):
            if k != r and rows[k] >> bit & 1:
                rows[k] ^= rows[r]
        r += 1
    return r


def _set_partitions(n):
    """Restricted growth strings of length n (canonical set partitions), lexicographic."""
    out = []

    def rec(prefix, mx):
        if len(prefix) == n:
            out.append(tuple(prefix))
            return
        for b in range(mx + 2):
            prefix.append(b)
            rec(prefix, max(mx, b))
            prefix.pop()
    if n == 0:
        return [()]
    rec([0], 0)
    return out


def _normalize(labels):
    """Relabel blocks in order of first occurrence."""
    m = {}
    return tuple(m.setdefault(x, len(m)) for x in labels)


def _comb_unrank(idx, k, t):
    """idx-th k-subset of range(t) in colex order (combinatorial number system), sorted ascending."""
    out = []
    for j in range(k, 0, -1):
        lo, hi = j - 1, t - 1
        while lo < hi:  # largest c with comb(c, j) <= idx
            mid = (lo + hi + 1) // 2
            if math.comb(mid, j) <= idx:
                lo = mid
            else:
                hi = mid - 1
        out.append(lo)
        idx -= math.comb(lo, j)
        t = lo
    assert idx == 0
    return out[::-1]


def _poly_eval(poly, t):
    return sum(F(c) * t ** e for e, c in poly.items())


class Support:
    """q-independent data of a second-order packet, fully re-derived and audited from the defining data."""

    def __init__(self, d, sha256=None, strict=True):
        self.strict = strict
        if d.get('format') != SUPPORT_FORMAT or d.get('coefficient_field') != 'Q':
            raise ValueError('Unsupported second-order support object')
        self.sha256 = sha256
        self.d = d
        N = self.N = d['N']
        assert N % 3 == 0
        n = self.n = N // 3
        m = self.m = len(d['P'])
        assert len(d['Q']) == len(d['R']) == m
        dimV = self.dimV = 3 * m
        self.K = 2 ** m
        nV = self.nV = 2 ** dimV
        # group closure on pairs (perm, rho columns); composition g o h
        gens = [(tuple(p), tuple(r)) for p, r in zip(d['gens'], d['rho'])]
        for p, r in gens:
            assert sorted(p) == list(range(N)) and len(r) == dimV and all(0 <= c < nV for c in r)
        ident = (tuple(range(N)), tuple(1 << j for j in range(dimV)))
        comp = lambda g, h: (tuple(g[0][h[0][c]] for c in range(N)), tuple(_rho_apply(g[1], col) for col in h[1]))
        G = [ident]
        seen = {ident}
        frontier = [ident]
        while frontier:
            nf = []
            for x in frontier:
                for s in gens:
                    y = comp(s, x)
                    if y not in seen:
                        seen.add(y)
                        G.append(y)
                        nf.append(y)
            frontier = nf
            assert len(G) <= 4096
        G.sort()
        self.G = G
        self.order = len(G)
        assert self.order == d['group_order'], 'group order mismatch'
        assert len({g[0] for g in G}) == self.order, 'Gamma must act faithfully on the coordinates'
        for g in G:
            assert _gf2_rank(g[1], dimV) == dimV, 'rho is not invertible'
        self.inv = {}
        for g in G:
            self.inv[g] = next(h for h in G if comp(g, h) == ident)
        self.rho_tab = [[_rho_apply(g[1], l) for l in range(nV)] for g in G]
        # rows g.u0 (ordered blocks); free action, distinct blocks in each leg
        A0, B0, C0 = [tuple(x) for x in d['u0']]
        assert sorted(A0 + B0 + C0) == list(range(N)) and len(A0) == len(B0) == len(C0) == n
        self.rows = [tuple(tuple(g[0][c] for c in blk) for blk in (A0, B0, C0)) for g in G]
        assert len(set(self.rows)) == self.order, 'Gamma does not act freely on the rows'
        for leg in range(3):
            assert len({frozenset(r[leg]) for r in self.rows}) == self.order, 'two rows share a block'
        self.blocksets = [[frozenset(r[leg]) for r in self.rows] for leg in range(3)]
        # outer coordinates and signs
        basis = list(d['P']) + list(d['Q']) + list(d['R'])
        assert _gf2_rank(basis, dimV) == dimV, 'P + Q + R is not direct'
        coord = {}
        for c in range(nV):
            v = 0
            for j in range(dimV):
                if c >> j & 1:
                    v ^= basis[j]
            coord[v] = c
        K = self.K
        phi = list(d['phi'])
        assert len(phi) == 3
        self.XI = []
        self.EPS = []
        for g in G:
            gi = self.inv[g]
            xi_row, eps_row = [], []
            for l in range(nV):
                l0 = _rho_apply(gi[1], l)
                c = coord[l0]
                xi_row.append((c & (K - 1), (c >> m) & (K - 1), (c >> (2 * m)) & (K - 1)))
                eps_row.append(tuple(-1 if _popc(phi[k] & l0) & 1 else 1 for k in range(3)))
            assert len(set(xi_row)) == nV
            self.XI.append(xi_row)
            self.EPS.append(eps_row)
        Phi = phi[0] ^ phi[1] ^ phi[2]
        self.svec = []
        for part in range(3):
            s = []
            for a in range(K):
                v = 0
                for j in range(m):
                    if a >> j & 1:
                        v ^= basis[part * m + j]
                s.append(-1 if _popc(Phi & v) & 1 else 1)
            self.svec.append(s)
        self._classify()
        self._burnside()
        self._families()

    # -------------------------------------------------------------------------------------- structure
    def _classify(self):
        """Outer tensor of every block triple; realized kernels; Moebius coefficients."""
        N, K, nV, order = self.N, self.K, self.nV, self.order
        stats = {}
        realized = {}
        self.sunflowers = []  # alive sunflower block triples (targets for the exact entry checks)
        bad = 0
        A, B, C = self.blocksets
        for u in range(order):
            for v in range(order):
                for w in range(order):
                    cov = [0] * N
                    for c in A[u]:
                        cov[c] += 1
                    for c in B[v]:
                        cov[c] += 1
                    for c in C[w]:
                        cov[c] += 1
                    if 2 in cov:
                        stats['double'] = stats.get('double', 0) + 1
                        continue
                    acc = {}
                    for l in range(nV):
                        xu, xv, xw = self.XI[u][l], self.XI[v][l], self.XI[w][l]
                        key = (xu[1], xu[2], xv[2], xv[0], xw[0], xw[1])
                        acc[key] = acc.get(key, 0) + self.EPS[u][l][0] * self.EPS[v][l][1] * self.EPS[w][l][2]
                    alive = any(acc.values())
                    kern = frozenset(c for c in range(N) if cov[c] == 3)
                    if not kern:
                        typ = 'row' if u == v == w else 'cross'
                        if typ == 'row':
                            assert alive
                        elif alive:
                            bad += 1
                    else:
                        typ = f'sunflower{len(kern)}'
                        if alive:
                            realized[kern] = realized.get(kern, 0) + 1
                            self.sunflowers.append((u, v, w))
                    typ += '_alive' if alive else '_killed'
                    stats[typ] = stats.get(typ, 0) + 1
        assert bad == 0, 'a cross partition triple survives'
        allK = set()
        for k_ in realized:
            for r in range(1, len(k_) + 1):
                allK.update(frozenset(s) for s in combinations(sorted(k_), r))
        cK = {}
        for k_ in sorted(allK, key=lambda s: (len(s), sorted(s))):
            cK[k_] = (1 - sum(c for s, c in cK.items() if s < k_)) if k_ in realized else 0
        for k_ in realized:
            assert sum(c for s, c in cK.items() if s <= k_) == 1
        for g in self.G:
            for k_, c in cK.items():
                assert cK.get(frozenset(g[0][x] for x in k_), 0) == c
        self.cK = {k_: c for k_, c in cK.items() if c}
        self.triple_stats = dict(sorted(stats.items()))
        self.realized_profile = {}
        for k_ in realized:
            self.realized_profile[len(k_)] = self.realized_profile.get(len(k_), 0) + 1
        declared = {frozenset(k): c for k, c in self.d.get('corrections', [])}
        assert declared == self.cK or not self.strict, 'declared correction kernels do not match the support'

    def _burnside(self):
        """Product count as a polynomial in t = q + 1 (Burnside over Gamma; main plus corrections)."""
        def cycles(p, dom):
            dom = set(dom)
            seen_, nc = set(), 0
            for c in dom:
                if c in seen_:
                    continue
                nc += 1
                x = c
                while x not in seen_:
                    seen_.add(x)
                    x = p[x]
            return nc
        poly = {}
        for gi, g in enumerate(self.G):
            fixV = sum(1 for l in range(self.nV) if self.rho_tab[gi][l] == l)
            e = cycles(g[0], range(self.N))
            poly[e] = poly.get(e, 0) + F(fixV, self.order)
            for k_ in self.cK:
                if frozenset(g[0][x] for x in k_) == k_:
                    e2 = cycles(g[0], set(range(self.N)) - k_)
                    poly[e2] = poly.get(e2, 0) + F(fixV, self.order)
        self.poly = {e: c for e, c in poly.items() if c}
        declared = {int(e): F(c) for e, c in self.d.get('count_polynomial', {}).items()}
        assert declared == self.poly or not self.strict, 'declared count polynomial does not match Burnside'

    def _families(self):
        """Gamma-orbits of kernels (main family first), each with its stabiliser and partition classes."""
        reps = [frozenset()]
        seen = set()
        for k_ in sorted(self.cK, key=lambda s: (len(s), sorted(s))):
            if k_ in seen:
                continue
            reps.append(k_)
            seen.update(frozenset(g[0][x] for x in k_) for g in self.G)
        self.families = [Family(self, k_) for k_ in reps]
        total = {}
        for f in self.families:
            for e, c in f.polynomial().items():
                total[e] = total.get(e, 0) + c
        assert {e: c for e, c in total.items() if c} == self.poly, 'partition count differs from Burnside'

    def count(self, q):
        return sum(f.count(q + 1) for f in self.families)

    def audit(self):
        return dict(group_order=self.order, rows=len(self.rows), sheets=self.nV, N=self.N,
                    block_triples=self.triple_stats, realized_kernels_by_size=self.realized_profile,
                    corrections={str(len(k)): sum(1 for x in self.cK if len(x) == len(k)) for k in self.cK},
                    moebius=sorted({(len(k), c) for k, c in self.cK.items()}),
                    families=[dict(kernel=sorted(f.kernel), stabiliser=len(f.H), partition_classes=len(f.classes)) for f in self.families],
                    count_polynomial={str(e): str(c) for e, c in sorted(self.poly.items(), reverse=True)})


class Family:
    """H-orbits of (l, i), i on D = complement of the kernel, H = stabiliser of the kernel in Gamma."""

    def __init__(self, sup, kernel):
        self.sup = sup
        self.kernel = kernel
        self.c = 1 if not kernel else sup.cK[kernel]
        self.H = [gi for gi, g in enumerate(sup.G) if frozenset(g[0][x] for x in kernel) == kernel]
        self.D = [c for c in range(sup.N) if c not in kernel]
        pos = {c: j for j, c in enumerate(self.D)}
        self.hperm = [tuple(pos[sup.G[gi][0][c]] for c in self.D) for gi in self.H]
        nD = len(self.D)
        classes = {}
        for pi in _set_partitions(nD):
            if pi in classes:
                continue
            orbit = set()
            for p in self.hperm:
                img = [0] * nD
                for j in range(nD):
                    img[p[j]] = pi[j]
                orbit.add(_normalize(img))
            assert min(orbit) == pi
            for o in orbit:
                classes[o] = pi
        self.classes = []
        for pi in sorted(set(classes.values())):
            k = max(pi) + 1
            stab, bperms = [], []
            for h, p in zip(self.H, self.hperm):
                img = [0] * nD
                for j in range(nD):
                    img[p[j]] = pi[j]
                if _normalize(img) == pi:
                    bp = [None] * k  # block b of pi -> block of the image coordinates
                    for j in range(nD):
                        bp[pi[j]] = pi[p[j]]
                    stab.append(h)
                    bperms.append(tuple(bp))
            fix = 0
            for h, bp in zip(stab, bperms):
                if bp == tuple(range(k)):
                    fix += math.factorial(k) * sum(1 for l in range(sup.nV) if sup.rho_tab[h][l] == l)
            assert fix % len(stab) == 0
            self.classes.append(dict(pi=pi, k=k, stab=stab, bperms=bperms, orbits=fix // len(stab)))
        self._reps = {}

    def count(self, t):
        return sum(math.comb(t, c['k']) * c['orbits'] for c in self.classes)

    def polynomial(self):
        """Exact count polynomial in t (sum of binom(t, k) |O_pi|), as {exponent: Fraction}."""
        poly = {}
        for c in self.classes:
            coeffs = [F(1)]  # binom(t, k) = t (t-1) ... (t-k+1) / k!
            for j in range(c['k']):
                coeffs = [F(0)] + coeffs
                for e in range(len(coeffs) - 1):
                    coeffs[e] -= j * coeffs[e + 1]
            for e, a in enumerate(coeffs):
                if a:
                    poly[e] = poly.get(e, 0) + a * c['orbits'] / math.factorial(c['k'])
        return {e: a for e, a in poly.items() if a}

    def reps(self, ci):
        """Sorted orbit representatives (sigma, l, |stabiliser|) of H_pi on Sym(k) x V for class ci."""
        if ci in self._reps:
            return self._reps[ci]
        import numpy as np
        c = self.classes[ci]
        k, nV, sup = c['k'], self.sup.nV, self.sup
        sig = np.array(list(permutations(range(k))), dtype=np.int64).reshape(-1, k)
        S, L = sig.shape[0], nV
        weights = k ** np.arange(k - 1, -1, -1, dtype=np.int64)
        base = (sig @ weights) * nV
        codes = (base[:, None] + np.arange(nV, dtype=np.int64)[None, :]).ravel()
        cmin = codes.copy()
        stabcount = np.zeros(codes.shape, dtype=np.int64)
        for h, bp in zip(c['stab'], c['bperms']):
            # sigma' = sigma o bp^{-1}: sigma'[bp[b]] = sigma[b]
            img = np.empty_like(sig)
            img[:, list(bp)] = sig
            lt = np.array(sup.rho_tab[h], dtype=np.int64)
            cg = ((img @ weights) * nV)[:, None] + lt[None, :]
            cg = cg.ravel()
            np.minimum(cmin, cg, out=cmin)
            stabcount += cg == codes
        sel = np.nonzero(cmin == codes)[0]
        reps = []
        for idx in sel:
            code = int(codes[idx])
            sc, l = divmod(code, nV)
            sg = []
            for _ in range(k):
                sc, dgt = divmod(sc, k)
                sg.append(dgt)
            reps.append((tuple(sg[::-1]), l, int(stabcount[idx])))
        reps.sort()
        assert len(reps) == c['orbits'], 'orbit listing does not match Burnside'
        self._reps[ci] = reps
        return reps


class Packet:
    """The square scheme <K q^n> of one second-order packet at q, with lazy exact coefficients."""

    def __init__(self, sup, q):
        if type(q) is not int or q < 1:
            raise ValueError('q must be a positive integer')
        self.sup = sup
        self.q = q
        self.t = t = q + 1
        self.n = sup.K * q ** sup.n
        self.inner = q ** sup.n
        counts = [f.count(t) for f in sup.families]
        self.fam_ends = []
        acc = 0
        for c in counts:
            acc += c
            self.fam_ends.append(acc)
        self.rank = acc
        assert _poly_eval(sup.poly, t) == self.rank, 'unranking count differs from Burnside'
        self.class_ends = []
        for f in sup.families:
            ends, a = [], 0
            for c in f.classes:
                a += math.comb(t, c['k']) * c['orbits']
                ends.append(a)
            self.class_ends.append(ends)

    @lru_cache(65536)
    def unrank(self, term):
        """term -> (family index, l, i (tuple over coordinates; None on the kernel), |stabiliser|)."""
        if not 0 <= term < self.rank:
            raise IndexError(term)
        fi = bisect_right(self.fam_ends, term)
        idx = term - (self.fam_ends[fi - 1] if fi else 0)
        f = self.sup.families[fi]
        ends = self.class_ends[fi]
        ci = bisect_right(ends, idx)
        idx -= ends[ci - 1] if ci else 0
        c = f.classes[ci]
        sub, orb = divmod(idx, c['orbits'])
        values = _comb_unrank(sub, c['k'], self.t)
        sigma, l, stab = f.reps(ci)[orb]
        i = [None] * self.sup.N
        for j, cc in enumerate(f.D):
            i[cc] = values[sigma[c['pi'][j]]]
        return fi, l, tuple(i), stab

    def coefficient_scale(self, fi, stab):
        """Scalar of the product: |orbit| / |Gamma| = 1 / |stab|, times -c_K (q+1)^|K| for corrections."""
        f = self.sup.families[fi]
        s = F(1, stab)
        if f.kernel:
            s *= -f.c * self.t ** len(f.kernel)
        return s

    def _split(self, idx):
        a, r = divmod(idx, self.inner)
        digits = []
        for _ in range(self.sup.n):
            r, dgt = divmod(r, self.q)
            digits.append(dgt)
        return a, digits[::-1]

    def factor_entry(self, mode, term, row, col):
        """Exact coefficient in standard coordinates: U reads A, V reads B, W writes C = AB directly."""
        if mode not in (0, 1, 2) or not (0 <= row < self.n and 0 <= col < self.n):
            raise IndexError((mode, row, col))
        fi, l, i, stab = self.unrank(term)
        sup, q, t = self.sup, self.q, self.t
        kernel = sup.families[fi].kernel
        if mode == 2:
            row, col = col, row  # W_out[i, k] = w'[k, i]
        a, rd = self._split(row)
        b, kd = self._split(col)
        # leg: (block not read, row-block, column-block, xi row component, xi column component)
        leg, rcomp, ccomp, part = ((0, 1, 2, 2), (1, 2, 0, 0), (2, 0, 1, 1))[mode]
        value = F(0)
        for gi, r in enumerate(sup.rows):
            if not kernel <= sup.blocksets[leg][gi]:
                continue
            xi = sup.XI[gi][l]
            if xi[rcomp] != a or xi[ccomp] != b:
                continue
            term_v = F(sup.EPS[gi][l][leg])
            for p, cc in enumerate(r[rcomp]):  # completion E on the row index
                j = i[cc]
                if j == q:
                    term_v = -term_v
                elif j != rd[p]:
                    term_v = F(0)
                    break
            if not term_v:
                continue
            for p, cc in enumerate(r[ccomp]):  # f_j(k) = [j = k] - 1/(q+1) on the column index
                term_v *= (1 if i[cc] == kd[p] else 0) - F(1, t)
            value += term_v
        value *= sup.svec[part][b]
        if mode == 2:
            value *= self.coefficient_scale(fi, stab)
        return value

    # -------------------------------------------------------------------------------------- checks
    def _local_sum(self, kinds):
        """sum_j prod of the per-leg local functions at one coordinate (exact); kinds: ('E', r) | ('f', k)."""
        q, t = self.q, self.t
        acc = F(0)
        for j in range(t):
            v = F(1)
            for kind, x in kinds:
                if kind == 'E':
                    v *= -1 if j == q else (1 if j == x else 0)
                else:
                    v *= (1 if j == x else 0) - F(1, t)
                if not v:
                    break
            acc += v
        return acc

    def packet_entry(self, x, y, z, drop_corrections=False):
        """Exact value of the full standard tensor at (A[x], B[y], C[z]) summed over ALL products, through the
        orbit sum (1/|Gamma|) sum over every (K, l, i), factorized coordinate by coordinate."""
        sup, t = self.sup, self.t
        (xr, xc), (yr, yc), (zr, zc) = x, y, z
        legs = []
        for mode, (r_, c_) in enumerate(((xr, xc), (yr, yc), (zc, zr))):
            leg, rcomp, ccomp, part = ((0, 1, 2, 2), (1, 2, 0, 0), (2, 0, 1, 1))[mode]
            a, rd = self._split(r_)
            b, kd = self._split(c_)
            legs.append((leg, rcomp, ccomp, part, a, rd, b, kd))
        cache = {}
        total = F(0)
        for f in sup.families:
            if drop_corrections and f.kernel:
                continue
            kernels = {frozenset(g[0][x] for x in f.kernel) for g in sup.G}
            for kern in kernels:
                scale = F(1) if not kern else F(-f.c * t ** len(kern))
                for l in range(sup.nV):
                    per = []
                    for (leg, rcomp, ccomp, part, a, rd, b, kd) in legs:
                        lst = []
                        for gi, r in enumerate(sup.rows):
                            if not kern <= sup.blocksets[leg][gi]:
                                continue
                            xi = sup.XI[gi][l]
                            if xi[rcomp] != a or xi[ccomp] != b:
                                continue
                            fn = [None] * sup.N
                            for p, cc in enumerate(r[rcomp]):
                                fn[cc] = ('E', rd[p])
                            for p, cc in enumerate(r[ccomp]):
                                fn[cc] = ('f', kd[p])
                            lst.append((sup.EPS[gi][l][leg] * sup.svec[part][b], fn))
                        per.append(lst)
                    for s0, f0 in per[0]:
                        for s1, f1 in per[1]:
                            for s2, f2 in per[2]:
                                prod_v = F(s0 * s1 * s2)
                                for cc in range(sup.N):
                                    if cc in kern:
                                        continue
                                    kinds = tuple(sorted(k for k in (f0[cc], f1[cc], f2[cc]) if k is not None))
                                    if kinds not in cache:
                                        cache[kinds] = self._local_sum(kinds)
                                    prod_v *= cache[kinds]
                                    if not prod_v:
                                        break
                                total += scale * prod_v
        return total / sup.order


@lru_cache(None)
def support_object(logical):
    raw = _resources.materialize(logical).read_bytes()
    return Support(json.loads(raw), hashlib.sha256(raw).hexdigest())


@lru_cache(None)
def packet(logical, q):
    return Packet(support_object(logical), q)


class SecondOrderSquare:
    """Root format: one packet at q, optionally restricted to n <= K q^n (zero padding)."""

    def __init__(self, data):
        assert data['format'] == FORMAT and data['coefficient_field'] == 'Q'
        self.data = data
        self.support_path = data['support']
        self.q = data['q']
        self.packet = packet(self.support_path, self.q)
        self.full_n = self.packet.n
        self.n = data['n']
        assert self.full_n == data['full_n'] and 1 <= self.n <= self.full_n
        self.rank = self.packet.rank
        assert self.rank == data['rank'], 'second-order packet rank mismatch'

    def factor_entry(self, mode, term, row, col):
        if mode not in (0, 1, 2) or not (0 <= term < self.rank and 0 <= row < self.n and 0 <= col < self.n):
            raise IndexError((mode, term, row, col))
        return self.packet.factor_entry(mode, term, row, col)

    def certificate(self):
        return self.data


def load_certificate(data):
    return SecondOrderSquare(data)


def squares(engine):
    """All second-order squares reachable from a coefficient engine (root or nested 'cw' recipes)."""
    from .general_square import MixedSquare, Ordinary
    out = []

    def walk(x):
        if isinstance(x, SecondOrderSquare):
            out.append(x)
        elif isinstance(x, MixedSquare):
            walk(x.outer)
            walk(x.leaf)
        elif isinstance(x, Ordinary):
            for name in ('child', 'left', 'right'):
                if hasattr(x, name):
                    walk(getattr(x, name))
    walk(engine)
    return out
