"""Rectangular LITA family (restrictions of odd LITA) and the square entries rebuilt with it (dec12 small)."""
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
import json
import random

import numpy as np
import pytest

import cwschemes
from cwschemes import _resources
from cwschemes._engine.rect_lita_family import RectLITAFamily, source_digests
from cwschemes._engine.rectangular_square import Recipe
from cwschemes._engine.sources import lita_rect_current as fam

P = 2 ** 31 - 1
# Receipts live in the repository checkout, next to tests/ (not in the installed package).
REPO = Path(__file__).resolve().parents[1]
CHANGED = json.loads((REPO / 'checks' / 'dec12_small.json').read_text())


def _primes(count, start=(1 << 20) - 1):
    out, x = [], start
    while len(out) < count:
        if all(x % d for d in range(2, int(x ** 0.5) + 1)):
            out.append(x)
        x -= 2
    return out


def exact_identity(n, products):
    """Full tensor identity sum_r c_r u_r(A) v_r(B) w_r(Z) = tr(A B Z) over Q (CRT with a rigorous bound)."""
    nI, nJ, nK = n
    den = 1
    for p in products:
        den = den * p[3].denominator // gcd(den, p[3].denominator)
    mult = [int(p[3] * den) for p in products]
    dense = []
    for slot, size in ((0, nI * nJ), (1, nJ * nK), (2, nK * nI)):
        M = np.zeros((len(products), size), dtype=np.int64)
        for r, p in enumerate(products):
            for k, x in p[slot]:
                M[r, k] = x
        dense.append(M)
    U, V, W = dense
    bound = den + sum(abs(m) * int(np.abs(U[r]).max()) * int(np.abs(V[r]).max()) * int(np.abs(W[r]).max())
                      for r, m in enumerate(mult))
    expected = np.zeros((nI * nJ, nJ * nK * nK * nI), dtype=np.int64)
    for i, j, k in product(range(nI), range(nJ), range(nK)):
        expected[i * nJ + j, (j * nK + k) * (nK * nI) + k * nI + i] = 1
    modulus = 1
    for p in _primes(60):
        if modulus > 2 * bound:
            break
        modulus *= p
        Um = ((U % p) * (np.array(mult, dtype=object) % p)[:, None] % p).astype(np.float64)
        KR = ((V % p)[:, :, None] * (W % p)[:, None, :]).reshape(len(products), -1) % p
        T = np.zeros(expected.shape, dtype=np.float64)
        for s in range(0, len(products), 4096):
            T = (T + Um[s:s + 4096].T @ KR[s:s + 4096].astype(np.float64)) % p
        if not np.array_equal(T.astype(np.int64), expected * (den % p) % p):
            return False
    assert modulus > 2 * bound
    return True


@pytest.mark.parametrize('t', list(product((-1, 0, 1), repeat=3)))
def test_family_rank_counted_equals_closed_form(t):
    for D in (5, 6):
        n, products = fam.rect_lita(D, t)
        assert n == tuple(2 * D + x for x in t)
        assert len(products) == fam.rect_lita_rank(D, t)


@pytest.mark.parametrize('t', [(0, 1, 1), (0, 0, 1), (0, 0, 0), (-1, 0, 0), (-1, 1, 0), (-1, -1, -1)])
def test_family_exact_tensor_identity(t):
    n, products = fam.rect_lita(5, t)
    assert exact_identity(n, products)


def test_family_corrupted_control_fails():
    n, products = fam.rect_lita(5, (0, 0, 1))
    bad = [list(p) for p in products]
    u = dict(bad[7][0])
    k0 = next(iter(u))
    u[k0] += 1
    bad[7][0] = tuple(sorted(u.items()))
    assert not exact_identity(n, bad)


def test_family_small_cases_rejected():
    with pytest.raises(ValueError):
        fam.rect_lita(4, (-1, 0, 0))
    with pytest.raises(ValueError):
        fam.rect_lita(3, (0, 0, 0))


def _random_eval(term, rank, dims, seed):
    rng = random.Random(seed)
    nI, nJ, nK = dims
    A = [[rng.randrange(P) for _ in range(nJ)] for _ in range(nI)]
    B = [[rng.randrange(P) for _ in range(nK)] for _ in range(nJ)]
    C = [[0] * nK for _ in range(nI)]
    for t in range(rank):
        u, v, w = term(t)
        a = sum(A[i][j] * x.numerator * pow(x.denominator, -1, P) for (i, j), x in u.items()) % P
        b = sum(B[j][k] * x.numerator * pow(x.denominator, -1, P) for (j, k), x in v.items()) % P
        for (i, k), x in w.items():
            C[i][k] = (C[i][k] + a * b * x.numerator * pow(x.denominator, -1, P)) % P
    return C == [[sum(A[i][j] * B[j][k] for j in range(nJ)) % P for k in range(nK)] for i in range(nI)]


@pytest.mark.parametrize('D,t', [(5, (0, 1, 1)), (6, (-1, 0, 1)), (7, (1, 1, 1))])
def test_engine_op_matches_generator_and_multiplies(D, t):
    leaf = RectLITAFamily(D, t, *source_digests(), fam.rect_lita_rank(D, t))
    assert leaf.count() == fam.rect_lita_rank(D, t)
    assert _random_eval(leaf.term, leaf.rank, leaf.dims, D)
    with pytest.raises(ArithmeticError):
        RectLITAFamily(D, t, *source_digests(), fam.rect_lita_rank(D, t) - 1).count()
    with pytest.raises(ValueError):
        RectLITAFamily(D, t, '0' * 64, source_digests()[1], fam.rect_lita_rank(D, t))


def test_small_uneven_strassen_recipe_with_family_leaves():
    """Built through the engine: n = 21 = 11 + 10 with the same leaf types as the catalogue sizes 4D+1."""
    from cwschemes._engine.general_square import primitive
    from cwschemes._engine.sources import lita_odd_current
    import hashlib
    D = 5
    p, q = 2 * D + 1, 2 * D
    fac = primitive(2, 7)
    import io
    arrays = {}
    for m, ax in enumerate('uvw'):
        ptr, idx, num, den = [0], [], [], []
        for r in range(7):
            for i in range(4):
                v = Fraction(fac[m][i][r])
                if v:
                    idx.append(i); num.append(v.numerator); den.append(v.denominator)
            ptr.append(len(idx))
        arrays.update({ax + '_indptr': np.array(ptr, np.int64), ax + '_indices': np.array(idx, np.int32),
                       ax + '_numerators': np.array(num, np.int64), ax + '_denominators': np.array(den, np.int64)})
    arrays['metadata_json'] = np.asarray(json.dumps(dict(tensor=[2, 2, 2], rank=7, coefficient_field='Q')))
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    raw = buf.getvalue()
    digest = hashlib.sha256(raw).hexdigest()
    path = _resources.root() / 'test_dec12_strassen.npz'
    path.write_bytes(raw)

    fam_sha, odd_sha = source_digests()
    nodes = {}

    def leaf(dims):
        for t in product((0, 1), repeat=3):
            if tuple(2 * D + x for x in t) == tuple(dims):
                key = 'fam%d%d%d' % t
                if t == (1, 1, 1):
                    nodes[key] = dict(operation='lita_odd_current', tensor=list(dims), rank=fam.rect_lita_rank(D, t),
                                      source_sha256=hashlib.sha256(open(lita_odd_current.__file__, 'rb').read()).hexdigest())
                else:
                    nodes[key] = dict(operation='lita_rect_family', tensor=list(dims), rank=fam.rect_lita_rank(D, t),
                                      D=D, t=list(t), source_sha256=fam_sha, odd_source_sha256=odd_sha)
                return key
        raise KeyError(dims)
    from cwschemes._engine.rectangular_square import EDGES
    nodes['outer'] = dict(operation='qcsr', tensor=[2, 2, 2], rank=7, file='test_dec12_strassen.npz', sha256=digest)
    import cwschemes._engine.rectangular_square as rs
    old = rs._resources.materialize
    rs._resources.materialize = lambda logical: _resources.root() / logical if logical == 'test_dec12_strassen.npz' else old(logical)
    try:
        outer = rs.Node(nodes['outer'], None, None)
        children = []
        for r in range(7):
            forms = outer.term(r)
            need = []
            for vertex in range(3):
                maxima = []
                for mode, edge in enumerate(EDGES):
                    if vertex in edge:
                        k = edge.index(vertex)
                        maxima.append(max(p if c[k] == 0 else q for c in forms[mode]))
                need.append(min(maxima))
            children.append(leaf(need))
        rank = sum(nodes[c]['rank'] for c in children)
        nodes['root'] = dict(operation='uneven_strassen', tensor=[p + q] * 3, rank=rank, children=children,
                             outer='outer', p=p, q=q)
        recipe = Recipe(dict(format='exact-rectangular-recipe-v1', coefficient_field='Q', tensor=[p + q] * 3,
                             rank=rank, root='root', nodes=nodes, primitive_identity_basis='test'))
        assert rank == 112 * (D + 1) * D * (D - 1) // 6 + 108 * D * D + 154 * D + 12
        assert recipe.audit()['rectangular_lita_family_ranks_counted']
        term = lambda t: recipe.root.term(t)
        assert _random_eval(term, rank, (p + q,) * 3, 21)
    finally:
        rs._resources.materialize = old


def test_changed_entries_load_and_have_family_leaves():
    assert CHANGED is not None
    merge = REPO / 'checks' / 'dec12_final' / 'merge_summary.json'
    winner = {t['n']: t['winner'] for t in json.loads(merge.read_text())['table']}
    for rec in CHANGED['entries']:
        n = int(rec['n'])
        s = cwschemes.load(n)
        if winner[str(n)] != 'small':  # finalizer merge: the mid branch certified a strictly smaller rank here
            assert s.rank < int(rec['new_rank'])
            continue
        assert s.rank == int(rec['new_rank']) < int(rec['old_rank'] or 10 ** 30)
        spec = json.loads(_resources.prepare(s.record['root_object']).read_text())
        if spec['format'] != 'exact-rectangular-recipe-v1':  # 685, 686: CW square with re-closed remainder blocks
            spec = dict(nodes={k: v for r in spec['replacement_ordinary_recipes'] for k, v in r['nodes'].items()})
        else:
            assert spec['tensor'] == [n, n, n]
        uses = any(v['operation'] == 'lita_rect_family' for v in spec['nodes'].values())
        assert uses == (rec['recipe']['source'] == 'family improvement')


def test_verify_81_counts_family_leaves():
    from cwschemes.verify import verify
    out = verify(81)
    assert out['rank'] == '195252'
    checks = out['rectangular_composition_checks']
    assert checks['rectangular_lita_family_objects'] >= 2 and checks['rectangular_lita_family_ranks_counted']
