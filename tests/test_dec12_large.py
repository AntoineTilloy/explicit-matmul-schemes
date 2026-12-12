"""December 2026 large-size entries: S_q quotient units, larger RS supports, 120-row power-12 CW support."""
from fractions import Fraction
import itertools
import json
import random

import numpy as np
import pytest

import cwschemes
from cwschemes._engine import strassen_packet as sp, sq_quotient as sqq
from cwschemes._engine.general_square import MixedSquare

TARGETS = {
    524288: 3426890305183713,
    1048576: 21572029865554638,  # re-priced by the finalizer on the merged size-65,536 leaf (was 21650377062314430)
    8388608: 5204923958729694208,
    16777216: 35200738357813261504,
    240619650: 42501298345826806923264,
    240945152: 42501298345826806923264,
    528108169: 319065772307490039453444,
    536870912: 319065772307490039453444,
    5125781250: 140709678577782536854974087,  # re-priced by the finalizer on the merged size-3,456 leaf (was 140709678612683631942951207)
    5873299070: 174449211009120179071170507,
    5905580032: 174449211009120179071170507,
    8053063680: 407048159021280417832731183,
    12310160190: 1237940039285380274899124224,
}


def label_row(m, S):
    K = [((1 << m) - 1) << (m * j) for j in range(3)]
    s0 = sum(1 << i for i in S[0])
    s1 = sum(1 << i for i in S[1]) << m
    s2 = sum(1 << i for i in S[2]) << 2 * m
    return (s0 | (K[2] & ~s2), (K[0] & ~s0) | s1, (K[1] & ~s1) | s2)


def greedy_support(m, gens, ts=(1, 2)):
    """Deterministic greedy G-invariant free support (whole orbits accepted if the audit passes)."""
    G = sqq.closure(gens, m)
    rows = []
    for t in ts:
        labs = list(itertools.combinations(range(m), t))
        for S in itertools.product(labs, repeat=3):
            orb = {sqq.act_row(g, label_row(m, S), m) for g in G}
            if len(orb) != len(G) or any(o in rows for o in orb):
                continue
            try:
                sp.audit(rows + sorted(orb), m)
            except AssertionError:
                continue
            rows = rows + sorted(orb)
    return rows


Z3 = [[1, 2, 0]]
S3 = [[1, 2, 0], [1, 0, 2]]


@pytest.mark.parametrize('gens,counts', [(Z3, {1: 49, 2: 4208, 3: 70731}), (S3, {1: 30, 2: 2260, 3: 36594})])
def test_small_units_counts_and_complete_tensor(gens, counts):
    rows = greedy_support(3, gens)
    assert len(rows) == 12
    for q, expected in counts.items():
        u = sqq.StrassenQuotientUnit(q, rows, 3, gens)
        # counts recorded by the independent verifier of the track (own enumeration of term orbits)
        assert u.rank == expected
        rec = sqq.check(u, samples=6, seed=q)
        assert rec['burnside_trimmed'] == str(expected) and rec['exact_unit_entries']['passed']
        if q <= 2:
            e2e = sqq.end_to_end(u)
            assert e2e['passed'] and e2e['nonzero_entries'] == e2e['expected_nonzero_entries']


def test_bad_groups_are_rejected():
    rows = greedy_support(3, Z3)
    with pytest.raises(AssertionError, match='invariant'):
        sqq.StrassenQuotientUnit(2, rows[:-1], 3, Z3)
    fixed = label_row(3, ((0, 1, 2), (0, 1, 2), (0, 1, 2)))
    with pytest.raises(AssertionError):
        sqq.StrassenQuotientUnit(2, rows + [fixed], 3, Z3)
    with pytest.raises(ValueError):
        sqq.StrassenQuotientUnit(2, rows, 3, [[0, 0, 1]])


def test_unit_inside_mixed_square_complete_tensor():
    """One S3 unit (2 products of <8>) under a one-product outer: the unused orbit product gets zero input."""
    rows = greedy_support(3, S3)
    spec = sqq.StrassenQuotientUnit(2, rows, 3, S3).spec()
    s = MixedSquare(dict(kind='classical', n=1), dict(kind='classical', n=8), [spec], 8, 0)
    assert s.rank == 2260 and s.used == [1]
    n = 8
    U, V, W = (np.array([[int(s.factor_entry(mode, t, i, j)) for i in range(n) for j in range(n)]
                         for t in range(s.rank)], dtype=np.float64) for mode in range(3))
    T = np.einsum('ta,tb,tc->abc', U, V, W)
    target = np.zeros((n * n,) * 3)
    for i, k, j in itertools.product(range(n), repeat=3):
        target[i * n + k, k * n + j, i * n + j] = 1
    assert (T == target).all()


def test_real_quotient_units_and_round_trips():
    e = cwschemes.load(8388608)._engine
    (unit,) = e.packets
    assert isinstance(unit, sqq.StrassenQuotientUnit) and unit.order == 21 and len(unit.rows) == 50
    assert unit.rank == 5204923958729694208 == sqq.burnside_counts(unit)[1] and e.used == [48]
    assert sqq.burnside_counts(unit)[0] == (9 ** 21 + 6 * 9 ** 3 + 14 * 9 ** 9) // 21
    rng = random.Random(5)
    for t in [0, unit.rank - 1] + [rng.randrange(unit.rank) for _ in range(20)]:
        s = unit.unrank(t)
        assert unit.rank_of(s) == t
        g = unit.Gc[rng.randrange(21)]
        moved = [0] * 21
        for i in range(21):
            moved[g[i]] = s[i]
        assert unit.rank_of(tuple(moved)) == t
    sq16 = cwschemes.load(16777216)._engine
    assert [len(p.rows) for p in sq16.packets] == [156, 156] and sq16.leaves == 24
    assert sq16.packets[0].rank == 15615237518694585344 == (9 ** 21 + 6 * 9 ** 3) // 7 - 16046642950038025
    q1 = sqq.StrassenQuotientUnit(1, unit.support_rows, 7, unit.generators)
    assert q1.rank == 19953
    rec = sqq.end_to_end(q1)
    assert rec['passed'] and rec['products'] == 50


def test_catalogue_ranks_and_thresholds():
    e = {int(r['n']): int(r['rank']) for r in cwschemes.catalogue()}
    for n, target in TARGETS.items():
        assert e[n] <= target, n
    assert e[240619650] == e[240945152] and e[536870912] == e[528108169]
    for n in (240619650, 240945152):
        assert e[n] ** 10 < n ** 27
    build = json.loads((cwschemes._resources.DATA.parents[2] / 'checks/dec12_large/build.json').read_text()) \
        if (cwschemes._resources.DATA.parents[2] / 'checks/dec12_large/build.json').exists() else None
    if build is not None:
        thr = build['sub_2_7_threshold_for_242121642_rank']
        n, r = int(thr['smallest_n']), int(thr['rank'])
        assert r == e[240619650] and (n - 1) ** 27 <= r ** 10 < n ** 27


def test_new_supports_load_and_audit():
    s = cwschemes.load(524288)
    assert [len(p.rows) for p in s._engine.packets] == [120] * 3 and s._engine.leaves == 0
    assert isinstance(s.coefficient('U', 0, 0, 0), Fraction)
    e = cwschemes.load(536870912)._engine
    assert [len(p.rows) for p in e.packets] == [3550, 3550, 3550, 3546] and e.leaves == 0
    assert e.packets[0].witness['weight_classes'] == [1, 32, 272, 806, 1328, 806, 272, 32, 1]
    assert all(p.compression == 'zero-trimmed-v1' for p in e.packets)
    assert e.rank < 4 * 9 ** 24


def test_quotient_spec_tampering_is_rejected():
    rows = greedy_support(3, Z3)
    spec = sqq.StrassenQuotientUnit(2, rows, 3, Z3).spec()
    bad = dict(spec, rank=spec['rank'] - 1)
    with pytest.raises(AssertionError, match='rank'):
        MixedSquare(dict(kind='classical', n=1), dict(kind='classical', n=8), [bad], 8, 0)
    bad = dict(spec, compression='zero-trimmed-quotient-v2')
    with pytest.raises(ValueError):
        MixedSquare(dict(kind='classical', n=1), dict(kind='classical', n=8), [bad], 8, 0)
