"""dec12_mid: second-order A_4 and S_3 x S_3 packets, the eight-product Z4 unit and the closure entries."""
import json
import random
from fractions import Fraction as F
from pathlib import Path

import pytest

from cwschemes import catalogue, load
from cwschemes._engine import second_order_checks as so
from cwschemes._engine import z4_checks
from cwschemes._engine.general_square import Ordinary
from cwschemes._engine.second_order_packet import Packet, packet, support_object
from cwschemes._engine.z4_quotient import _unit, units

RECEIPT = Path(__file__).resolve().parents[1] / 'checks' / 'dec12_mid.json'
# finalizer merge: per size the smallest rank among the four December branches (small wins some 253..686 sizes)
MERGE = Path(__file__).resolve().parents[1] / 'checks' / 'dec12_final' / 'merge_summary.json'


def B(q):
    t = q + 1
    return (16 * t**6 + 96 * t**5 + 6 * t**4 + 12 * t**3 + 8 * t**2) // 3


def C(q):
    t = q + 1
    return (2 * t**9 + 18 * t**8 + 36 * t**7 + 9 * t**6 + 63 * t**5 + 54 * t**4 + 7 * t**3 + 9 * t**2) // 9


def R8p(q):
    return (q**9 + 18 * q**8 + 144 * q**7 + 528 * q**6 + 881 * q**5 + 474 * q**4 + 70 * q**3 - 4 * q**2) // 4


def a4():
    return load(1024)._engine.support_path


def s3():
    return load(8192)._engine.support_path


def closed(p):
    cf = p.sup.d['closed_form']
    return cf['numerator_t_descending'], cf['denominator']


def test_support_audits_and_counts():
    pa, ps = packet(a4(), 2), packet(s3(), 2)
    ra, rs = so.audit(pa, closed(pa)), so.audit(ps, closed(ps))
    assert ra['group_order'] == 12 and ra['block_triples']['cross_killed'] == 36 and 'cross_alive' not in ra['block_triples']
    assert rs['group_order'] == 36 and rs['moebius'] == [(1, 1), (2, -1)]
    for q in range(1, 40):
        assert Packet(pa.sup, q).rank == B(q) and Packet(ps.sup, q).rank == C(q)


def test_a4_full_identity_q2():
    p = packet(a4(), 2)
    assert p.rank == 11958
    assert so.full_twisted_identity(p)['exact']
    assert so.standard_random(p, seed=3)['passed']


def test_s3s3_identities_small_q():
    assert so.full_twisted_identity(packet(s3(), 1))['exact']
    p = packet(s3(), 2)
    assert p.rank == 29190
    assert so.standard_random(p, trials=1, seed=5)['passed']


def test_negative_controls():
    assert not so.full_twisted_identity(packet(a4(), 2), corrupt=True)['exact']
    assert not so.packet_entries(packet(a4(), 16), samples=3, seed=16, drop_corrections=True)['passed']
    assert not so.packet_entries(packet(s3(), 16), samples=3, seed=16, drop_corrections=True)['passed']
    d = dict(support_object(a4()).d)
    d['phi'] = [0, 0, 0]
    with pytest.raises(AssertionError):
        type(support_object(a4()))(d)


def test_exact_entries_at_catalogue_q():
    assert so.packet_entries(packet(a4(), 16), samples=6, seed=7)['passed']
    assert so.packet_entries(packet(s3(), 32), samples=3, seed=7)['passed']


def test_bordering_and_padding_exact():
    leaf = dict(kind='cw', n=4, certificate=dict(format='cw-second-order-square-v1', coefficient_field='Q',
                                                 coefficient_generator='second_order_packet.load_certificate',
                                                 n=4, full_n=4, q=1, rank=B(1), support=a4()))
    rng = random.Random(1)
    for rec, n in ((dict(kind='peel', n=5, child=leaf), 5), (dict(kind='pad', n=3, child=leaf), 3)):
        o = Ordinary(rec)
        assert o.rank == B(1) + (3 * 16 + 3 * 4 + 1 if n == 5 else 0)
        A = [[rng.randint(-5, 5) for _ in range(n)] for _ in range(n)]
        Bm = [[rng.randint(-5, 5) for _ in range(n)] for _ in range(n)]
        Cm = [[F(0)] * n for _ in range(n)]
        for t in range(o.rank):
            a = sum(o.factor_entry(0, t, i, j) * A[i][j] for i in range(n) for j in range(n))
            if not a:
                continue
            b = sum(o.factor_entry(1, t, i, j) * Bm[i][j] for i in range(n) for j in range(n))
            if not b:
                continue
            for i in range(n):
                for j in range(n):
                    Cm[i][j] += a * b * o.factor_entry(2, t, i, j)
        assert Cm == [[sum(A[i][k] * Bm[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def test_eight_product_unit():
    s = load(16384)
    us = units(s._engine)
    assert len(us) == 6 and s.rank == 6 * R8p(16)
    u = us[0]
    assert len(u.rows) == 8 and u.rank == R8p(16) and u.input_character == 'odd'
    rec = z4_checks.audit(u)
    assert rec['support_rows'] == 32 and rec['row_orbits'] == 8 and rec['kept_patterns'] == 2091
    # exact packet entries at q = 16 and q = 14 are run by `cwschemes verify`; here the same objects at q = 2
    small = _unit(2, u.support_path, u.relations_path, 'odd')
    assert small.rank == R8p(2)
    assert z4_checks.audit(small)['unquotiented_rank'] == '93376'
    assert z4_checks.packet_identity(small, samples=4, seed=2)['passed']  # orbit lemma: run by `cwschemes verify`
    assert not z4_checks.packet_identity(small, samples=4, seed=2, perturb=1)['passed']


def test_catalogue_entries_match_receipt():
    rec = json.loads(RECEIPT.read_text())
    cat = {int(e['n']): e for e in catalogue()}
    winner = {int(t['n']): t['winner'] for t in json.loads(MERGE.read_text())['table']}
    for e in rec['entries']:
        if winner[e['n']] == 'mid':
            assert int(cat[e['n']]['rank']) == e['new_rank']
        else:  # another branch certified a strictly smaller rank at this size
            assert int(cat[e['n']]['rank']) < e['new_rank']
        if e['old_rank'] is not None:
            assert e['new_rank'] < e['old_rank']
    for n in (253, 257, 793, 970, 2025, 4000, 10976, 32768, 65536):
        s = load(n)
        assert s.rank == int(cat[n]['rank'])
        assert isinstance(s.coefficient('W', s.rank - 1, n - 1, n - 1), F)
