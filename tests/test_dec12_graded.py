"""Dec 12 graded entries: certified interpolation node counts and the (23,7) packet.

The node count of a full-balanced graded packet may come from a stored
balanced-shape multiplier certificate (see docs/dec12_graded.md); the engine
re-derives it from the puzzle rows and potentials. Without a certificate the
count is the crude 3td+1, as before.
"""
from fractions import Fraction
import copy
import functools
import json
import numpy as np
import pytest
import cwschemes
from cwschemes import _resources
from cwschemes._engine.graded_packet_core import GradedPacket, certify_total_grade
from cwschemes._engine.graded_square import load_certificate

C1_NAT = 61824963926467154607577478621859448520988554355302234359653728256
C1_CROP = 44014643168028352270054649864027318833587914968077400825329748254
C2_NAT = 100112361183118554288120594598685905958912145767184767373017088
C2_CROP = 96819914811227532080841019732136683281618700090492637004359062
R1 = 3 * 3155 * 7 ** 198
R2 = 2 * 17308 * 7 ** 189

# Anderson-Le (5,4) puzzle with its optimal degree-18 grading (checks/graded/grading).
ROWS_5_4 = ["2132", "2221", "2322", "3111", "3312"]
POT_5_4 = [[0, -6, 4, -11, 3], [0, 3, -2, 11, 1], [0, 3, -2, 0, -4]]
CERT_5_4 = dict(kind='balanced-shape-multipliers-v1',
                multipliers=dict(lam=['-4', '0', '3'], mu=['7', '0', '2'], nu=['4', '7', '0']),
                orientation_bounds=['13/3', '19/3', '19/3'], total_grade_bound=17)
PRIMES = (1048573, 1048571, 1048559)


def root_data(n):
    record = next(r for r in cwschemes.catalogue() if int(r['n']) == n)
    return json.loads(_resources.raw_object(record['root_object']))


def small_packet(evaluations=None, certificate=CERT_5_4):
    packet = GradedPacket(ROWS_5_4, POT_5_4, 1, family='full_balanced_interpolation', t=1,
                          allow_q1_control=True, degree_certificate=certificate)
    if evaluations is not None:
        # Negative controls only: force a node count the engine would not choose.
        packet.interpolation_degree = evaluations - 1
        packet.evaluations = evaluations
        packet.rank = evaluations * packet.column_count
    packet.slot_geometry = functools.lru_cache(None)(packet.slot_geometry)
    return packet


@functools.lru_cache(None)
def factor_matrix(evaluations, mode):
    """Coefficient matrix (terms x slots) from the engine's own coefficient function."""
    packet = small_packet(evaluations)
    return [[packet.coefficient(mode, term, slot, 0, 0) for slot in range(packet.capacity)]
            for term in range(packet.rank)]


def direct_sum_identity(evaluations):
    """Sum_terms U[t,i] V[t,j] W[t,k] == [i=j=k] over all slot triples, modulo three primes."""
    mats = [factor_matrix(evaluations, mode) for mode in range(3)]
    slots = len(mats[0][0])
    for p in PRIMES:
        def red(x):
            return x.numerator % p * pow(x.denominator % p, -1, p) % p
        U, V, W = (np.array([[red(x) for x in row] for row in M], dtype=np.int64) for M in mats)
        for k in range(slots):
            T = ((U * W[:, [k]]) % p).T @ V % p
            want = np.zeros((slots, slots), dtype=np.int64)
            want[k, k] = 1
            if not np.array_equal(T, want):
                return False
    return True


def exact_max_grade_t1():
    """Brute-force maximal total grade of a surviving off-diagonal block triple at t=1."""
    packet = small_packet()
    masks = [[sum(1 << j for j, ch in enumerate(r) if ch == str(h + 1)) for r in ROWS_5_4] for h in range(3)]
    slots = [packet.slot_rows(s) for s in range(packet.capacity)]

    def grade(slot, h):
        return sum(POT_5_4[(h + o) % 3][r] for r, o in slot)
    best = 0
    for U in slots:
        for V in slots:
            for W in slots:
                if U == V == W:
                    continue
                if all(masks[o][a] & masks[(o + 1) % 3][b] == masks[o][a] & masks[(o + 2) % 3][c]
                       == masks[(o + 1) % 3][b] & masks[(o + 2) % 3][c]
                       for (a, o), (b, _), (c, _) in zip(U, V, W)):
                    best = max(best, grade(U, 0) + grade(V, 1) + grade(W, 2))
    return best


def test_small_certificate_replay_and_default():
    packet = small_packet()
    assert packet.evaluations == 18 and packet.degree == 18
    assert packet.degree_certificate['crude_bound'] == 54
    plain = GradedPacket(ROWS_5_4, POT_5_4, 1, family='full_balanced_interpolation', t=1, allow_q1_control=True)
    assert plain.evaluations == 3 * 18 + 1 and 'degree_certificate' not in plain.binding()


def test_e2e_certified_node_count():
    # 18 nodes (certificate) instead of 55 (3td+1): exact direct sum with the engine's coefficients.
    assert small_packet().evaluations == 18
    assert direct_sum_identity(18)


def test_e2e_fails_one_node_below_true_maximum():
    gmax = exact_max_grade_t1()
    assert gmax == 3 and gmax + 1 <= 18
    assert direct_sum_identity(gmax + 1)
    assert not direct_sum_identity(gmax)


def test_certificate_corruptions_rejected():
    bad = copy.deepcopy(CERT_5_4)
    bad['multipliers']['lam'][0] = '-5'
    with pytest.raises(ValueError, match='do not replay'):
        small_packet(certificate=bad)
    bad = copy.deepcopy(CERT_5_4)
    bad['orientation_bounds'] = ['4', '19/3', '19/3']
    with pytest.raises(ValueError, match='do not replay'):
        small_packet(certificate=bad)
    bad = copy.deepcopy(CERT_5_4)
    bad['total_grade_bound'] = 16
    with pytest.raises(ValueError, match='total bound'):
        small_packet(certificate=bad)
    bad = copy.deepcopy(CERT_5_4)
    bad['multipliers']['mu'][0] = 7.0
    with pytest.raises(ValueError):
        small_packet(certificate=bad)
    with pytest.raises(ValueError, match='full_balanced'):
        GradedPacket(ROWS_5_4, POT_5_4, 2, [1, 0, 0, 0, 0], family='profile_interpolation', degree_certificate=CERT_5_4)
    corrupted = [list(x) for x in POT_5_4]
    corrupted[0][1] += 1
    with pytest.raises(ValueError):
        certify_total_grade(ROWS_5_4, corrupted, 1, CERT_5_4)


def test_c1_entries():
    for n in (C1_NAT, C1_CROP):
        scheme = cwschemes.load(n)
        assert scheme.rank == R1
        audit = scheme._engine.audit()
        cert = audit['packet']['degree_certificate']
        assert cert['orientation_bounds'] == ['478/5'] * 3 and cert['surviving_component_triples'] == [535] * 3
        assert cert['total_grade_bound'] == 3154 and cert['crude_bound'] == 3 * 11 * 203
        assert audit['packet']['interpolation_factor'] == 3155 and audit['batches'] == 3
        assert audit['strict_sub265'] and R1 ** 20 < n ** 53
    assert (C1_CROP - 1) ** 53 <= R1 ** 20
    assert cwschemes.load(C1_NAT)._engine.square.natural_n == C1_NAT == 96 * 9 ** 12 * 6 ** 66


def test_c1_without_certificate_keeps_old_rank():
    data = root_data(C1_NAT)
    del data['packet']['degree_certificate']
    with pytest.raises(ValueError, match='do not replay'):
        load_certificate(data)
    data['packet']['expected']['interpolation_factor'] = 6700
    data['packet']['expected']['rank'] = str(6700 * 7 ** 198)
    data['rank'] = str(3 * 6700 * 7 ** 198)
    assert load_certificate(data).rank == 3 * 6700 * 7 ** 198


def test_c2_entries_and_outer():
    for n in (C2_NAT, C2_CROP):
        scheme = cwschemes.load(n)
        assert scheme.rank == R2 and scheme.rank ** 20 < n ** 53
        audit = scheme._engine.audit()
        cert = audit['packet']['degree_certificate']
        assert cert['orientation_bounds'] == ['641'] * 3 and cert['surviving_component_triples'] == [1775] * 3
        assert cert['total_grade_bound'] == 17307 and cert['crude_bound'] == 3 * 9 * 1056
        assert audit['packet']['capacity'] == 34439671351676133332304256262246582 and audit['batches'] == 2
        mixed, = audit['mixed_outers']
        assert mixed['n'] == 138 * 8 ** 12 and mixed['outer_recipe_rank'] == 934011
        assert mixed['packet_products_used'] == [323156, 323156, 287699] and mixed['leftover_products'] == 0
        assert mixed['rank'] == 3 * 22527768312183649740712054999744512
        with pytest.raises(OverflowError, match='slot sum'):
            scheme.coefficient('U', 0, 0, 0)
    assert (C2_CROP - 1) ** 53 <= R2 ** 20 and C2_NAT == 138 * 8 ** 12 * 6 ** 63


def test_c2_outer_corruptions_rejected():
    data = root_data(C2_NAT)
    bad = copy.deepcopy(data)
    bad['outer']['bases'][0]['mixed_square']['packets'] = bad['outer']['bases'][0]['mixed_square']['packets'][:2]
    with pytest.raises((ValueError, AssertionError)):
        load_certificate(bad)
    bad = copy.deepcopy(data)
    bad['outer']['bases'][0]['mixed_square']['rank'] = str(3 * 22527768312183649740712054999744512 - 1)
    with pytest.raises(ValueError, match='do not replay'):
        load_certificate(bad)
    bad = copy.deepcopy(data)
    bad['packet']['potentials'][0][1] += 1
    with pytest.raises(ValueError):
        load_certificate(bad)
