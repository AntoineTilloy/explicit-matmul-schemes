#!/usr/bin/env python3
"""Register the December 2026 large-size improvements (n = 524,288 to 2.7e13).

Three verified research inputs, no search:
  * larger tripartite Ruzsa-Szemeredi sets (rs_corner): S_q packet supports at powers 24, 27, 30, 36;
  * symmetry-quotient units of S_q packets (wild_asymptotic): F21 and Z7 invariant power-21 supports;
  * the 120-row power-12 CW support (cw_large), used through the existing pair-schur-v1 packet path.
Every support is audited, every square is assembled with the package's own MixedSquare and reloaded
from its canonical bytes before anything is written.

Usage, from the repository root, with the package sources on the path:
    PYTHONPATH=src python checks/dec12_large/build_dec12_large.py --rs DIR [--write]
DIR holds the RS witness files rs_m<L>_<size>.txt and their summary.json (rs_corner/final).
"""
import argparse
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time

sys.set_int_max_str_digits(0)
REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
LITA_COMMIT = '472a79fbc8248423a97bebb3aacbc89e769b9b3e'
INPUTS = {
    'supp_F21_v3.json': 'cf7c987de01d4756814f009f2b1df2203e8b4374ebc8a1f3b4e35d738d708e6c',
    'supp_Z7_v2.json': 'fcc958c40cdc2e05b721b53c1c7105ee48c1a5f1e20bf5978c940d10959d9d44',
    'N12_120_A4reg.txt': '563ecca75078dfc1a1af02da2a7d0805ee96b60dc3fadcc81cea51787e8ace5b',
    'S_N21.json': '288846df83b2352572a46fd715365f942bbc3a4ae68ff064220a45a36783f66d',
}
CONVENTION = ('Labels of weight class t are the t-subsets of range(m) in lexicographic order; row (t,a,b,c) has '
              'A = S0(a) + K2 - S2(c), B = K0 - S0(a) + S1(b), C = K1 - S1(b) + S2(c), with K_j the coordinates '
              'of kind j and S_j the label subset placed on K_j.')


def sha(raw): return hashlib.sha256(raw).hexdigest()
def canonical(data): return (json.dumps(data, sort_keys=True, separators=(',', ':')) + '\n').encode()
def pretty(data): return json.dumps(data, indent=2) + '\n'


def log10_int(v):
    shift = max(0, v.bit_length() - 53)
    return math.log10(v >> shift) + shift * math.log10(2)


def eff_exp(n, r): return log10_int(r) / log10_int(n)


def read_input(name):
    raw = (HERE / 'inputs' / name).read_bytes()
    assert sha(raw) == INPUTS[name], f'input hash mismatch: {name}'
    return raw


def boundary_pruned_rows(rows, m, keep):
    """The catalogue's middle-weight pruning: keep classes t ordered by |2t - m|, then t, in stored order."""
    if keep == len(rows):
        return [tuple(r) for r in rows]
    K0 = (1 << m) - 1
    by_t = {t: [] for t in range(m + 1)}
    for r in rows:
        by_t[(r[0] & K0).bit_count()].append(tuple(r))
    kept = []
    for t in sorted(range(m + 1), key=lambda t: (abs(2 * t - m), t)):
        need = keep - len(kept)
        if need <= 0:
            break
        kept.extend(by_t[t][:need])
    assert len(kept) == keep
    return kept


def diagonal_rows(m, classes):
    K = [((1 << m) - 1) << (m * j) for j in range(3)]
    out = []
    for t, cl in sorted(classes.items(), key=lambda kv: int(kv[0])):
        for S in cl:
            s0 = sum(1 << i for i in S[0])
            s1 = sum(1 << i for i in S[1]) << m
            s2 = sum(1 << i for i in S[2]) << 2 * m
            assert len(S[0]) == len(S[1]) == len(S[2]) == int(t)
            out.append((s0 | (K[2] & ~s2), (K[0] & ~s0) | s1, (K[1] & ~s1) | s2))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rs', type=Path, required=True)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    start = time.monotonic()
    sys.path.insert(0, str(REPO / 'src'))
    sys.path.insert(0, str(REPO / 'checks/sq'))
    from export_sq import rs_set, rows_from_rs, cross_triples
    from cwschemes import _resources
    for logical in _resources.index()['paths']:
        if logical.startswith('seeds/'):
            _resources.materialize(logical)
    from cwschemes._engine import strassen_packet as sp, sq_quotient as sqq
    from cwschemes._engine.general_square import MixedSquare, load_certificate
    from cwschemes._engine.schur_compression import SchurPacket
    from cwschemes._engine.scheme import CompactPacket
    from cwschemes._engine.sources import lita_current

    catalogue = json.loads((REPO / 'catalogue.json').read_text())
    cat = {int(r['n']): r for r in catalogue}

    def root_doc(n):
        raw = gzip.decompress((REPO / f"src/cwschemes/data/objects/{cat[n]['root_object']}.gz").read_bytes())
        assert sha(raw) == cat[n]['root_object']
        return json.loads(raw)

    # ------------------------------------------------------------------ RS witnesses -> S_q supports
    summary = json.loads((args.rs / 'summary.json').read_text())['rs']
    witness_hashes = {}

    def rs_witness(L):
        f = args.rs / summary[str(L)]['file']
        raw = f.read_bytes()
        witness_hashes[f.name] = sha(raw)
        R = [tuple(map(int, line.split())) for line in raw.decode().splitlines() if line.strip() and not line.startswith('#')]
        assert len(R) == summary[str(L)]['size']
        rs_set(R, L)
        return R

    supports, rs_record, rs_sets_out = {}, {}, {}
    for m in (8, 9, 10, 12):
        N = 3 * m
        sets = {str(math.comb(m, t)): [list(r) for r in rs_witness(math.comb(m, t))] for t in range(m + 1)}
        rows = rows_from_rs(sets, m)
        witness = sp.audit(rows, m)
        rec = dict(power=N, m=m, products=len(rows), weight_classes=witness['weight_classes'],
                   rs_sizes={k: len(v) for k, v in sets.items()},
                   rows_sha256=sha(canonical([list(r) for r in rows])), package_audit=witness)
        if N <= 30:
            rec['independent_cross_triple_enumeration'] = cross_triples(rows, N)
            assert rec['independent_cross_triple_enumeration'] == dict(diagonal=len(rows), off_diagonal=0)
            rs_sets_out[str(N)] = dict(power=N, m=m, products=len(rows), convention=CONVENTION, rs_sets=sets)
        else:
            rec['independent_cross_triple_enumeration'] = 'not run (O(M^2) at M = 373,359); rows rebuilt from RS witnesses, each checked as a tripartite RS set'
        supports[N] = rows
        rs_record[str(N)] = rec
    assert [len(supports[N]) for N in (24, 27, 30, 36)] == [3550, 12314, 41594, 373359]

    def wild(name):
        d = json.loads(read_input(name))
        m = d['n']
        assert all(g[0] == g[1] == g[2] for g in d['gens']), 'quotient units need a diagonal group'
        return m, [g[0] for g in d['gens']], diagonal_rows(m, d['classes'])

    F21 = wild('supp_F21_v3.json')
    Z7 = wild('supp_Z7_v2.json')
    a4_rows = [tuple(map(int, line.split())) for line in read_input('N12_120_A4reg.txt').decode().splitlines() if line.strip()]
    assert len(a4_rows) == 120
    s21 = json.loads(read_input('S_N21.json'))
    s21_rows = [tuple(r) for r in s21['rows']]
    assert sp.audit(s21_rows, 7)['weight_classes'] == [1, 22, 168, 371, 371, 168, 22, 1]
    assert cross_triples(s21_rows, 21) == dict(diagonal=1124, off_diagonal=0)
    s18_rows = [tuple(r) for r in root_doc(8388608)['packets'][0]['rows']]
    assert len(s18_rows) == 364

    # ------------------------------------------------------------------ packet specs
    def sq_spec(q, rows, m):
        return sp.StrassenPacket(q, rows, m, sp.COMPRESSION).spec()

    def cw4_spec(q, rows):
        schur = SchurPacket(q, rows, 4)
        plain = CompactPacket(q, rows, 4, patched=True)
        if schur.rank < plain.rank:
            return dict(q=q, m=4, rows=[list(r) for r in rows], patched=True, rank=schur.rank, compression='pair-schur-v1')
        return dict(q=q, m=4, rows=[list(r) for r in rows], patched=True, rank=plain.rank)

    def unit_spec(q, support):
        m, gens, rows = support
        return sqq.StrassenQuotientUnit(q, rows, m, gens).spec()

    lita_src = sha(Path(lita_current.__file__).read_bytes())
    assert lita_src == sha((REPO / 'sources/lita_current.py').read_bytes())

    def lita(k):
        rk = lita_current.lita_rank(k)
        node = dict(children=[], commit=LITA_COMMIT, operation='lita_current', rank=rk, source_sha256=lita_src,
                    tensor=[k, k, k])
        nid = sha(json.dumps(node, sort_keys=True).encode())
        return dict(kind='cw', n=k, certificate=dict(
            coefficient_field='Q', format='exact-rectangular-recipe-v1', n=k, nodes={nid: node},
            construction=f'Current LITA row-column aggregation scheme at size {k} (github.com/khoruzhii/lita, revision 472a79f, rank {rk}), indexed from the pinned generator sources/lita_current.py.',
            primitive_identity_basis='Pinned current LITA construction theorem with hash-bound indexed coefficients; see sources/lita_current.py.',
            rank=rk, root=nid, tensor=[k, k, k]))

    l8 = root_doc(524288)['outer_recipe']
    assert l8 == dict(kind='product', n=8, left=dict(kind='lille', n=4, rank=48), right=dict(kind='lille', n=2, rank=7))
    l4 = dict(kind='lille', n=4, rank=48)
    exp16 = root_doc(1048576)['outer_recipe']
    exp32 = root_doc(536870912)['outer_recipe']
    assert (exp16['n'], exp32['n']) == (16, 32)
    cw = lambda n, cert: dict(kind='cw', n=n, certificate=cert)
    classical = lambda n: dict(kind='classical', n=n)

    built = {}

    def square(outer, leaf, specs, n, leftover):
        s = MixedSquare(outer, leaf, specs, n, leftover)
        data = s.certificate()
        restored = load_certificate(json.loads(canonical(data)))
        assert (restored.n, restored.rank, restored.used, restored.leaves) == (s.n, s.rank, s.used, s.leaves)
        return s, data

    def register(n, s, data, target, construction, support, source, recipe):
        old = int(cat[n]['rank'])
        assert s.n == n and s.rank <= target and s.rank < old, (n, s.rank, target, old)
        built[n] = dict(square=s, data=data, target=target, construction=construction, support=support,
                        source=source, recipe=recipe)

    # 524,288 = 8 * 16^4: <8;336> on three 120-row power-12 pair-Schur packets (q=16), no leaf
    a4_16 = cw4_spec(16, a4_rows)
    s, d = square(l8, classical(16 ** 4), [a4_16] * 3, 524288, 0)
    register(524288, s, d, 3426890305183713,
             'Exact finite CW composition: <8;336> outer with 3 Pair-Schur power-12 packets on the 120-row A4-regular support (q=16), no leaf',
             'Balanced power-12 CW support with 120 rows (regular A4 symmetry) and pair-schur-v1', 'cw_large C3',
             '<8;336> x 3 x P120(16)')
    # 1,048,576 = 16 * 16^4: explicit <16;2236>, 18 such packets and 76 size-65,536 leaves
    leaf65536 = cw(65536, root_doc(65536))
    s, d = square(exp16, leaf65536, [a4_16] * 18, 1048576, 76)
    register(1048576, s, d, 21650377062314430,
             'Exact finite CW composition: explicit size-16 outer (rank 2,236) with 18 Pair-Schur power-12 packets on the 120-row A4-regular support (q=16) and 76 size-65,536 leaves',
             'Balanced power-12 CW support with 120 rows (regular A4 symmetry) and pair-schur-v1', 'cw_large C3',
             '<16;2236> x (18 x P120(16) + 76 x R(65536))')
    cert_1m = d

    # 8,388,608 = 4 * 8^7: <4;48> on ONE F21-quotient unit (50 products) of the S_8 power-21 packet
    u_f21 = unit_spec(8, F21)
    s, d = square(l4, classical(8 ** 7), [u_f21], 8388608, 0)
    register(8388608, s, d, 5204923958729694208,
             'Strassen-tensor S_q quotient unit: <4;48> outer on one F21-quotient unit of the power-21 S_8 packet (1,050-row F21-invariant support, 50 orbit products), no leaf',
             'F21-invariant tripartite RS support (weight classes 147, 378, 378, 147) with free row action, zero-trimmed Burnside count (zero-trimmed-quotient-v1)',
             'wild_asymptotic C2', '<4;48> x U_F21(8)')

    # 2,097,152 = 8 * 8^6 leaf: the cheaper of <8;336> on one pruned power-18 S_8 packet and Strassen x R(2^20)
    s_a, d_a = square(l8, classical(8 ** 6), [sq_spec(8, boundary_pruned_rows(s18_rows, 6, 336), 6)], 2097152, 0)
    s_b, d_b = square(classical(1), dict(kind='product', n=2 ** 21, left=dict(kind='lille', n=2, rank=7),
                                         right=cw(2 ** 20, cert_1m)), [], 2 ** 21, 1)
    leaf21, leaf21_how = (cw(2 ** 21, d_a), '<8;336> x one pruned power-18 S_8 packet (336 of 364 rows)') if s_a.rank <= s_b.rank \
        else (cw(2 ** 21, d_b), 'Strassen x R(1,048,576)')
    leaf21_rank = min(s_a.rank, s_b.rank)
    # 16,777,216 = 8 * 8^7: <8;336>, two Z7-quotient units (312 products) and 24 leaves <2^21>
    u_z7 = unit_spec(8, Z7)
    s, d = square(l8, leaf21, [u_z7] * 2, 16777216, 24)
    register(16777216, s, d, 35200738357813261504,
             f'Strassen-tensor S_q quotient units: <8;336> outer with two Z7-quotient units of the power-21 S_8 packet (1,092-row Z7-invariant support, 156 orbit products each) and 24 size-2,097,152 leaves ({leaf21_how})',
             'Z7-invariant tripartite RS support (weight classes 21, 147, 378, 378, 147, 21) with free row action, zero-trimmed Burnside count (zero-trimmed-quotient-v1)',
             'wild_asymptotic C1', f'<8;336> x (2 x U_Z7(8) + 24 x R(2^21)), R(2^21) = {leaf21_rank}')

    # 242,121,642 = 42 * 7^8: LITA(42) in 9 power-24 S_7 packets (8 full, last pruned)
    S24 = supports[24]
    for n in (240945152, 240619650):
        specs = [sq_spec(7, S24, 8)] * 8 + [sq_spec(7, boundary_pruned_rows(S24, 8, 30251 - 8 * 3550), 8)]
        s, d = square(lita(42), classical(7 ** 8), specs, n, 0)
        register(n, s, d, 42501298345826806923264,
                 'Padding of the size-242,121,642 Strassen-tensor S_q packet scheme: current LITA size-42 outer (rank 30,251) in 8 full and 1 boundary-pruned zero-trimmed power-24 S_7 packets (3,550-product RS support)',
                 'Tripartite Ruzsa-Szemeredi sets per weight class (RS(28)=272, RS(56)=806, RS(70)=1328) with zero-trimmed-v1',
                 'rs_corner C4', 'LITA(42) x (8 x P24(7) + P24(7)|1851 rows), padded from 42*7^8')
    # 536,870,912 = 32 * 8^8: explicit <32;14196> in 4 power-24 S_8 packets (3 full, last pruned)
    for n in (536870912, 528108169):
        specs = [sq_spec(8, S24, 8)] * 3 + [sq_spec(8, boundary_pruned_rows(S24, 8, 14196 - 3 * 3550), 8)]
        s, d = square(exp32, classical(8 ** 8), specs, n, 0)
        pad = 'Padding of the size-536,870,912 ' if n < 536870912 else ''
        register(n, s, d, 319065772307490039453444,
                 f'{pad}Strassen-tensor S_q packets: explicit size-32 outer (rank 14,196) in 3 full and 1 boundary-pruned zero-trimmed power-24 S_8 packets (3,550-product RS support)',
                 'Tripartite Ruzsa-Szemeredi sets per weight class (RS(28)=272, RS(56)=806, RS(70)=1328) with zero-trimmed-v1',
                 'rs_corner C3', '<32;14196> x (3 x P24(8) + P24(8)|3546 rows)')
    S27 = supports[27]
    # 5,905,580,032 = 44 * 8^9: LITA(44) in 3 power-27 S_8 packets
    for n in (5905580032, 5873299070):
        specs = [sq_spec(8, S27, 9)] * 2 + [sq_spec(8, boundary_pruned_rows(S27, 9, 34478 - 2 * 12314), 9)]
        s, d = square(lita(44), classical(8 ** 9), specs, n, 0)
        pad = 'Padding of the size-5,905,580,032 ' if n < 5905580032 else ''
        register(n, s, d, 174449211009120179071170507,
                 f'{pad}Strassen-tensor S_q packets: current LITA size-44 outer (rank 34,478) in 2 full and 1 boundary-pruned zero-trimmed power-27 S_8 packets (12,314-product RS support)',
                 'Tripartite Ruzsa-Szemeredi sets per weight class (RS(36)=372, RS(84)=1716, RS(126)=4032) with zero-trimmed-v1',
                 'rs_corner C6', 'LITA(44) x (2 x P27(8) + P27(8)|9850 rows)')
    # 8,053,063,680 = 60 * 8^9: LITA(60) in 7 power-27 S_8 packets
    specs = [sq_spec(8, S27, 9)] * 6 + [sq_spec(8, boundary_pruned_rows(S27, 9, 83174 - 6 * 12314), 9)]
    s, d = square(lita(60), classical(8 ** 9), specs, 8053063680, 0)
    register(8053063680, s, d, 407048159021280417832731183,
             'Strassen-tensor S_q packets: current LITA size-60 outer (rank 83,174) in 6 full and 1 boundary-pruned zero-trimmed power-27 S_8 packets (12,314-product RS support)',
             'Tripartite Ruzsa-Szemeredi sets per weight class (RS(36)=372, RS(84)=1716, RS(126)=4032) with zero-trimmed-v1',
             'rs_corner C5', 'LITA(60) x (6 x P27(8) + P27(8)|9290 rows)')
    # 12,310,160,190 <= 44 * 7^10: LITA(44) in one pruned power-30 S_7 packet
    s, d = square(lita(44), classical(7 ** 10), [sq_spec(7, boundary_pruned_rows(supports[30], 10, 34478), 10)], 12310160190, 0)
    register(12310160190, s, d, 1237940039285380274899124224,
             'Padding of the size-12,428,910,956 Strassen-tensor S_q packet scheme: current LITA size-44 outer (rank 34,478) in 1 boundary-pruned zero-trimmed power-30 S_7 packet (from the 41,594-product RS support)',
             'Tripartite Ruzsa-Szemeredi sets per weight class (RS(45)=612, RS(120)=3524, RS(210)=9578, RS(252)=14076) with zero-trimmed-v1',
             'rs_corner C7', 'LITA(44) x P30(7)|34478 rows, padded from 44*7^10')
    # 5,125,781,250 = 30 * 15^7: cw_large C4 recipe tree
    z4_15 = root_doc(6750)['unit']
    assert z4_15['q'] == 15 and z4_15['compression'] == 'z4-quotient-v1'
    s, d = square(dict(kind='lille', n=3, rank=23), dict(kind='pad', n=3375, child=cw(3456, root_doc(3456))),
                  [z4_15] * 3, 10000, 2)
    assert s.rank == 89845605975
    s, d = square(exp16, cw(10000, d), [cw4_spec(10, a4_rows)] * 18, 160000, 76)
    assert s.rank == 161101328483802
    s, d = square(lita(30), cw(160000, d), [cw4_spec(20, a4_rows)] * 99, 4782969, 9)
    assert s.rank == 1265074539261711579
    s, d = square(lita(36), cw(4782969, d), [sq_spec(9, s21_rows, 7)] * 17, 170859375, 558)
    assert s.rank == 17696831102399371979385
    cat_m7_15 = root_doc(5125781250)['packets'][0]
    assert (cat_m7_15['q'], cat_m7_15['m'], len(cat_m7_15['rows'])) == (15, 7, 5865)
    s, d = square(lita(30), cw(170859375, d), [cat_m7_15] * 2, 5125781250, 159)
    register(5125781250, s, d, 140709678612683631942951207,
             'Exact finite CW composition: current LITA size-30 outer (rank 11,889) with 2 power-21 CW packets (q=15, 5,865 rows) and 159 size-170,859,375 leaves, rebuilt from zero-trimmed power-21 S_9 packets, 120-row power-12 Pair-Schur packets (q=20, 10) and Z4(15) units',
             'Catalogue power-21 CW support; leaves: 1,124-row power-21 S_q support (zero-trimmed-v1), 120-row A4-regular power-12 CW support (pair-schur-v1), Z4 units',
             'cw_large C4', 'LITA(30) x (2 x P21cw(15) + 159 x [LITA(36) x (17 x S21(9) + 558 x [LITA(30) x (99 x P120(20) + 9 x [<16> x (18 x P120(10) + 76 x [<3;23> x (3 x Z4(15) + 2 x R(3456)|3375)])])])])')
    # Re-priced with the larger supports (more spare rows, more pruning)
    s, d = square(lita(28), classical(9 ** 9), [sq_spec(9, boundary_pruned_rows(S27, 9, 9846), 9)], 10847773692, 0)
    register(10847773692, s, d, int(cat[10847773692]['rank']) - 1,
             'Strassen-tensor S_q packets: current LITA size-28 outer (rank 9,846) in 1 boundary-pruned zero-trimmed power-27 S_9 packet (from the 12,314-product RS support)',
             'Tripartite Ruzsa-Szemeredi sets per weight class (RS(36)=372, RS(84)=1716, RS(126)=4032) with zero-trimmed-v1',
             'rs_corner supports, re-priced', 'LITA(28) x P27(9)|9846 rows')
    half = boundary_pruned_rows(S27, 9, 19666 // 2)
    for n in (13947137604, 13468840704):
        s, d = square(lita(36), classical(9 ** 9), [sq_spec(9, half, 9)] * 2, n, 0)
        pad = 'Padding of the size-13,947,137,604 ' if n < 13947137604 else ''
        register(n, s, d, int(cat[n]['rank']) - 1,
                 f'{pad}Strassen-tensor S_q packets: current LITA size-36 outer (rank 19,666) in 2 boundary-pruned zero-trimmed power-27 S_9 packets of 9,833 products (from the 12,314-product RS support)',
                 'Tripartite Ruzsa-Szemeredi sets per weight class (RS(36)=372, RS(84)=1716, RS(126)=4032) with zero-trimmed-v1',
                 'rs_corner supports, re-priced', 'LITA(36) x 2 x P27(9)|9833 rows')
    rows36 = boundary_pruned_rows(supports[36], 12, 323156)
    for n, q in ((6597069766656, 8), (27113235502176, 9)):
        s, d = square(lita(96), classical(q ** 12), [sq_spec(q, rows36, 12)], n, 0)
        register(n, s, d, int(cat[n]['rank']) - 1,
                 f'Strassen-tensor S_q packets: current LITA size-96 outer scheme (rank 323,156) in 1 boundary-pruned zero-trimmed power-36 S_{q} packet (from the 373,359-product RS support)',
                 'Tripartite Ruzsa-Szemeredi sets per weight class (RS(220)=10681, RS(495)=34650, RS(792)=85770, RS(924)=108729) with zero-trimmed-v1',
                 'rs_corner supports, re-priced', f'LITA(96) x P36({q})|323156 rows')

    # ------------------------------------------------------------------ records
    verification = {
        'sq': 'Exact finite S_q packet supports and rational coefficient access included; cwschemes verify replays the support audit, exact local identity, packet counts and sampled exact packet entries. Independent checks recorded in checks/dec12_large.json. See docs/dec12_large.md for check scope.',
        'quotient': 'Exact finite S_q quotient units and rational coefficient access included; cwschemes verify replays the support audit, group invariance and freeness, exact Burnside counts, orbit-index round trips, sampled exact unit entries and the complete q=1 unit tensor. See docs/dec12_large.md.',
        'cw': 'Exact finite witnesses and rational coefficient access included; cwschemes verify replays the support audits and packet counts. See docs/dec12_large.md and checks/dec12_large.json.',
    }
    objects, records, changes = {}, {}, []
    for n, b in sorted(built.items()):
        raw = canonical(b['data'])
        digest = sha(raw)
        objects[digest] = raw
        kind = 'quotient' if 'quotient' in b['construction'] else ('sq' if 'S_q packet' in b['construction'] else 'cw')
        prov = dict(construction=b['construction'], packet_support=b['support'])
        r = b['square'].rank
        records[str(n)] = dict(format='cwschemes-catalogue-entry-v1', n=str(n), rank=str(r), field='Q',
                               root_object=digest, effective_exponent=eff_exp(n, r), provenance=prov,
                               verification=verification[kind])
        changes.append(dict(n=str(n), old_rank=cat[n]['rank'], new_rank=str(r), target=str(b['target']),
                            relative_change=float(r - int(cat[n]['rank'])) / int(cat[n]['rank']),
                            old_exponent=cat[n]['effective_exponent'], new_exponent=eff_exp(n, r),
                            full_n=str(b['square'].full_n), recipe=b['recipe'], source=b['source'],
                            packet_products_used=b['square'].used, leftover_products=b['square'].leaves,
                            root_object=digest, sub_2_7=r ** 10 < n ** 27))
    lowest = int(records['240619650']['rank'])
    lo, hi = 1, 240619650
    while lo < hi:  # smallest n with R^10 < n^27 for the new rank of the 242,121,642 scheme
        mid = (lo + hi) // 2
        if lowest ** 10 < mid ** 27:
            hi = mid
        else:
            lo = mid + 1
    threshold = lo
    export = dict(status='PASS', script_sha256=sha(Path(__file__).read_bytes()), input_hashes=INPUTS,
                  rs_witness_hashes=witness_hashes, rs_witness_directory='rs_corner/final (atlas:~/maths2612/rs_corner/final)',
                  previous_catalogue_sha256=sha((REPO / 'catalogue.json').read_bytes()),
                  supports=rs_record,
                  quotient_supports={name: dict(m=sup[0], generators=sup[1], rows=len(sup[2]),
                                                rows_sha256=sha(canonical([list(r) for r in sup[2]])))
                                     for name, sup in (('F21', F21), ('Z7', Z7))},
                  leaf_2097152=dict(chosen=leaf21_how, rank=str(leaf21_rank), alternatives=dict(
                      pruned_power18_packet=str(s_a.rank), strassen_times_1048576=str(s_b.rank))),
                  sub_2_7_threshold_for_242121642_rank=dict(rank=str(lowest), smallest_n=str(threshold),
                                                            check='(n-1)^27 <= R^10 < n^27',
                                                            holds=(threshold - 1) ** 27 <= lowest ** 10 < threshold ** 27),
                  changes=changes, seconds=time.monotonic() - start)
    if args.write:
        index_path = REPO / 'src/cwschemes/data/index.json'
        index = json.loads(index_path.read_text())
        for digest, raw in objects.items():
            packed = gzip.compress(raw, compresslevel=9, mtime=0)
            (REPO / f'src/cwschemes/data/objects/{digest}.gz').write_bytes(packed)
            index['objects'][digest] = dict(bytes=len(raw), compressed_bytes=len(packed))
            index['paths'][f'proofs/{digest}.json'] = digest
        index_path.write_text(json.dumps(index, indent=2, sort_keys=True) + '\n')
        updated = [records.get(r['n'], r) for r in catalogue]
        for path in (REPO / 'catalogue.json', REPO / 'src/cwschemes/data/catalogue.json'):
            path.write_text(pretty(updated))
        for r in records.values():
            (REPO / f"schemes/{r['n']}.json").write_text(pretty(r))
        (HERE / 'rs_sets.json').write_text(pretty(rs_sets_out))
        (HERE / 'build.json').write_text(pretty(export))
    print(json.dumps(dict(status=export['status'], changes=[(c['n'], c['old_rank'], c['new_rank']) for c in changes],
                          leaf_2097152=export['leaf_2097152'], threshold=export['sub_2_7_threshold_for_242121642_rank'],
                          seconds=export['seconds'], written=args.write), indent=1))


if __name__ == '__main__':
    main()
