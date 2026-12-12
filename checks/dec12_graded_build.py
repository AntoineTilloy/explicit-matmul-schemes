#!/usr/bin/env python3
"""Build the dec12 graded proof objects and catalogue entries (run from the repo root).

C1: the two (14,6) graded entries get a stored degree certificate (balanced-shape
    multipliers): 3155 interpolation nodes instead of 3td+1 = 6700.
C2: new graded packet on the (23,7) puzzle (degree-1056 potentials, t = 9, q = 6,
    certificate: 17308 nodes instead of 28513) over the outer <138 * 8^12> =
    current LITA(138) served by three references to the S_8 power-36 packet of the
    catalogue entry 6597069766656.
Every count is replayed by the engine (load_certificate) before anything is written.
"""
import gzip, hashlib, json, math, sys
from pathlib import Path

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT / 'src'))
from cwschemes._engine.graded_square import load_certificate  # noqa: E402

DATA = ROOT / 'src/cwschemes/data'
OLD_NAT = '61824963926467154607577478621859448520988554355302234359653728256'
OLD_CROP = '58481954604699954390651197457640736657662025144749186797412271422'
S8_PROOF = 'proofs/176636ee8d103d59563aae84282969969d22c6f9192f605483fca1293b8e4727.json'
S8_RANK = 22527768312183649740712054999744512
S8_ROWS = 323156
LITA_SOURCE_SHA = '8037cafed732c5564c94fd2f39cc2fb161f5befa4f9b24ee9ea570ddbd2116ed'
LITA_COMMIT = '472a79fbc8248423a97bebb3aacbc89e769b9b3e'

ROWS_23_7 = ["2313133", "1111221", "2131122", "2323112", "2121322", "1131231", "1121333", "1122323", "2131312",
             "1322223", "2312112", "1332213", "1322311", "2333213", "1131313", "2322132", "2132333", "2122113",
             "1332133", "1332321", "2313223", "1122231", "2132123"]
POT_23_7 = [[0, -822, -212, 24, -181, -773, -621, -213, -197, -155, -20, -165, -219, 151, -625, 42, -93, -175, -180,
             -212, 129, -455, -174],
            [0, 179, -383, -413, -430, 192, 258, -155, -368, -187, -406, -125, -149, -128, 262, -449, -267, -269, -101,
             -109, -150, -176, -269],
            [0, 643, 595, 389, 611, 581, 363, 368, 565, 342, 426, 290, 368, -23, 363, 407, 360, 444, 281, 321, 21,
             631, 443]]
CERT_14_6 = dict(kind='balanced-shape-multipliers-v1',
                 multipliers=dict(lam=['-152/5', '17/5', '0'], mu=['0', '-152/5', '17/5'], nu=['0', '-17/5', '-169/5']),
                 orientation_bounds=['478/5'] * 3, total_grade_bound=3154)
CERT_23_7 = dict(kind='balanced-shape-multipliers-v1',
                 multipliers=dict(lam=['0', '109', '379/3'], mu=['379/3', '0', '109'], nu=['109', '379/3', '0']),
                 orientation_bounds=['641'] * 3, total_grade_bound=17307)


def raw_obj(digest):
    return gzip.decompress((DATA / 'objects' / f'{digest}.gz').read_bytes())


def dumps(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()


def crop_size(R):
    """Smallest c with R^20 < c^53 (strict sub-2.65), via the integer 53rd root."""
    x = R ** 20
    lo, hi = 1, 1
    while hi ** 53 <= x: hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** 53 <= x: lo = mid
        else: hi = mid
    assert (hi - 1) ** 53 <= x < hi ** 53
    return hi


def replay(cert):
    e = load_certificate(cert)
    assert (str(e.n), str(e.rank)) == (cert['n'], cert['rank'])
    assert e.rank ** 20 < e.n ** 53
    return e


def main():
    catalogue = json.loads((ROOT / 'catalogue.json').read_text())
    by_n = {e['n']: e for e in catalogue}
    old_nat = json.loads(raw_obj(by_n[OLD_NAT]['root_object']))
    old_crop_rank = by_n[OLD_CROP]['rank']
    new_objects = {}

    # ---- C1 -----------------------------------------------------------------------------------------
    c1 = json.loads(json.dumps(old_nat))
    pk = c1['packet']
    pk['degree_certificate'] = CERT_14_6
    pk['expected']['interpolation_factor'] = 3155
    pk['expected']['rank'] = str(3155 * 7 ** 198)
    c1['rank'] = str(3 * 3155 * 7 ** 198)
    c1['provenance'] = dict(
        construction='Full balanced cyclic packet on 14-row width-6 puzzle (optimal degree 203, t=11, q=6) with an exact '
                     'balanced-shape multiplier certificate bounding the total grade by 3154 (3155 interpolation nodes '
                     'instead of 6700); 3 packets covering the size-27,113,235,502,176 zero-trimmed S_36 outer',
        scope='Finite rational bilinear construction; exact integer sub-2.65 replay', selection='best_natural')
    e1 = replay(c1)
    R1 = e1.rank
    assert R1 == 3 * 3155 * 7 ** 198 and e1.packet.evaluations == 3155
    c1crop = json.loads(json.dumps(c1))
    crop1 = crop_size(R1)
    c1crop['crop'] = c1crop['n'] = str(crop1)
    c1crop['provenance']['selection'] = 'best_padded'
    replay(c1crop)

    # ---- C2 -----------------------------------------------------------------------------------------
    lita_node = dict(children=[], commit=LITA_COMMIT, operation='lita_current', rank=934011,
                     source_sha256=LITA_SOURCE_SHA, tensor=[138, 138, 138])
    node_key = hashlib.sha256(dumps(lita_node)).hexdigest()
    lita_recipe = dict(coefficient_field='Q', format='exact-rectangular-recipe-v1', n=138,
                       construction='Current LITA row-column aggregation scheme at size 138 (github.com/khoruzhii/lita, '
                                    'revision 472a79f, rank 934011), indexed from the pinned generator sources/lita_current.py.',
                       nodes={node_key: lita_node},
                       primitive_identity_basis='Pinned current LITA construction theorem with hash-bound indexed '
                                                'coefficients; see sources/lita_current.py.',
                       rank=934011, root=node_key, tensor=[138, 138, 138])
    outer_side = 138 * 8 ** 12
    outer_rank = 3 * S8_RANK
    mixed = dict(n=str(outer_side), rank=str(outer_rank),
                 outer_recipe=dict(kind='cw', n=138, certificate=lita_recipe),
                 leaf_recipe=dict(kind='classical', n=8 ** 12),
                 packets=[dict(proof=S8_PROOF, index=0)] * 3,
                 packet_products_used=[S8_ROWS, S8_ROWS, 934011 - 2 * S8_ROWS], leftover_products=0)
    natural2 = outer_side * 6 ** 63
    R2 = 2 * 17308 * 7 ** 189
    c2 = dict(coefficient_field='Q', crop=None, exponent_claim=dict(denominator=20, numerator=53, strict=True),
              format='graded-cw-square-v1', n=str(natural2), natural_n=str(natural2),
              outer=dict(bases=[dict(copies=1, mixed_square=mixed)], expected_rank=str(outer_rank),
                         expected_side=str(outer_side), strassen_copies=0),
              packet=dict(degree_certificate=CERT_23_7,
                          expected=dict(capacity='34439671351676133332304256262246582', inner_side=str(6 ** 63),
                                        interpolation_factor=17308, power=189, rank=str(17308 * 7 ** 189)),
                          family='full_balanced_interpolation', potentials=POT_23_7, q=6, rows=ROWS_23_7, t=9),
              provenance=dict(construction='Full balanced cyclic packet on the 23-row width-7 puzzle (degree-1056 '
                                           'grading, t=9, q=6) with an exact balanced-shape multiplier certificate '
                                           'bounding the total grade by 17307 (17308 interpolation nodes instead of '
                                           '28513); 2 packets covering the size-138*8^12 outer: current LITA(138) '
                                           '(934,011 calls) served by 3 copies of the zero-trimmed power-36 S_8 packet '
                                           'of the size-6,597,069,766,656 entry',
                              scope='Finite rational bilinear construction; exact integer sub-2.65 replay',
                              selection='best_natural'),
              rank=str(R2))
    e2 = replay(c2)
    assert e2.rank == R2 and e2.square.batches == 2 and e2.packet.evaluations == 17308
    assert e2.packet.degree == 1056 and e2.packet.capacity == 34439671351676133332304256262246582
    c2crop = json.loads(json.dumps(c2))
    crop2 = crop_size(R2)
    assert crop2 == 96819914811227532080841019732136683281618700090492637004359062
    c2crop['crop'] = c2crop['n'] = str(crop2)
    c2crop['provenance']['selection'] = 'best_padded'
    replay(c2crop)

    # ---- objects, index, catalogue ---------------------------------------------------------------------
    construction_c1 = ('Explicit finite positively graded CW tensor power with all balanced row tuples, optimal '
                       'degree-203 grading on the (14,6) puzzle, rational interpolation at 3155 nodes certified by '
                       'exact balanced-shape multipliers (total grade <= 3154, was 3td+1 = 6700), and a single '
                       'zero-trimmed power-36 S_9 outer scheme')
    construction_c2 = ('Explicit finite positively graded CW tensor power with all balanced row tuples, degree-1056 '
                       'grading on the (23,7) puzzle, rational interpolation at 17308 nodes certified by exact '
                       'balanced-shape multipliers (total grade <= 17307, was 3td+1 = 28513), over current LITA(138) '
                       'served by 3 zero-trimmed power-36 S_8 packets')
    verification = ('Exact grading/capacity/rank/crop replay, exact replay of the degree certificate from the puzzle '
                    'rows and potentials, and small end-to-end rational tensor controls in checks/graded and '
                    'tests/test_dec12_graded.py. Large coefficients are explicit finite slot sums, generally '
                    'computationally prohibitive; the large square tensor was not expanded.')
    entries = []
    for obj, construction in ((c1, construction_c1), (c1crop, construction_c1), (c2, construction_c2),
                              (c2crop, construction_c2)):
        raw = dumps(obj)
        digest = hashlib.sha256(raw).hexdigest()
        new_objects[digest] = raw
        n, R = int(obj['n']), int(obj['rank'])
        entries.append(dict(format='cwschemes-catalogue-entry-v1', n=obj['n'], rank=obj['rank'], field='Q',
                            root_object=digest, effective_exponent=math.log(R) / math.log(n),
                            provenance=dict(construction=construction, selection=obj['provenance']['selection']),
                            verification=verification))
    removed = [by_n[OLD_NAT]['root_object'], by_n[OLD_CROP]['root_object']]

    index = json.loads((DATA / 'index.json').read_text())
    for digest in removed:
        del index['objects'][digest]
        del index['paths'][f'proofs/{digest}.json']
        (DATA / 'objects' / f'{digest}.gz').unlink(missing_ok=True)
    for digest, raw in new_objects.items():
        gz = gzip.compress(raw, compresslevel=9, mtime=0)
        (DATA / 'objects' / f'{digest}.gz').write_bytes(gz)
        index['objects'][digest] = dict(bytes=len(raw), compressed_bytes=len(gz))
        index['paths'][f'proofs/{digest}.json'] = digest
    index['objects'] = dict(sorted(index['objects'].items()))
    index['paths'] = dict(sorted(index['paths'].items()))
    (DATA / 'index.json').write_text(json.dumps(index, indent=2) + '\n')

    catalogue = [e for e in catalogue if e['n'] not in (OLD_NAT, OLD_CROP)] + entries
    catalogue.sort(key=lambda e: int(e['n']))
    text = json.dumps(catalogue, indent=2) + '\n'
    (ROOT / 'catalogue.json').write_text(text)
    (DATA / 'catalogue.json').write_text(text)
    (ROOT / 'schemes' / f'{OLD_CROP}.json').unlink(missing_ok=True)
    for e in entries:
        (ROOT / 'schemes' / f"{e['n']}.json").write_text(json.dumps(e, indent=2) + '\n')

    summary = dict(
        c1=dict(natural_n=OLD_NAT, old_rank=by_n[OLD_NAT]['rank'], old_crop_n=OLD_CROP, old_crop_rank=old_crop_rank,
                new_rank=str(R1), new_crop_n=str(crop1), root_natural=entries[0]['root_object'],
                root_crop=entries[1]['root_object'], audit=e1.audit()['packet']['degree_certificate']),
        c2=dict(natural_n=str(natural2), crop_n=str(crop2), rank=str(R2), root_natural=entries[2]['root_object'],
                root_crop=entries[3]['root_object'], audit_certificate=e2.audit()['packet']['degree_certificate'],
                mixed_outer=e2.audit()['mixed_outers']),
        removed_objects=removed)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
