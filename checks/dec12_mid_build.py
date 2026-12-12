#!/usr/bin/env python3
"""Build the dec12_mid catalogue entries (second-order packets, Z4 eight-product unit, closure).

Run from the repository root with the package importable:
    python checks/dec12_mid_build.py SOURCE_DIR [--write]
SOURCE_DIR holds the claimant data files a4.json, s3s3_0.json (maths2612/second_order) and support32_z4.txt
(maths2612/packets_mid).  Without --write only the best-of table is computed and printed.

Steps: (1) support objects from the defining data (every derived field is recomputed by the engine at load);
(2) the exact-integer closure of the primitives under zero padding, one-step bordering and Strassen doubling, and
the minimum with the current catalogue; (3) root objects, catalogue entries and schemes/<n>.json.
"""
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / 'src/cwschemes/data'
LIM = 65536
LIMX = 2 * LIM


def B(q):
    t = q + 1
    v = Fraction(16 * t**6 + 96 * t**5 + 6 * t**4 + 12 * t**3 + 8 * t**2, 3)
    assert v.denominator == 1
    return int(v)


def C(q):
    t = q + 1
    v = Fraction(2 * t**9 + 18 * t**8 + 36 * t**7 + 9 * t**6 + 63 * t**5 + 54 * t**4 + 7 * t**3 + 9 * t**2, 9)
    assert v.denominator == 1
    return int(v)


def R8p(q):
    v = q**9 + 18 * q**8 + 144 * q**7 + 528 * q**6 + 881 * q**5 + 474 * q**4 + 70 * q**3 - 4 * q**2
    assert v % 4 == 0
    return v // 4


USE_Z8 = '--no-z8' not in sys.argv


def closure(catR):
    """Exact closure; returns best rank and a back-pointer per size."""
    INF = 10**40
    R = [INF] * (LIMX + 2)
    how = [None] * (LIMX + 2)

    def base(n, r, h):
        if n <= LIMX and r < R[n]:
            R[n], how[n] = r, h
    for q in range(1, 400):
        base(4 * q * q, B(q), ('A4', q))
        base(2 * q**3, C(q), ('S3S3', q))
        if q >= 2 and USE_Z8:
            base(4 * q**3, 6 * R8p(q), ('Z8x48', q))
            base(8 * q**3, 42 * R8p(q), ('Z8x336', q))
    while True:
        changed = False
        for n in range(LIMX, 0, -1):
            if R[n + 1] < R[n]:
                R[n], how[n] = R[n + 1], ('pad', n + 1)
                changed = True
        for n in range(2, LIMX + 1):
            if R[n - 1] < INF:
                v = R[n - 1] + 3 * (n - 1)**2 + 3 * (n - 1) + 1
                if v < R[n]:
                    R[n], how[n] = v, ('border', n - 1)
                    changed = True
            if n % 2 == 0 and R[n // 2] < INF and 7 * R[n // 2] < R[n]:
                R[n], how[n] = 7 * R[n // 2], ('double', n // 2)
                changed = True
        if not changed:
            break
    # canonical back-pointers among the routes achieving R[n]: base > padding > doubling > bordering
    bases = {}
    for q in range(1, 400):
        for n, r, h in ((4 * q * q, B(q), ('A4', q)), (2 * q**3, C(q), ('S3S3', q)),
                        (4 * q**3, 6 * R8p(q), ('Z8x48', q)), (8 * q**3, 42 * R8p(q), ('Z8x336', q))):
            if (h[0].startswith('Z8') and (q < 2 or not USE_Z8)) or n > LIMX:
                continue
            if r == R[n] and n not in bases:
                bases[n] = h
    for n in range(1, LIMX + 1):
        if R[n] >= INF:
            continue
        if n in bases:
            how[n] = bases[n]
        elif R[n + 1] == R[n]:
            how[n] = ('pad', n + 1)
        elif n % 2 == 0 and 7 * R[n // 2] == R[n]:
            how[n] = ('double', n // 2)
        else:
            assert n > 1 and R[n - 1] + 3 * (n - 1)**2 + 3 * (n - 1) + 1 == R[n]
            how[n] = ('border', n - 1)
    return R, how


def describe(n, how):
    h = how[n]
    if h[0] == 'A4':
        return f'A4(q={h[1]})'
    if h[0] == 'S3S3':
        return f'S3xS3(q={h[1]})'
    if h[0] == 'Z8x48':
        return f'<4;48> x 6 Z4-8-units(q={h[1]})'
    if h[0] == 'Z8x336':
        return f'<8;336> x 42 Z4-8-units(q={h[1]})'
    if h[0] == 'pad':
        s = n
        while how[s][0] == 'pad':
            s = how[s][1]
        return f'pad<-{s}:' + describe(s, how)
    if h[0] == 'border':
        return f'border1[{describe(h[1], how)}]'
    return f'Strassen x [{describe(h[1], how)}]'


# ---------------------------------------------------------------------------------------------- objects
INDEX = None
NEW_OBJECTS = []


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()


def store(raw, logical):
    sha = hashlib.sha256(raw).hexdigest()
    gz = gzip.compress(raw, mtime=0)
    path = DATA / 'objects' / f'{sha}.gz'
    if not path.exists():
        path.write_bytes(gz)
    INDEX['objects'][sha] = dict(bytes=len(raw), compressed_bytes=len(gz))
    INDEX['paths'][logical] = sha
    NEW_OBJECTS.append((logical, sha))
    return sha


def so_support(src, name, closed_form):
    sys.path.insert(0, str(REPO / 'src'))
    from cwschemes._engine.second_order_packet import Support, SUPPORT_FORMAT
    d0 = json.loads((Path(src) / f'{name}.json').read_text())
    d = dict(format=SUPPORT_FORMAT, coefficient_field='Q', N=d0['N'], gens=d0['gens'], rho=d0['rho'], u0=d0['u0'],
             P=d0['P'], Q=d0['Q'], R=d0['R'], phi=d0['phi'])
    d['group_order'] = _group_order(d)
    s = Support(d, strict=False)
    d['corrections'] = sorted([sorted(k), c] for k, c in s.cK.items())
    d['count_polynomial'] = {str(e): str(c) for e, c in sorted(s.poly.items(), reverse=True)}
    d['closed_form'] = dict(numerator_t_descending=closed_form[0], denominator=closed_form[1], t='q+1')
    d['source'] = f'maths2612 track second_order, {name}.json (Opus-verified 2026-12-12)'
    s = Support(d)  # strict: every declared field re-derived
    raw = canonical(d)
    logical = f'so2/support-{name}-{hashlib.sha256(raw).hexdigest()[:16]}.json'
    store(raw, logical)
    return logical, s


def _group_order(d):
    N = d['N']
    dimV = 3 * len(d['P'])

    def rho_apply(cols, l):
        r = 0
        j = 0
        while l:
            if l & 1:
                r ^= cols[j]
            l >>= 1
            j += 1
        return r
    gens = [(tuple(p), tuple(r)) for p, r in zip(d['gens'], d['rho'])]
    ident = (tuple(range(N)), tuple(1 << j for j in range(dimV)))
    G = {ident}
    fr = [ident]
    while fr:
        nf = []
        for x in fr:
            for s in gens:
                y = (tuple(s[0][x[0][c]] for c in range(N)), tuple(rho_apply(s[1], col) for col in x[1]))
                if y not in G:
                    G.add(y)
                    nf.append(y)
        fr = nf
    return len(G)


def main():
    global INDEX
    src = sys.argv[1]
    write = '--write' in sys.argv
    cat = json.loads((REPO / 'catalogue.json').read_text())
    catR = {int(e['n']): int(e['rank']) for e in cat}
    R, how = closure(catR)
    table = []
    for n in sorted(catR):
        if n > LIM:
            continue
        if R[n] < catR[n]:
            table.append(dict(n=n, old_rank=catR[n], new_rank=R[n], recipe=describe(n, how)))
    print(f'improved catalogue sizes <= {LIM}: {len(table)}')
    for r in table:
        print(f"{r['n']:6d} {r['old_rank']:>16d} -> {r['new_rank']:>16d} {100 * (r['new_rank'] - r['old_rank']) / r['old_rank']:7.2f}%  {r['recipe']}")
    if not write:
        return
    INDEX = json.loads((DATA / 'index.json').read_text())
    # (later stages appended below)
    build_entries(src, cat, catR, R, how, table)
    (DATA / 'index.json').write_text(json.dumps(INDEX, indent=2, sort_keys=True) + '\n')


SO = {}
Z8 = {}
KIND_NAME = dict(A4='second-order A_4 packet (power 6)', S3S3='second-order S_3 x S_3 packet (power 9)')


def z8_objects(src, qs):
    """Z4 support object of the 32-row support and one zero-pattern relation object (certified at qs)."""
    sys.path.insert(0, str(REPO / 'src'))
    rows = [[int(x) for x in line.split()] for line in (Path(src) / 'support32_z4.txt').read_text().split('\n') if line.strip()]
    sup = dict(N=9, gens=[[1, 2, 3, 0, 5, 6, 7, 4, 8]], order=4, rows=rows,
               source='cw_opus55/results/capacity/N9_32_Z4.txt = maths2612/packets_mid/support32_z4.txt (32 rows, 8 free Z4-orbits)')
    raw = canonical(sup)
    sup_logical = f'z4q/support-{hashlib.sha256(raw).hexdigest()[:16]}.json'
    store(raw, sup_logical)
    rel = json.loads((Path(src) / 'relations32.json').read_text())
    assert rel['certified_q'] == sorted(qs)
    raw = canonical(rel)
    rel_logical = f'z4q/relations-32row-zero-{hashlib.sha256(raw).hexdigest()[:16]}.json'
    store(raw, rel_logical)
    return sup_logical, rel_logical


def unit_spec(q):
    return dict(compression='z4-quotient-v1', input_character='odd', m=3, q=q, rank=R8p(q),
                relations=Z8['relations'], support=Z8['support'])


def base_cert(h, n=None):
    kind, q = h
    if kind in ('A4', 'S3S3'):
        full = 4 * q * q if kind == 'A4' else 2 * q**3
        rank = B(q) if kind == 'A4' else C(q)
        return dict(format='cw-second-order-square-v1', coefficient_field='Q',
                    coefficient_generator='second_order_packet.load_certificate', n=n or full, full_n=full, q=q,
                    rank=rank, support=SO[kind])
    if kind == 'Z8x48':
        outer, b, full = dict(kind='lille', n=4, rank=48), 6, 4 * q**3
    else:
        outer, b, full = dict(kind='product', n=8, left=dict(kind='lille', n=2, rank=7),
                              right=dict(kind='lille', n=4, rank=48)), 42, 8 * q**3
    return dict(format='cw-mixed-square-v1', coefficient_field='Q', coefficient_generator='general_square.load_certificate',
                n=n or full, full_n=full, rank=b * R8p(q), outer_recipe=outer, leaf_recipe=dict(kind='classical', n=q**3),
                packets=[unit_spec(q)] * b, packet_products_used=[8] * b, leftover_products=0)


def pad_end(n, how):
    s = n
    while how[s][0] == 'pad':
        s = how[s][1]
    return s


def recipe(n, how):
    h = how[n]
    if h[0] in ('A4', 'S3S3', 'Z8x48', 'Z8x336'):
        return dict(kind='cw', n=n, certificate=base_cert(h))
    if h[0] == 'pad':
        return dict(kind='pad', n=n, child=recipe(pad_end(n, how), how))
    if h[0] == 'border':
        return dict(kind='peel', n=n, child=recipe(n - 1, how))
    return dict(kind='product', n=n, left=dict(kind='lille', n=2, rank=7), right=recipe(n // 2, how))


def root(n, R, how):
    h = how[n]
    if h[0] in ('A4', 'S3S3', 'Z8x48', 'Z8x336'):
        return base_cert(h)
    if h[0] == 'pad' and how[pad_end(n, how)][0] in ('A4', 'S3S3', 'Z8x48', 'Z8x336'):
        return base_cert(how[pad_end(n, how)], n)
    return dict(format='cw-mixed-square-v1', coefficient_field='Q', coefficient_generator='general_square.load_certificate',
                n=n, full_n=n, rank=R[n], outer_recipe=dict(kind='classical', n=1), leaf_recipe=recipe(n, how),
                packets=[], packet_products_used=[], leftover_products=1)


def parents(n, how, out):
    """Natural parent sizes: pad sources, the base of a bordering chain, Strassen-doubling halves (recursive)."""
    h = how[n]
    if h[0] == 'pad':
        s = pad_end(n, how)
        out.add(s)
        parents(s, how, out)
    elif h[0] == 'border':
        s = n
        while how[s][0] == 'border':
            s = how[s][1]
        out.add(s)
        parents(s, how, out)
    elif h[0] == 'double':
        out.add(n // 2)
        parents(n // 2, how, out)


def words(n, how):
    h = how[n]
    if h[0] in ('A4', 'S3S3'):
        return f"{KIND_NAME[h[0]]} at q={h[1]}, one multiplication per group orbit"
    if h[0] == 'Z8x48':
        return f"<4;48> outer with six eight-product Z4 units (32-row support, q={h[1]}, odd input character)"
    if h[0] == 'Z8x336':
        return f"<8;336> = Strassen x <4;48> outer with 42 eight-product Z4 units (32-row support, q={h[1]}, odd input character)"
    if h[0] == 'pad':
        s = pad_end(n, how)
        return f"padding of the size-{s:,} scheme ({words(s, how)})"
    if h[0] == 'border':
        s, k = n, 0
        while how[s][0] == 'border':
            s, k = how[s][1], k + 1
        return f"{'one-step bordering' if k == 1 else f'{k} one-step borderings'} of the size-{s:,} scheme ({words(s, how)})"
    return f"Strassen <2;7> tensored with the size-{n // 2:,} scheme ({words(n // 2, how)})"


def build_entries(src, cat, catR, R, how, table):
    for kind, name, cf in (('A4', 'a4', ([16, 96, 6, 12, 8, 0, 0], 3)), ('S3S3', 's3s3_0', ([2, 18, 36, 9, 63, 54, 7, 9, 0, 0], 9))):
        SO[kind], _ = so_support(src, name, cf)
    if USE_Z8:
        Z8['support'], Z8['relations'] = z8_objects(src, [2, 3, 14, 16])
    targets = {r['n'] for r in table}
    extra = set()
    for n in targets:
        parents(n, how, extra)
    extra = {s for s in extra if s <= LIM and s not in catR}
    entries = {}
    for n in sorted(targets | extra):
        obj = root(n, R, how)
        raw = canonical(obj)
        sha = hashlib.sha256(raw).hexdigest()
        store(raw, f'proofs/{sha}.json')
        h = how[n]
        prefix = 'Second-order packet closure: ' if h[0] in ('pad', 'border', 'double') else ''
        entries[n] = {
            'format': 'cwschemes-catalogue-entry-v1', 'n': str(n), 'rank': str(R[n]), 'field': 'Q', 'root_object': sha,
            'effective_exponent': math.log(R[n]) / math.log(n),
            'provenance': {'construction': prefix + words(n, how)[0].upper() + words(n, how)[1:]},
            'verification': ('Support audit (group, free rows, outer tensor of every block triple, kernels, Moebius '
                             'coefficients, Burnside = partition-class count), exact twisted tensor at q=2, '
                             'standard-coordinate random products and exact sampled tensor entries at the entry q; '
                             'Z4 units: support/relation audit, exact packet entries, orbit lemma. See docs/dec12_mid.md.')}
    new = []
    seen = set()
    for e in cat:
        n = int(e['n'])
        if n in entries:
            new.append(entries[n])
            seen.add(n)
        else:
            new.append(e)
    for n in sorted(set(entries) - seen):
        pos = next((j for j, e in enumerate(new) if int(e['n']) > n), len(new))
        new.insert(pos, entries[n])
    for path in (REPO / 'catalogue.json', DATA / 'catalogue.json'):
        path.write_text(json.dumps(new, indent=2) + '\n')
    for n, e in entries.items():
        (REPO / 'schemes' / f'{n}.json').write_text(json.dumps(e, indent=2) + '\n')
    receipt = dict(entries=[dict(n=n, old_rank=catR.get(n), new_rank=R[n], recipe=describe(n, how),
                                 construction=entries[n]['provenance']['construction'], root_object=entries[n]['root_object'])
                            for n in sorted(entries)],
                   support_objects=dict(SO), z4_eight_unit=dict(Z8), new_objects=len(NEW_OBJECTS))
    (REPO / 'checks' / 'dec12_mid_entries.json').write_text(json.dumps(receipt, indent=1) + '\n')
    print('entries written:', len(entries), 'new sizes:', sorted(extra))


if __name__ == '__main__':
    main()
