"""dec12 finalizer: add the first size with exponent < 2.7 for the merged catalogue as a padding entry.

The size-242,121,642 S_q packet scheme (rank R = 42,444,722,434,461,570,067,565, served at 240,619,650 and
240,945,152) gives R^10 < n^27 first at n = 240,256,665 ((n-1)^27 <= R^10 checked exactly). The entry is the same
cw-mixed-square-v1 certificate as the 240,619,650 entry with target n = 240,256,665, assembled with the package's
MixedSquare and reloaded from its canonical bytes. Run from the repository root; --write updates the files.
"""
import gzip, json, sys
from pathlib import Path
sys.set_int_max_str_digits(0)
REPO = Path('.').resolve(); sys.path.insert(0, str(REPO/'src')); sys.path.insert(0, str(REPO/'checks/dec12_large'))
from build_dec12_large import sha, canonical, pretty, eff_exp
from cwschemes._engine.general_square import MixedSquare, load_certificate

cat = json.loads((REPO/'catalogue.json').read_text()); bn = {int(e['n']): e for e in cat}
src = bn[240619650]; R = int(src['rank'])
lo, hi = 1, 240619650
while lo < hi:
    m = (lo + hi) // 2
    if R**10 < m**27: hi = m
    else: lo = m + 1
N = lo; assert (N - 1)**27 <= R**10 < N**27 and N == 240256665
d = json.loads(gzip.decompress((REPO/f"src/cwschemes/data/objects/{src['root_object']}.gz").read_bytes()))
s = MixedSquare(d['outer_recipe'], d['leaf_recipe'], d['packets'], N, d['leftover_products'])
nd = s.certificate(); r = load_certificate(json.loads(canonical(nd)))
assert (r.n, r.rank, s.rank) == (N, R, R)
raw = canonical(nd); dg = sha(raw)
e = dict(src, n=str(N), root_object=dg, effective_exponent=eff_exp(N, R),
         provenance=dict(src['provenance']))
print(json.dumps(dict(n=N, rank=str(R), root_object=dg, exponent=e['effective_exponent'], sub_2_7=R**10 < N**27,
                      previous_size_not_sub_2_7=(N - 1)**27 <= R**10), indent=1))
if '--write' in sys.argv and N not in bn:
    packed = gzip.compress(raw, compresslevel=9, mtime=0)
    (REPO/f'src/cwschemes/data/objects/{dg}.gz').write_bytes(packed)
    idxp = REPO/'src/cwschemes/data/index.json'; idx = json.loads(idxp.read_text())
    idx['objects'][dg] = dict(bytes=len(raw), compressed_bytes=len(packed)); idx['paths'][f'proofs/{dg}.json'] = dg
    idx['objects'] = dict(sorted(idx['objects'].items())); idx['paths'] = dict(sorted(idx['paths'].items()))
    idxp.write_text(json.dumps(idx, indent=2) + '\n')
    cat.append(e); cat.sort(key=lambda x: int(x['n']))
    for p in (REPO/'catalogue.json', REPO/'src/cwschemes/data/catalogue.json'): p.write_text(pretty(cat))
    (REPO/f'schemes/{N}.json').write_text(pretty(e))
