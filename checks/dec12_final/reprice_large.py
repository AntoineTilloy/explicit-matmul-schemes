"""dec12 finalizer, optional step 2: re-price two cw_large mixed squares on the merged catalogue's leaves.

1,048,576: same outer and 18 packets, leaf R(65,536) replaced by the merged catalogue's size-65,536 entry.
5,125,781,250: same recipe tree; the innermost R(3,456) leaf (padded to 3,375) replaced by the merged catalogue's
size-3,456 entry, every enclosing cw-mixed-square level re-assembled with the package's MixedSquare.
No new search. Run from the repository root (PYTHONPATH=src); --write updates catalogue, index, schemes, objects.
"""
import gzip, json, sys
from pathlib import Path
sys.set_int_max_str_digits(0)
REPO = Path('.').resolve(); sys.path.insert(0, str(REPO/'src')); sys.path.insert(0, str(REPO/'checks/dec12_large'))
from build_dec12_large import sha, canonical, pretty, eff_exp
from cwschemes import _resources
for _l in _resources.index()["paths"]:
    if _l.startswith("seeds/"): _resources.materialize(_l)
from cwschemes._engine.general_square import MixedSquare, load_certificate

cat = json.loads((REPO/'catalogue.json').read_text()); bn = {int(e['n']): e for e in cat}
def rd(n):
    raw = gzip.decompress((REPO/f"src/cwschemes/data/objects/{bn[n]['root_object']}.gz").read_bytes())
    assert sha(raw) == bn[n]['root_object']; return json.loads(raw)
def cw(n, cert): return dict(kind='cw', n=n, certificate=cert)
def assemble(cert, leaf):
    s = MixedSquare(cert['outer_recipe'], leaf, cert['packets'], cert['n'], cert['leftover_products'])
    d = s.certificate(); r = load_certificate(json.loads(canonical(d)))
    assert (r.n, r.rank) == (s.n, s.rank); return s, d
def rebuild(rec, target):
    if rec.get('kind') == 'pad': return dict(rec, child=rebuild(rec['child'], target))
    if rec.get('kind') != 'cw': return rec
    if rec['n'] == target: return cw(target, rd(target))
    c = rec['certificate']
    if c.get('format') != 'cw-mixed-square-v1': return rec
    return cw(rec['n'], assemble(c, rebuild(c['leaf_recipe'], target))[1])
out = {}
d = rd(1048576); s, nd = assemble(d, cw(65536, rd(65536))); out[1048576] = (s, nd)
d = rd(5125781250); s, nd = assemble(d, rebuild(d['leaf_recipe'], 3456)); out[5125781250] = (s, nd)
report = []
for n, (s, nd) in out.items():
    old = int(bn[n]['rank']); report.append(dict(n=str(n), old_rank=str(old), new_rank=str(s.rank), improved=s.rank < old))
print(json.dumps(report, indent=1))
if '--write' in sys.argv:
    idxp = REPO/'src/cwschemes/data/index.json'; idx = json.loads(idxp.read_text())
    for n, (s, nd) in out.items():
        if not s.rank < int(bn[n]['rank']): continue
        raw = canonical(nd); dg = sha(raw); packed = gzip.compress(raw, compresslevel=9, mtime=0)
        (REPO/f'src/cwschemes/data/objects/{dg}.gz').write_bytes(packed)
        oldd = bn[n]['root_object']
        idx['objects'][dg] = dict(bytes=len(raw), compressed_bytes=len(packed)); idx['paths'][f'proofs/{dg}.json'] = dg
        # the replaced root is referenced by nothing else (large embeds leaves inline): checked by the caller with zgrep
        del idx['objects'][oldd]; del idx['paths'][f'proofs/{oldd}.json']; (REPO/f'src/cwschemes/data/objects/{oldd}.gz').unlink()
        e = bn[n]; e['rank'] = str(s.rank); e['root_object'] = dg; e['effective_exponent'] = eff_exp(n, s.rank)
        e['provenance']['construction'] += ' (re-priced on the merged catalogue\'s size-%s leaf)' % ('65,536' if n == 1048576 else '3,456')
        (REPO/f'schemes/{n}.json').write_text(pretty(e))
    idx['objects'] = dict(sorted(idx['objects'].items())); idx['paths'] = dict(sorted(idx['paths'].items()))
    idxp.write_text(json.dumps(idx, indent=2) + '\n')
    for p in (REPO/'catalogue.json', REPO/'src/cwschemes/data/catalogue.json'): p.write_text(pretty(cat))
