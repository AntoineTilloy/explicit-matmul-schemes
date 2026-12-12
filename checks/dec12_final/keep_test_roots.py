"""dec12 finalizer: keep in the object index the November root objects that pre-existing tests exercise by hash
(old 1,024 and 9,826 gauged Z4 squares, old 8,388,608 S_q packet square, old 13,468,840,704 padded S_q square),
together with every object they reach. They are no longer catalogue roots.
Usage (repository root): python checks/dec12_final/keep_test_roots.py BASE_INDEX
Prints the digests still missing from src/cwschemes/data/objects (restore them from 906edce and rerun).
"""
import gzip, json, re, sys
from pathlib import Path
KEEP = {'1024': '979cf3b005640311502cc0ba82a64190a1c442cc42d7e9bc3c3955acff6fef98',
        '9826': 'ea1b1a830e806dbf119fa3a60ee7bacb7a492256fc1596b8dcf41a8acb0264c2',
        '8388608': 'fba1f62dac1b',
        '13468840704': 'a6a22436b4cd'}
DATA = Path('src/cwschemes/data'); base = json.loads(Path(sys.argv[1]).read_text())
bo, bp = base['objects'], base['paths']
KEEP = {n: next(d for d in bo if d.startswith(h)) for n, h in KEEP.items()}
HEX = re.compile(r'(?<![0-9a-f])[0-9a-f]{64}(?![0-9a-f])')
seen, stack, missing = set(), list(KEEP.values()), []
while stack:
    d = stack.pop()
    if d in seen: continue
    seen.add(d); f = DATA/'objects'/f'{d}.gz'
    if not f.exists(): missing.append(d); continue
    try: t = gzip.open(f).read().decode()
    except UnicodeDecodeError: continue
    stack += [m for m in HEX.findall(t) if m in bo]
    for m in re.findall(r'"(proofs/[^"]+)"', t):
        lg = m if m.endswith('.json') else m + '.json'
        if lg in bp: stack.append(bp[lg])
if missing: print('\n'.join(missing)); sys.exit(3)
idxp = DATA/'index.json'; idx = json.loads(idxp.read_text()); added = []
for d in seen:
    if d not in idx['objects']: idx['objects'][d] = bo[d]; added.append(d)
    for p, x in bp.items():
        if x == d: idx['paths'][p] = d
idx['objects'] = dict(sorted(idx['objects'].items())); idx['paths'] = dict(sorted(idx['paths'].items()))
idxp.write_text(json.dumps(idx, indent=2) + '\n')
print(json.dumps(dict(kept_roots=KEEP, closure=len(seen), added=sorted(added)), indent=1), file=sys.stderr)
