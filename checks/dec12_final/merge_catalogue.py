"""dec12 finalizer: merge the catalogue and object index of the four integration branches at the JSON level.

Inputs (exported with `git show <branch>:<file>`): <inp>/cat_<b>.json and <inp>/idx_<b>.json for
b in base (906edce), graded, large, mid, small. Run from the repository root:
    python checks/dec12_final/merge_catalogue.py <inp>
Rules (maths2612/FINALIZE.md): per size keep the smallest rank among base and the branches; a tie with base keeps
base; a tie between branches prefers small below 1024 and mid otherwise. Sizes removed by a branch stay removed.
Objects: union of all branch indexes, then pruned by reachability from the final roots (catalogue root objects,
 objects the November index already kept without reference,
seeds/, support14.json, every non-proofs/ path, and every 64-hex digest literal in src/ and tests/), following both
'proofs/...' strings and bare 64-hex digests found in reachable JSON objects. Writes catalogue.json (both copies),
index.json, schemes/<n>.json, removes unreachable object files, and prints a JSON summary.
"""
import gzip, json, re, sys
from pathlib import Path

INP = Path(sys.argv[1]); ROOT = Path('.')
DATA = ROOT/'src/cwschemes/data'
BR = ['graded', 'large', 'mid', 'small']
dump = lambda x: json.dumps(x, indent=2) + '\n'
cat = {b: json.loads((INP/f'cat_{b}.json').read_text()) for b in ['base']+BR}
idx = {b: json.loads((INP/f'idx_{b}.json').read_text()) for b in ['base']+BR}
# formatting conventions reproduce the base files byte for byte
assert dump(cat['base']) == (INP/'cat_base.json').read_text(), 'catalogue formatting convention'
assert dump(idx['base']) == (INP/'idx_base.json').read_text(), 'index formatting convention'
key = lambda e: int(e['n'])
assert [key(e) for e in cat['base']] == sorted(key(e) for e in cat['base'])
base = {e['n']: e for e in cat['base']}
removed = {}
cand = {}  # n -> list of (branch, entry) that differ from base
for b in BR:
    mine = {e['n']: e for e in cat[b]}
    for n in base:
        if n not in mine: removed.setdefault(n, []).append(b)
    for n, e in mine.items():
        if base.get(n) != e: cand.setdefault(n, []).append((b, e))
final = {}; table = []
for n in sorted(set(base) | set(cand), key=int):
    if n in removed: continue
    opts = cand.get(n, [])
    if not opts: final[n] = base[n]; continue
    pref = ['small', 'mid', 'large', 'graded'] if int(n) < 1024 else ['mid', 'small', 'large', 'graded']
    best = min(opts, key=lambda be: (int(be[1]['rank']), pref.index(be[0])))
    old = base.get(n)
    if old is not None and int(old['rank']) <= int(best[1]['rank']):
        win, e = 'base', old
    else:
        win, e = best
    final[n] = e
    table.append(dict(n=n, old_rank=old['rank'] if old else None, new_rank=e['rank'], winner=win,
                      effective_exponent=e['effective_exponent'], construction=e['provenance']['construction'],
                      candidates={b: x['rank'] for b, x in opts}))
entries = [final[n] for n in sorted(final, key=int)]
# object index: union, then reachability
objs = {}; paths = {}
for b in ['base']+BR:
    objs.update(idx[b]['objects']); paths.update(idx[b]['paths'])
# drop paths that every branch which touched them removed (e.g. graded's deleted proofs): a path absent from a
# branch index but present in base was removed on purpose by that branch
for b in BR:
    for p in idx['base']['paths']:
        if p not in idx[b]['paths']: paths.pop(p, None)
HEX = re.compile(r'(?<![0-9a-f])[0-9a-f]{64}(?![0-9a-f])')
by_digest = {}
for p, d in paths.items(): by_digest.setdefault(d, []).append(p)
roots = set()
for e in entries: roots.add(e['root_object'])
for p, d in paths.items():
    if not p.startswith('proofs/') or p == 'support14.json' or p.startswith('seeds/'): roots.add(d)
lit = set()
for f in list((ROOT/'src').rglob('*.py')) + list((ROOT/'tests').rglob('*.py')):
    lit |= set(HEX.findall(f.read_text()))
roots |= {d for d in lit if d in objs}
def reach(roots, objs, paths, tolerate_missing=False):
    seen = set(); stack = list(roots); missing = []
    while stack:
        d = stack.pop()
        if d in seen: continue
        seen.add(d)
        f = DATA/'objects'/f'{d}.gz'
        if d not in objs or not f.exists():
            missing.append(d); continue
        try: txt = gzip.open(f).read().decode()
        except UnicodeDecodeError: continue
        for m in HEX.findall(txt):
            if m in objs and m not in seen: stack.append(m)
        for m in re.findall(r'"(proofs/[^"]+)"', txt):
            lg = m if m.endswith('.json') or '.' in m.rsplit('/', 1)[-1] else m + '.json'
            if lg in paths and paths[lg] not in seen: stack.append(paths[lg])
    assert tolerate_missing or not missing, f'missing objects {missing[:5]}'
    return seen
# objects the November release kept without any catalogue reference (by this rule) stay: they are not ours to drop
b_objs, b_paths = idx['base']['objects'], idx['base']['paths']
b_roots = {e['root_object'] for e in cat['base']} | {d for p, d in b_paths.items() if not p.startswith('proofs/')}
b_roots |= {d for d in lit if d in b_objs}
base_unreached = set(b_objs) - reach(b_roots, b_objs, b_paths, tolerate_missing=True)
roots |= base_unreached
seen = reach(roots, objs, paths)
keep_objs = {d: objs[d] for d in sorted(seen)}
keep_paths = {p: d for p, d in sorted(paths.items()) if d in seen}
new_idx = dict(idx['base']); new_idx['objects'] = keep_objs; new_idx['paths'] = keep_paths
(ROOT/'catalogue.json').write_text(dump(entries)); (DATA/'catalogue.json').write_text(dump(entries))
(DATA/'index.json').write_text(dump(new_idx))
for e in entries: (ROOT/'schemes'/f"{e['n']}.json").write_text(dump(e))
stale = [f.name for f in (ROOT/'schemes').glob('*.json') if f.stem not in final]
for f in stale: (ROOT/'schemes'/f).unlink()
dropped = sorted(f.name[:-3] for f in (DATA/'objects').glob('*.gz') if f.name[:-3] not in keep_objs)
for d in dropped: (DATA/'objects'/f'{d}.gz').unlink()
absent = [d for d in keep_objs if not (DATA/'objects'/f'{d}.gz').exists()]
assert not absent, f'objects listed but absent: {absent[:5]}'
wins = {}
for t in table: wins[t['winner']] = wins.get(t['winner'], 0) + 1
json.dump(dict(entries=len(entries), base_entries=len(base), removed=removed, winners=wins,
               dropped_objects=dropped, dropped_root_objects=[d for d in dropped if any(e['root_object'] == d for c in cat.values() for e in c)],
               kept_base_unreferenced=len(base_unreached), stale_scheme_files=stale, objects=len(keep_objs), paths=len(keep_paths), table=table),
          open(sys.argv[2] if len(sys.argv) > 2 else '/dev/stdout', 'w'), indent=1)
