"""dec12 finalizer: comparison recipes for catalogue sizes above 16,384 that have none yet, in the November style
(campaign_nov16/above1024/stage_and_verify_all.py, make_comparison_cat32_power_recipe): the cheapest
s * 32^k >= n with s in {1, 2, 4, 8, 16} using the catalogue size-32 scheme and published 2/4/8/16 primitives,
padded down to n. The recipe of the graded size that left the catalogue is removed. Run from the repository root.
"""
import json, sys
from pathlib import Path
sys.set_int_max_str_digits(0)
def make(target_n, sha32):
    best = None
    for s_n, s_r, s_node in [(1, 1, None), (2, 7, dict(kind='published', n=2, source='2')),
                             (4, 48, dict(kind='published', n=4, source='4')),
                             (8, 336, dict(kind='saved-comparison-primitive', n=8, rank=336)),
                             (16, 2237, dict(kind='lita-even', n=16))]:
        k, cur_n, cur_r = 0, s_n, s_r
        while cur_n < target_n: cur_n *= 32; cur_r *= 14196; k += 1
        if best is None or cur_r < best[0]: best = (cur_r, cur_n, k, s_node)
    _, full_n, k32, s_node = best
    node32 = lambda: dict(kind='catalogue', n=32, rank=14196, root_object=sha32)
    cur = s_node if s_node is not None else node32()
    for _ in range(k32 if s_node is not None else k32 - 1):
        cur = dict(kind='product', n=cur['n'] * 32, left=node32(), right=cur)
    assert cur['n'] == full_n >= target_n
    return dict(kind='pad', n=target_n, child=cur) if full_n > target_n else cur
cat = json.loads(Path('catalogue.json').read_text()); by = {e['n']: e for e in cat}
p = Path('comparisons/large_recipes.json'); rec = json.loads(p.read_text())
removed = [k for k in rec if k not in by and len(k) > 20]; [rec.pop(k) for k in removed]  # only the moved graded size
added = [e['n'] for e in cat if int(e['n']) > 16384 and e['n'] not in rec]
for n in added: rec[n] = make(int(n), by['32']['root_object'])
p.write_text(json.dumps(rec, indent=2) + '\n')
print(json.dumps(dict(removed=removed, added=added)))
