"""dec12 finalizer: write checks/dec12_final.json from the merge summary, the verify runs and the catalogues.
Usage (repository root): python checks/dec12_final/make_receipt.py BASE_CATALOGUE VERIFY_RESULTS EXTRA_JSON
EXTRA_JSON carries facts gathered elsewhere (pytest, wheel smoke test, comparisons build, repository sizes).
"""
import json, sys
from pathlib import Path
sys.set_int_max_str_digits(0)
base = {e['n']: e for e in json.load(open(sys.argv[1]))}
cur = json.load(open('catalogue.json')); by = {e['n']: e for e in cur}
ver = {r['n']: r for r in json.load(open(sys.argv[2]))}
extra = json.load(open(sys.argv[3]))
merge = json.load(open('checks/dec12_final/merge_summary.json'))
win = {t['n']: t for t in merge['table']}
reprice = {r['n'] for r in json.loads(Path('checks/dec12_final/reprice_large.json').read_text())}
rows = []
for e in cur:
    n = e['n']; o = base.get(n)
    if o and o['rank'] == e['rank'] and o['root_object'] == e['root_object']: continue
    w = win.get(n, {}).get('winner') or ('finalizer (sub-2.7 threshold padding)' if n == '240256665' else '?')
    if n in reprice: w = 'large, re-priced by the finalizer'
    v = ver.get(n)
    rows.append(dict(n=n, old_rank=o['rank'] if o else None, new_rank=e['rank'], winning_branch=w,
                     effective_exponent=e['effective_exponent'], construction=e['provenance']['construction'],
                     candidates=win.get(n, {}).get('candidates'),
                     verify=dict(command=f'python -m cwschemes verify {n}', outcome='PASS' if v and v['exit'] == 0 else ('FAIL' if v else 'not run'),
                                 seconds=v and v['seconds'], peak_rss_mb=v and v['peak_rss_mb'])))
worse = [n for n in base if n in by and int(by[n]['rank']) > int(base[n]['rank'])]
gone = [n for n in base if n not in by]
mono = dict(no_entry_worse=not worse, worse=worse, sizes_removed=gone,
            sizes_removed_expected=gone == ['58481954604699954390651197457640736657662025144749186797412271422'],
            note='the only removed size is the cropped width-6 graded size, moved on purpose by the graded branch')
sample = [dict(n=r['n'], outcome='PASS' if r['exit'] == 0 else 'FAIL', seconds=r['seconds'], peak_rss_mb=r['peak_rss_mb'])
          for r in ver.values() if r['kind'] == 'unchanged-sample']
wins = {}
for r in rows: wins[r['winning_branch']] = wins.get(r['winning_branch'], 0) + 1
out = dict(release='December 2026 (maths2612)', base_commit='906edce', entries=len(cur), base_entries=len(base),
           changed_or_added=len(rows), new_sizes=sum(r['old_rank'] is None for r in rows), winners=wins,
           merge_rule='per size the smallest certified rank among base and the four branches; tie with base keeps base; '
                      'tie between branches prefers small below 1,024 and mid otherwise; sizes removed on purpose stay removed',
           monotonicity=mono, verify_all_changed=dict(runs=len(rows), passed=sum(r['verify']['outcome'] == 'PASS' for r in rows)),
           verify_unchanged_sample=sample, dropped_objects=len(merge['dropped_objects']),
           dropped_root_objects=len(merge['dropped_root_objects']),
           kept_november_roots_for_tests=['979cf3b0 (1,024 gauged Z4)', 'ea1b1a83 (9,826 gauged Z4)',
                                          'fba1f62d (8,388,608 S_q packets)', 'a6a22436 (13,468,840,704 S_q packets)'],
           **extra, table=rows)
Path('checks/dec12_final.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps({k: v for k, v in out.items() if k not in ('table', 'verify_unchanged_sample')}, indent=1))
