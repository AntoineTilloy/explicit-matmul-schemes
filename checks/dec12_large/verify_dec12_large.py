#!/usr/bin/env python3
"""Run `python -m cwschemes verify <n>` on every entry changed by build_dec12_large.py and write the
receipt checks/dec12_large.json (old and new ranks, recipe, command, outcome, timing).

Usage, from the repository root: python checks/dec12_large/verify_dec12_large.py [--jobs K]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[2]


def run(n):
    cmd = [sys.executable, '-m', 'cwschemes', 'verify', str(n)]
    start = time.monotonic()
    p = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, env=dict(os.environ))
    seconds = time.monotonic() - start
    out = None
    if p.returncode == 0:
        out = json.loads(p.stdout.strip().splitlines()[-1])
    return n, dict(command=f'python -m cwschemes verify {n}', returncode=p.returncode, wall_seconds=round(seconds, 1),
                   passed=p.returncode == 0 and out is not None and out['rank'] == str(build[n]['new_rank']),
                   result=out, stderr_tail=p.stderr[-2000:] if p.returncode else '')


def summary(res):
    if res is None:
        return None
    keep = {k: res[k] for k in ('n', 'rank', 'mode', 'dependencies', 'new_support_audits', 'sub_2_7', 'coefficient_queries') if k in res}
    if 'strassen_packet_checks' in res:
        keep['strassen_packet_checks'] = [dict(q=c['q'], power=c['power'], products=c['products'], packet_rank=c['packet_rank'],
                                               exact_packet_entries=c['exact_packet_entries']['passed'])
                                          for c in res['strassen_packet_checks']]
    if 'strassen_quotient_checks' in res:
        keep['strassen_quotient_checks'] = res['strassen_quotient_checks']
    if 'z4_quotient_checks' in res:
        keep['z4_quotient_checks'] = [dict(q=c['q'], unit_rank=c['unit_rank'], packet=c['exact_packet_entries']['passed'])
                                      for c in res['z4_quotient_checks']]
    return keep


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    record = json.loads((REPO / 'checks/dec12_large/build.json').read_text())
    build = {int(c['n']): c for c in record['changes']}
    results = {}
    with ThreadPoolExecutor(args.jobs) as ex:
        for n, r in ex.map(run, sorted(build)):
            results[n] = r
            print(n, r['passed'], r['wall_seconds'], flush=True)
    entries = []
    for n in sorted(build):
        c, r = build[n], results[n]
        entries.append(dict(n=str(n), old_rank=c['old_rank'], new_rank=c['new_rank'], research_target=c['target'],
                            source=c['source'], recipe=c['recipe'], full_n=c['full_n'], root_object=c['root_object'],
                            old_exponent=c['old_exponent'], new_exponent=c['new_exponent'],
                            verification=dict(command=r['command'], passed=r['passed'], wall_seconds=r['wall_seconds'],
                                              summary=summary(r['result']), stderr_tail=r['stderr_tail'])))
    receipt = dict(format='cwschemes-receipt-dec12-large-v1', status='PASS' if all(r['passed'] for r in results.values()) else 'FAIL',
                   build_record='checks/dec12_large/build.json', build_script_sha256=record['script_sha256'],
                   environment=dict(host='atlas', python=sys.version.split()[0], cores='one core per job (taskset)',
                                    blas_threads=os.environ.get('OPENBLAS_NUM_THREADS')),
                   entries=entries)
    (REPO / 'checks/dec12_large.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(receipt['status'])
