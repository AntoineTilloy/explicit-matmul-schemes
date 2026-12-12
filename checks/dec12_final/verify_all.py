"""dec12 finalizer: run `python -m cwschemes verify <n>` for every entry changed or added relative to 906edce and a
fixed sample of 20 unchanged entries, in parallel on pinned cores; heavy sizes run alone at the end.
Usage (repository root, atlas): python checks/dec12_final/verify_all.py BASE_CATALOGUE OUTDIR CORES HEAVY...
Each run is `taskset -c <core> /usr/bin/time -f '%e %M' python -m cwschemes verify <n>` with an 8 GB address-space
limit; results (exit code, wall seconds, peak RSS) go to OUTDIR/results.json.
"""
import json, os, random, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import Queue
base = {e['n']: e for e in json.load(open(sys.argv[1]))}; out = Path(sys.argv[2]); out.mkdir(exist_ok=True, parents=True)
cores = [int(c) for c in sys.argv[3].split(',')]; heavy = set(sys.argv[4:])
cur = json.load(open('catalogue.json'))
changed = [e['n'] for e in cur if e['n'] not in base or {k: base[e['n']][k] for k in ('rank', 'root_object')} != {k: e[k] for k in ('rank', 'root_object')}]
same = sorted((e['n'] for e in cur if e['n'] not in changed), key=int)
sample = sorted(random.Random(20261212).sample(same, 20), key=int)
todo = [(n, 'changed') for n in changed] + [(n, 'unchanged-sample') for n in sample]
free = Queue(); [free.put(c) for c in cores]
def run(item):
    n, why = item; c = free.get()
    try:
        log = out/f'{n[:40]}.log'; t = time.monotonic()
        cmd = f"ulimit -v 8388608; exec taskset -c {c} /usr/bin/time -f 'TIME %e %M' python -m cwschemes verify {n}"
        p = subprocess.run(['bash', '-c', cmd], stdout=open(log, 'w'), stderr=subprocess.STDOUT)
        tail = log.read_text().strip().splitlines()
        tl = [l for l in tail if l.startswith('TIME ')]
        sec, kb = (float(tl[-1].split()[1]), int(tl[-1].split()[2])) if tl else (time.monotonic() - t, None)
        return dict(n=n, kind=why, exit=p.returncode, seconds=sec, peak_rss_mb=kb // 1024 if kb else None)
    finally: free.put(c)
light = [x for x in todo if x[0] not in heavy]; hv = [x for x in todo if x[0] in heavy]
with ThreadPoolExecutor(len(cores)) as ex: res = list(ex.map(run, light))
for x in hv: res.append(run(x))
json.dump(res, open(out/'results.json', 'w'), indent=1)
bad = [r for r in res if r['exit'] != 0]
print(len(res), 'runs,', len(bad), 'failures', [r['n'] for r in bad])
