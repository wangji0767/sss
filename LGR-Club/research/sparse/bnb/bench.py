"""CPU timings of the same search executable, rotating mode order within each case."""
import csv
import os
import re
import statistics
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

from build import HERE, ROOT, BUILD

sys.path.insert(0, str(ROOT / 'research/capacity'))
from samples import generate

MODES = ['off','hub','intersection','local','first8','after8','after2','after_hub']
DATA = ROOT.parent / 'instance' / 'DIMACS'
FIELDS = 'graph k mode rep answer nodes checks probes rejected cuts multiple_fixed search_cpu cpu'.split()


def test(item):
    file, k = item
    rows = []
    for rep in range(3):
        for i in range(len(MODES)):
            mode = (i + 3*rep + k) % len(MODES)
            r = subprocess.run([BUILD/'main', file, '-k', str(k), '-quiet', '-time', '60'],
                               env={**os.environ, 'CLUB_CAP':str(mode)}, capture_output=True,
                               text=True, check=True, timeout=75)
            assert 'OUT:accept' in r.stdout, (file, r.stdout)
            ans = re.search(r'^ANS:(\d+)', r.stdout, re.M)[1]
            cpu = re.search(r'^CPU_TIME:([.\d]+)', r.stdout, re.M)[1]
            tag, *stats = r.stderr.strip().split()
            assert tag == 'CAP' and len(stats) == 7
            rows.append([file.stem,k,MODES[mode],rep,ans,*stats,cpu])
    assert len({r[4] for r in rows}) == 1
    return rows


def summary():
    sets = defaultdict(list)
    with (HERE/'results.csv').open() as f:
        for row in csv.DictReader(f):
            sets[row['graph'],int(row['k']),row['mode']].append(row)
    print('group mode cases', *FIELDS[5:])
    for group in ['all','real','football3','k2','k3','k4']:
        for mode in MODES:
            cases = [rows for (name,k,m),rows in sets.items() if m == mode and (
                group == 'all' or (group == 'real' and not name.startswith('g')) or
                (group == 'football3' and name == 'football' and k == 3) or group == 'k'+str(k))]
            vals = [sum(statistics.median(float(r[field]) for r in rows) for rows in cases)
                    for field in FIELDS[5:]]
            print(group,mode,len(cases),*(round(x,5) for x in vals))


if __name__ == '__main__':
    if '--summary' not in sys.argv:
        files = [(DATA/(name+'.txt'),k) for name in
                 'adjnoun dolphins football jazz karate lesmis polbooks'.split() for k in (2,3,4)]
        files += list(generate(BUILD / 'random'))
        with ThreadPoolExecutor(4) as pool, (HERE/'results.csv').open('w') as f:
            w = csv.writer(f)
            w.writerow(FIELDS)
            for rows in pool.map(test,files):
                w.writerows(rows)
                f.flush()
    summary()
