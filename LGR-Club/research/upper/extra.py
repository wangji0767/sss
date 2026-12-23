"""One more paired run on real graphs and larger random root subproblems."""
from bench import BUILD, ROOT, HERE, FIELDS, MODES, DATA
import csv
import os
import random
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor


def jobs():
    yield DATA/'data.txt',3
    for path in sorted((ROOT.parent/'instance/small_instance').glob('*.txt')):
        for k in (2,3,4):
            yield path,k
    for k,n,p in [(2,135,.104),(2,165,.085),(3,140,.045),(3,180,.034),(4,170,.026),(4,225,.019)]:
        for seed in (2901,2902):
            rng = random.Random(seed)
            edges = [(i,j) for i in range(n) for j in range(i) if rng.random()<p]
            path = BUILD/f'extra_{k}_{n}_{seed}.txt'
            path.write_text(f'{n} {len(edges)}\n'+''.join(f'{i+1} {j+1}\n' for i,j in edges))
            yield path,k


def pair(item):
    idx,(path,k) = item
    rows=[]
    for mode in ([0,3] if idx%2==0 else [3,0]):
        r = subprocess.run([BUILD/'main',path,'-k',str(k),'-time','8','-quiet'],
                           env={**os.environ,'CLUB_UB':str(mode)},capture_output=True,
                           text=True,timeout=20)
        status = re.search(r'^OUT:(\w+)',r.stdout,re.M)[1]
        assert status in ('accept','time_out'), (path,r.stdout,r.stderr)
        row=[path.stem,k,MODES[mode],0]
        if status=='accept':
            row.append(re.search(r'^ANS:(\d+)',r.stdout,re.M)[1])
            row.extend(re.search(r'^UB (.*)$',r.stderr,re.M)[1].split())
            row.append(re.search(r'^CPU_TIME:([.\d]+)',r.stdout,re.M)[1])
        else:
            row.extend(['']*(len(FIELDS)-len(row)))
        rows.append(row+[status])
    assert len({r[4] for r in rows if r[4]})<=1
    return rows


if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool, (HERE/'extra.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow(FIELDS+['status'])
        for rows in pool.map(pair,enumerate(jobs())):
            w.writerows(rows)
            f.flush()
