"""Run all search variants against a subset oracle with checkpoint assertions."""
import os
import random
import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path

from bench import MODES, BUILD, ROOT

sys.path.insert(0, str(ROOT / 'research/capacity'))
from check_loss import optimum


def check():
    rng = random.Random(62521)
    counts = [[0,0,0,0] for _ in MODES]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'case.txt'
        for z in range(114):
            n = 7+z%5 if z < 90 else 13+z%3
            g = {i:set() for i in range(n)}
            edges = []
            for i,j in combinations(g, 2):
                if rng.random() < [.2,.3,.4,.5,.6,.7][(z//5)%6]:
                    g[i].add(j)
                    g[j].add(i)
                    edges.append((i,j))
            path.write_text(f'{n} {len(edges)}\n'+''.join(f'{i+1} {j+1}\n' for i,j in edges))
            for k in (2,3,4):
                expected = optimum(g,k)
                for mode in range(len(MODES)):
                    r = subprocess.run([BUILD/'check',path,'-k',str(k),'-quiet'],
                                       env={**os.environ, 'CLUB_CAP':str(mode)},
                                       text=True,capture_output=True,check=True,timeout=10)
                    assert f'ANS:{expected}\n' in r.stdout and 'OUT:accept' in r.stdout, (z,k,mode)
                    _, _, tests, _, rejected, cuts, deep, _ = r.stderr.split()
                    for idx,x in enumerate([tests,rejected,cuts,deep]):
                        counts[mode][idx] += int(x)
    print(114*3*len(MODES), 'searches passed')
    print('mode checks rejected cuts multiple_fixed')
    for name,vals in zip(MODES,counts):
        print(name, *vals)
    assert all(c[0] and c[3] for c in counts[1:])


if __name__ == '__main__':
    check()
