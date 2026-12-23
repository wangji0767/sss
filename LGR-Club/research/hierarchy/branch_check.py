"""Verify the rank-zero subtree in BRANCHING.md using the actual no-power solver."""
from itertools import combinations, product
from pathlib import Path
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def instance(p, path):
    groups = [range(i, i+3) for i in range(0, 3*p, 3)]
    edges = []
    for i in range(3*p, 3*p+18, 6):
        groups.extend([range(j, j+2) for j in (i, i+2, i+4)])
        edges.extend([(i, i+2), (i, i+3), (i+1, i+4), (i+1, i+5)])
    digits = 0
    while 3**digits < len(groups):
        digits += 1
    start = 3*p+18
    maps = [(0, 0, b) for b in range(3)]
    maps.extend(product(range(digits), (1, 2), range(3)))
    n = start+len(maps)
    for vertex, (digit, a, b) in enumerate(maps, start):
        for i, group in enumerate(groups):
            pos = (a*(i // 3**digit)+b) % 3
            if pos < len(group):
                edges.append((vertex, group[pos]))
    edges.extend(combinations(range(start, n), 2))
    with path.open('w') as f:
        print(n, len(edges), file=f)
        for x, y in edges:
            print(x+1, y+1, file=f)
    return n, len(maps)+p+12


def compile_probe(tmp):
    code = (ROOT/'src/main.cpp').read_text()
    for hook, replacement in [
        ('void Search(pair<int, int> op', '''static bool rank_zero;
static long long frontier, calls;
static int frontier_size;
void Search(pair<int, int> op'''),
        ('int pick = Pick( U, 0);', '''int pick = Pick( U, 0);
    if (rank_zero && F.size()+U.size()==frontier_size) ++frontier;'''),
        ('Search({0,1}, F, U);', '''rank_zero = g.core[root]==0;
        Search({0,1}, F, U);'''),
        ('int stateF = F.checkpoint();', '''if (rank_zero) ++calls;
    int stateF = F.checkpoint();'''),
        ('if(g.V)BnB(g);', '''frontier_size = atoi(getenv("FRONTIER_SIZE"));
        fprintf(stderr,"initial %d\\n", best_sz);
        if(g.V)BnB(g);
        fprintf(stderr,"probe %lld %lld\\n", frontier, calls);''')]:
        if code.count(hook) != 1:
            raise RuntimeError(f'Unexpected instrumentation site {hook}')
        code = code.replace(hook, replacement)
    src = tmp/'probe.cpp'
    src.write_text(code)
    exe = tmp/'probe'
    subprocess.run(['g++', '-std=c++17', '-O3', '-march=native', '-DLGR_NO_POWER',
                    '-I', ROOT/'src', src, '-o', exe], check=True)
    return exe


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        exe = compile_probe(tmp)
        print('p n initial optimum frontier rank_zero_calls', flush=True)
        for p in range(4, 11):
            path = tmp/'graph.txt'
            n, opt = instance(p, path)
            run = subprocess.run([exe, path, '-k', '2', '-quiet'], text=True, check=True,
                                 env=dict(os.environ, FRONTIER_SIZE=str(opt+6), LGR_KDN='batch'),
                                 capture_output=True, timeout=180)
            assert 'OUT:accept' in run.stdout and f'GV:{n}\n' in run.stdout, run.stdout
            assert f'ANS:{opt}\n' in run.stdout, run.stdout
            initial = int(re.search(r'^initial (\d+)', run.stderr, re.M)[1])
            count, calls = map(int, re.search(r'^probe (\d+) (\d+)', run.stderr, re.M).groups())
            print(p, n, initial, opt, count, calls, flush=True)
            assert count == 3**(p-1) and calls >= 2*count-1
