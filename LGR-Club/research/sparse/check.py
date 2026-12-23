"""End-to-end checks including residual solving, input formats and the path witness."""
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from time import monotonic

from solve import FAST, ROOT, solve

sys.path.insert(0, str(ROOT / 'tests'))
from check_large_k_solver import optimum


def check_witness():
    file = Path(__file__).with_name('witness.txt')
    adj = [{i} for i in range(8)]
    for line in file.read_text().splitlines()[1:]:
        u, v = map(int, line.split())
        adj[u].add(v)
        adj[v].add(u)
    clique = {0, 1, 2, 4, 6, 7}
    domain = set().union(*(adj[x] for x in adj[1]))
    assert clique <= domain
    for v in clique:
        assert clique <= set().union(*(adj[x] for x in adj[v] & domain))
    assert optimum(adj, 2) == 5
    for mode in [0, 6, 1, 7]:
        stats, status, ans = solve(file, 2, monotonic()+5, 1024, mode, True)
        if mode in (1, 7):
            assert (status, ans, stats['remaining']) == ('accept', 5, 5)
        else:
            assert (status, ans, stats['remaining']) == ('preprocess', None, 8)


def check_io(no_power=False):
    rng = random.Random(71)
    cases = [(1, []), (6, []), (5, [(i, (i+1) % 5) for i in range(5)])]
    for i in range(21):
        n = 6+i % 5
        edges = [(u, v) for u in range(n) for v in range(u) if rng.random() < (i+1)/24]
        cases.append((n, edges))
    count = residual = 0
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp) / 'test.txt'
        for i, (n, edges) in enumerate(cases):
            adj = [set() for _ in range(n)]
            for u, v in edges:
                adj[u].add(v)
                adj[v].add(u)
            records = edges + [(v, u) for u, v in edges[:3]] + [(0, 0)]
            rng.shuffle(records)
            for k in (2, 3, 4):
                expected = optimum(adj, k)
                for fmt in range(3):
                    base = int(fmt != 0)
                    header = 'p edge ' if fmt == 2 else ''
                    tag = 'e ' if fmt == 2 else ''
                    lines = ['c test', f'{header}{n} {len(records)}', '']
                    lines += [f'{tag}{u+base}\t{v+base}' for u, v in records]
                    file.write_bytes(('\r\n'.join(lines)).encode())
                    stats, status, ans = solve(file, k, monotonic()+5, 1024, (i+fmt+k) % 7, no_power=no_power)
                    assert stats['n'] == n and stats['m'] == len(edges)
                    assert (status, ans) == ('accept', expected), (i, fmt, k, stats, status, ans)
                    count += 1
                    residual += int(stats['remaining'] > stats['lb'])
        for bad in ['3 1\n0 3', 'p edge 3 1\ne 0 1', '2 1\n', '2 1\n1 2 3']:
            file.write_text(bad)
            p = subprocess.run([FAST, file, '2', '4'], capture_output=True)
            assert p.returncode == 1 and not p.stdout
    assert residual > 0
    print(f'{count} exhaustive optimum checks passed, including {residual} residual solves')


if __name__ == '__main__':
    check_witness()
    check_io(no_power="--no-power" in sys.argv[1:])
