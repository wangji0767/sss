#!/usr/bin/env python3
"""Compare k=5/6 solver runs, enabled/disabled, with an exhaustive oracle."""
import collections
import pathlib
import random
import re
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOLVER = ROOT / 'build/bin/mkcb'


def feasible(adj, subset, k):
    members = set(subset)
    for source in subset:
        distances = {source: 0}
        queue = collections.deque([source])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v in members and v not in distances:
                    distances[v] = distances[u] + 1
                    queue.append(v)
        if len(distances) != len(subset) or max(distances.values()) > k:
            return False
    return True


def optimum(adj, k):
    best = 0
    for mask in range(1, 1 << len(adj)):
        if mask.bit_count() <= best:
            continue
        subset = [v for v in range(len(adj)) if mask & (1 << v)]
        if feasible(adj, subset, k):
            best = len(subset)
    return best


def main():
    rng = random.Random(20261029)
    graphs = []
    graphs.append(('path', 12, [(i, i + 1) for i in range(11)]))
    graphs.append(('cycle', 12, [(i, (i + 1) % 12) for i in range(12)]))
    for i in range(12):
        n = 10
        p = 0.05 + i * 0.06
        edges = [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]
        graphs.append((f'random-{i}', n, edges))
    count = 0
    with tempfile.TemporaryDirectory(prefix='large-k-lb-') as tmp:
        for name, n, edges in graphs:
            path = pathlib.Path(tmp) / (name + '.txt')
            path.write_text(f'{n} {len(edges)}\n' + ''.join(f'{u} {v}\n' for u, v in edges))
            adj = [[] for _ in range(n)]
            for u, v in edges:
                adj[u].append(v)
                adj[v].append(u)
            for k in (5, 6):
                expected = optimum(adj, k)
                for budget in ('0', '0.1'):
                    extra = []
                    run = subprocess.run([str(SOLVER), str(path), '-k', str(k),
                                          '-time', '10', '-large-k-lb-time', budget] + extra,
                                         capture_output=True, text=True, timeout=15, check=True)
                    match = re.search(r'^ANS:(\d+)$', run.stdout, re.MULTILINE)
                    assert 'OUT:accept' in run.stdout and match, run.stdout + run.stderr
                    assert int(match[1]) == expected, (name, k, budget, expected, run.stdout)
                    count += 1
    print(f'{count} enabled/disabled solver runs agree with exhaustive optima')


if __name__ == '__main__':
    main()
