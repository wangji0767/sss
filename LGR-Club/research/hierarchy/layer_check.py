"""Exhaustive functional and leaf-count checks for the layer branching prototype."""
import itertools
import random
import sys
from pathlib import Path

from layer_branch import solve
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from check_large_k_solver import feasible, optimum


def cases():
    for n in range(1, 7):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            yield n, [edge for j, edge in enumerate(pairs) if mask >> j & 1], range(2, n+1)
    rng = random.Random(19073)
    for i in range(160):
        n = 8 + i % 5
        prob = (.12, .22, .3, .45)[i % 4]
        yield n, [e for e in itertools.combinations(range(n), 2) if rng.random() < prob], range(2, 7)


if __name__ == '__main__':
    total = forced = empty = fanout = 0
    for n, edges, radii in cases():
        adj = [[] for _ in range(n)]
        for a, b in edges:
            adj[a].append(b)
            adj[b].append(a)
        for k in radii:
            expected = optimum(adj, k)
            for bound in (False, True):
                answer, stats = solve(adj, k, check=True, use_bound=bound)
                vertices = [i for i in range(n) if answer >> i & 1]
                assert len(vertices) == expected and feasible(adj, vertices, k), (edges, k, answer)
                total += 1
                forced += stats.forced
                empty += stats.empty
                fanout = max(fanout, stats.max_fanout)
    print(f'{total} runs passed, forced={forced}, empty={empty}, max_fanout={fanout}')
    assert forced and empty and fanout >= 3
