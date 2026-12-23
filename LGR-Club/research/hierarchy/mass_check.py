"""Rational verification of all paths, with a separate exhaustive k-club oracle."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
import sys
from mass_branch import block, graph_masks, integer_product, merge, trial, vertices

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from check_large_k_solver import feasible


def cases():
    for n in range(1, 7):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            yield n, [pairs[i] for i in vertices(mask)], (2, 3)
    rng = Random(98031)
    for i in range(100):
        n = 7+i % 5
        p = (.13, .3, .45, .6)[i % 4]
        yield n, [e for e in combinations(range(n), 2) if rng.random() < p], (2, 3, 4, 5)


def check(adj, k, rng):
    n = len(adj)
    graph = graph_masks(adj)
    full = (1 << n)-1
    clubs = [s for s in range(1, full+1) if feasible(adj, list(vertices(s)), k)]
    # Do not test just one-vertex extensions: feasible sets need not be hereditary.
    maximal = []
    for s in sorted(clubs, key=int.bit_count, reverse=True):
        if not any(s & ~t == 0 for t in maximal):
            maximal.append(s)
    probs = defaultdict(Fraction)
    moments = defaultdict(Fraction)
    leaves = 0

    def walk(domain, mass, prob):
        nonlocal leaves
        group = block(graph, domain, k)
        assert sum(mass) == n
        if not group:
            leaves += 1
            assert domain in clubs
            probs[domain] += prob
            value = prob
            for v in vertices(domain):
                value *= mass[v]
            moments[domain] += value
            return
        assert len(group) >= 2
        total = sum(mass[v] for v in group)
        for keep in group:
            child = mass.copy()
            sub = merge(domain, child, group, keep)
            walk(sub, child, prob*Fraction(mass[keep], total))

    walk(full, [1]*n, Fraction(1))
    assert sum(probs.values()) == 1
    assert all(moments[s] == 1 and probs[s]*integer_product(n) >= 1 for s in maximal)
    assert len(maximal) <= integer_product(n)
    assert trial(graph, k, rng) in probs
    return leaves, len(maximal), sum(probs[s]*integer_product(n) == 1 for s in maximal)


if __name__ == '__main__':
    graphs = count = paths = certificates = equality = 0
    rng = Random(7781)
    for n, edges, radii in cases():
        adj = [[] for _ in range(n)]
        for x, y in edges:
            adj[x].append(y)
            adj[y].append(x)
        graphs += 1
        for k in radii:
            a, b, c = check(adj, k, rng)
            count += 1
            paths += a
            certificates += b
            equality += c
    print(f'{graphs=} {count=} {paths=} {certificates=} {equality=}')
