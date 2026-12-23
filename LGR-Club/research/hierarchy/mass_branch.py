"""Multiway weighted conflict sampling. See MASS_BRANCH.md for guarantees."""
import argparse
import random
from pathlib import Path


def integer_product(n):
    """Largest product of positive integer parts of n."""
    if n < 4:
        return max(n, 1)
    q, r = divmod(n, 3)
    return (3**q, 4*3**(q-1), 2*3**q)[r]


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def graph_masks(adj):
    return tuple(sum(1 << u for u in set(row)) for row in adj)


def block(graph, domain, k):
    """Greedily find a pairwise incompatible block. Recompute in this domain."""
    pool = domain
    group = []
    while pool:
        bit = pool & -pool
        group.append(bit.bit_length()-1)
        seen = front = bit
        for _ in range(k):
            union = 0
            for v in vertices(front):
                union |= graph[v]
            front = union & domain & ~seen
            if not front:
                break
            seen |= front
        if len(group) == 1 and seen == domain:
            # This vertex is compatible with everyone. Try another first vertex.
            group.clear()
            pool ^= bit
        else:
            pool &= ~seen
    return group


def merge(domain, mass, group, keep):
    total = 0
    for v in group:
        total += mass[v]
        mass[v] = 0
        if v != keep:
            domain ^= 1 << v
    mass[keep] = total
    return domain


def trial(graph, k, rng):
    n = len(graph)
    domain = (1 << n)-1
    mass = [1]*n
    while True:
        group = block(graph, domain, k)
        if not group:
            return domain
        ticket = rng.randrange(sum(mass[v] for v in group))
        for keep in group:
            ticket -= mass[keep]
            if ticket < 0:
                break
        domain = merge(domain, mass, group, keep)


def sample(adj, k, trials, seed=None):
    if k < 1 or trials < 1:
        raise ValueError('k and trials must be positive')
    graph = graph_masks(adj)
    rng = random.Random(seed) if seed is not None else random.SystemRandom()
    best = 0
    for _ in range(trials):
        result = trial(graph, k, rng)
        if result.bit_count() > best.bit_count():
            best = result
            if best.bit_count() == len(graph):
                break
    return list(vertices(best))


def read_graph(path, base):
    with path.open() as f:
        n, m = map(int, next(f).split())
        adj = [set() for _ in range(n)]
        for _ in range(m):
            a, b = (int(s)-base for s in next(f).split())
            if not (0 <= a < n and 0 <= b < n and a != b):
                raise ValueError('invalid edge or wrong --base')
            adj[a].add(b)
            adj[b].add(a)
        return adj


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('graph', type=Path)
    parser.add_argument('-k', type=int, required=True)
    parser.add_argument('--base', type=int, choices=[0, 1], default=1)
    parser.add_argument('--trials', type=int, required=True)
    parser.add_argument('--seed', type=int)
    args = parser.parse_args()
    adj = read_graph(args.graph, args.base)
    answer = sample(adj, args.k, args.trials, args.seed)
    print('candidate_size', len(answer))
    print('vertices', *(v+args.base for v in answer))
    print('worst_case_trials_for_99pct', 5*integer_product(len(adj)))
