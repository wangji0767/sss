"""Deterministic exact algorithm. See MASS_BRANCH.md for time and space bounds."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
import argparse
from pathlib import Path

from mass_branch import block, graph_masks, read_graph, vertices


def masks(b, size):
    for subset in combinations(range(b), size):
        yield sum(1 << v for v in subset)


@lru_cache(maxsize=None)
def cover(b):
    """Every subset S fits in some returned Y with |Y| <= 2 |S|."""
    if not b:
        return (0,)
    family = [(1 << b)-1, 0]
    for s in range(1, (b+1)//2):
        todo = set(masks(b, s))
        while todo:
            choice = max(masks(b, 2*s),
                         key=lambda y: sum((x & ~y) == 0 for x in todo))
            family.append(choice)
            todo = {x for x in todo if x & ~choice}
    return tuple(family)


@dataclass
class Stats:
    domains: int = 0
    calls: int = 0
    fanout: int = 0
    budget_cuts: int = 0
    leaves: int = 0


def exact(adj, k, check=False, pieces=6, direct=False):
    """Default six balanced blocks. The tests also exercise a single block."""
    if pieces < 1 or k < 1:
        raise ValueError('invalid pieces or k')
    n = len(adj)
    graph = graph_masks(adj)
    stats = Stats()
    best = 0

    def search(domain, budget):
        nonlocal best
        stats.calls += 1
        if domain.bit_count() <= best.bit_count():
            return
        group = block(graph, domain, k)
        if not group:
            stats.leaves += 1
            best = domain
            return
        cost = len(group)-1
        if cost > budget:
            stats.budget_cuts += 1
            return
        assert cost > 0
        rest = domain & ~sum(1 << v for v in group)
        stats.fanout = max(stats.fanout, len(group))
        for v in group:
            # v remains optional. A solution that omits the whole block
            # is contained in every child, so no separate child is needed.
            search(rest | (1 << v), budget-cost)

    def generate(i, domain):
        if i == pieces:
            stats.domains += 1
            start = stats.calls
            budget = domain.bit_count()//2
            search(domain, budget)
            if check:
                assert stats.calls-start <= (1 << (budget+1))-1
            return
        left, right = n*i//pieces, n*(i+1)//pieces
        for mask in cover(right-left):
            generate(i+1, domain | (mask << left))

    if direct:
        # Grow a connected set of size k+1, or exhaust each component.
        # Its diameter is at most k, so only strictly better sets are needed.
        rest = (1 << n)-1
        while rest and best.bit_count() < k+1:
            current = 0
            fringe = rest & -rest
            while fringe and current.bit_count() < k+1:
                bit = fringe & -fringe
                current |= bit
                rest ^= bit
                fringe = (fringe | graph[bit.bit_length()-1]) & rest
            if current.bit_count() > best.bit_count():
                best = current
        if best.bit_count() == k+1 and n > k+1:
            stats.domains = 1
            search((1 << n)-1, n-k-2)
            if check:
                assert stats.calls <= (1 << (n-k-1))-1
    else:
        generate(0, 0)
    return best, stats


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('graph', type=Path)
    parser.add_argument('-k', type=int, required=True)
    parser.add_argument('--base', type=int, choices=[0, 1], default=1)
    args = parser.parse_args()
    answer, stats = exact(read_graph(args.graph, args.base), args.k)
    print('optimum', answer.bit_count())
    print('vertices', *(v+args.base for v in vertices(answer)))
    print(stats)
