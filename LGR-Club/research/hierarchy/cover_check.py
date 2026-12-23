"""Validate local covers, worst-case call counts and optimum witnesses."""
from mass_check import cases, feasible, vertices
from cover_branch import exact, cover
from check_large_k_solver import optimum
from random import Random


def check():
    subsets = runs = cuts = fanout = 0
    for b in range(15):
        family = cover(b)
        for x in range(1 << b):
            assert any(x & ~y == 0 and y.bit_count() <= 2*x.bit_count() for y in family)
            subsets += 1
    print('cover subsets', subsets, flush=True)
    for n, edges, radii in cases():
        adj = [[] for _ in range(n)]
        for a, b in edges:
            adj[a].append(b)
            adj[b].append(a)
        for k in radii:
            want = optimum(adj, k)
            # For small graphs also test a nontrivial single covering table.
            for pieces in (1, 6):
                answer, stats = exact(adj, k, check=True, pieces=pieces)
                assert answer.bit_count() == want and feasible(adj, list(vertices(answer)), k)
                runs += 1
                cuts += stats.budget_cuts
                fanout = max(fanout, stats.fanout)
    print(f'{runs=} {cuts=} {fanout=}', flush=True)
    assert fanout >= 3 and cuts
    rng = Random(67)
    for i in range(8):
        n = 13+i % 4
        adj = [[] for _ in range(n)]
        for a in range(n):
            for b in range(a):
                if rng.random() < (0.16+0.05*(i % 4)):
                    adj[a].append(b)
                    adj[b].append(a)
        k = 2+i//4
        want = optimum(adj, k)
        answer, stats = exact(adj, k, check=True)
        assert answer.bit_count() == want and feasible(adj, list(vertices(answer)), k)
        print(n, k, want, stats, flush=True)


if __name__ == '__main__':
    check()
