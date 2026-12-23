"""Verify three explicit proofs and find lower bounds on power-graph clique numbers."""
import csv
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / 'instance' / 'DIMACS'


def read(name):
    with (DATA / name).open() as f:
        n, m = map(int, next(f).split())
        adj = {v: set() for v in range(1, n+1)}
        for _ in range(m):
            u, v = map(int, next(f).split())
            adj[u].add(v)
            adj[v].add(u)
    return adj


def ball(adj, allowed, u, k):
    seen = frontier = {u}
    for _ in range(k):
        frontier = (set().union(*(adj[v] for v in frontier)) & allowed) - seen
        if not frontier:
            break
        seen = seen | frontier
    return seen


def proof(name, k, root, size, omitted, groups, support, changes):
    g = read(name+'.txt')
    R = ball(g, set(g), root, k)
    H = {u: ball(g, R, u, k) for u in R}
    Q = R - omitted
    assert len(Q) == size and all(Q <= H[u] for u in Q)
    # All non-singleton classes are given. The rest are singleton classes.
    used = set()
    for group in groups:
        assert set(group) <= R and used.isdisjoint(group)
        assert all(v not in H[u] for u,v in combinations(group,2))
        used.update(group)
    assert len(groups) + len(R-used) == size
    a, b, c, w = support
    assert {a,b,c} <= Q-used and b not in g[a]
    assert g[a] & ball(g,R,b,k-1) == {w} and w not in H[c]
    clubs = [(Q-minus) | plus for minus,plus in changes]
    assert len(clubs[0]) == size-1
    for S in clubs:
        assert root in S and S <= R and all(ball(g,S,u,k)==S for u in S)
    assert all(any({u,v} <= S for S in clubs) for u,v in combinations(Q,2))
    print(f'{name} root={root} k={k}: all {size*(size-1)//2} pairs witnessed, '
          f'omega=chi={size}, optimum={size-1}')


def certificates():
    proof('adjnoun', 2, 17, 19, {72,19,76,50,60,74,106},
          [(55,72),(19,37),(26,76),(50,103),(28,60),(14,74),(85,106)],
          (69,16,2,76),
          [({16},set()), ({25,27,28,52,55,69,71,85},set()), ({2,26,38},{76})])
    proof('dolphins', 3, 1, 30, {2,3,8,13,20,28,31,36,40,47,50,54,55,56,59},
          [(20,46,59),(40,43,47),(28,39,56),(36,37),(51,55),(48,54),
           (31,44),(19,50),(2,30),(3,4),(13,60),(8,52)],
          (62,11,24,3), [({62},set()), ({11,29,43,48},set()), ({4,24,60},{3})])
    proof('polbooks', 4, 67, 66,
          {36,40,43,45,47,55,60,61,62,63,64,82,88,89,90,91,93,95,96,97,98,99,100,101,102,104,105},
          [(10,64),(57,96),(26,95),(58,104),(49,60),(47,92),(27,99),(55,81),
           (45,80),(43,75),(40,74),(36,71),(41,105),(46,100),(13,101),(9,98),
           (23,93),(48,82),(56,91),(11,90),(19,89),(2,88),(12,97),(4,102),
           (14,62),(42,63),(28,61)],
          (103,21,79,47),
          [({79,92},{47}), ({2,4,9,10,11,12,13,14,19,21,23,25,26,27,28,41,42,46,48,49,56,57,58},
                            {60,61,62,63,64,82,88,89,90,91,93,95,96,97,98,99,100,101,102,104,105}),
           ({94,103},set())])


def greedy_clique(H):
    # Delete a minimum-degree vertex until the remaining induced graph is complete.
    active = set(H)
    deg = {v:len(H[v]) for v in H}
    while active:
        u = min(active, key=lambda v:(deg[v],v))
        if deg[u] == len(active):
            break
        active.remove(u)
        for v in H[u] & active:
            deg[v] -= 1
    assert all(active <= H[v] for v in active)
    return active


def summarize():
    with (HERE / 'balls.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==2109
    graphs = {r['graph']:read(r['graph']) for r in rows}
    for r in rows:
        for key in r.keys()-{'graph'}:
            r[key] = int(r[key])
        assert r['best']==min(r['cap2'],r['path'],r['fixed']) <= r['ds']
        r['below_clique'] = False
        if r['best'] < r['ds']:
            g = graphs[r['graph']]
            R = ball(g, set(g), r['root'], r['k'])
            assert len(R)==r['n']
            H = {u:ball(g,R,u,r['k']) for u in R}
            Q = greedy_clique(H)
            assert len(Q) <= r['fixed']
            r['below_clique'] = len(Q)>r['best']
    print('k balls cap2<ds fixed<ds path<ds best<ds best<fixed best<clique total_drop max_drop')
    for k in (2,3,4,None):
        t = [r for r in rows if k is None or r['k']==k]
        drops = [r['ds']-r['best'] for r in t]
        print(k or 'all', len(t), *(sum(r[s]<r['ds'] for r in t)
              for s in ('cap2','fixed','path','best')), sum(r['best']<r['fixed'] for r in t),
              sum(r['below_clique'] for r in t),sum(drops),max(drops))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please enable Python assertions')
    certificates()
    summarize()
