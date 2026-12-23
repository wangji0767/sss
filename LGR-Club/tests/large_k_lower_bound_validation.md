# k=5,6 lower-bound validation

The implementation is in `src/LargeKLowerBound.hpp` and is called once
from `Init` after the existing initial lower bound is available, before
the phase-1 reduction queue and DropAndInsert. It only raises `best_sz`.
No learned-policy coefficients or BnB branching rules were changed.

## Feasibility argument

Let C induce a connected subgraph of diameter d. Let S contain all
vertices within distance r of C. A shortest path from any x in S to C
stays in S. Connecting two such paths through C gives a path within
G[S] of length at most 2r+d. Thus:

- k=5: C is an edge, r=2, so diameter <=5.
- k=6: C is a simple 3-, 4-, or 5-cycle, r=2, so diameter <=6.
- A radius-3 vertex ball also has induced diameter <=6.

Adding a vertex never invalidates old paths. Each insertion is accepted
only after a BFS inside G[S union {v}] reaches every old member within k.
The code never uses distances through vertices outside the candidate.
Budget exhaustion returns only already certified candidates.

## Checks performed

- C++17 release build with the project warning flags: passed.
- AddressSanitizer and UndefinedBehaviorSanitizer run of the dedicated
  lower-bound test: passed.
- 240 small random graph/k combinations checked with exhaustive induced
  subgraph enumeration, plus budget, incumbent and disabled checks: passed.
- 56 complete solver runs, with the new heuristic enabled and disabled,
  checked against exhaustive optima: passed.
- Complete solver integration on the two structural examples below:
  the logged initial bound increased as expected; final answers agreed
  with the disabled baseline.

| Example | k | Existing initial ball bound | Enhanced initial bound | Final answer, enabled / disabled |
|---|---:|---:|---:|---:|
| Two adjacent centers, each with three length-2 arms | 5 | 11 | 14 | 14 / 14 |
| Five-cycle, each vertex with one length-2 arm | 6 | 13 | 15 | 15 / 15 |

These examples establish that the added seeds can improve the initial
ball bound. They do not show a better final bound than DropAndInsert,
or an end-to-end speedup on the paper benchmarks. Those claims require
paired benchmark measurements including heuristic time and search time.
The released learned policy supports only k=2,3,4; use full reduction
for these k=5,6 tests.
