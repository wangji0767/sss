# Node-policy correctness validation (2026-10-30)

Scope: `LGR-Club/src/main.cpp` and the executable built by `make -C LGR-Club`.
The separate repository-root `main.cpp` was not changed.

The learned STOP only skips optional queued reductions. It cannot authorize a
vertex deletion or suppress mandatory distance propagation. With node policy
enabled, check every selected pair on node entry and after every deletion;
prune if its current induced-graph distance exceeds k. Enqueue all candidates
whose distance to any selected vertex exceeds k, even after STOP. Deletions
continue until the mandatory queue is exhausted. Compact consumed queue slots
before rescanning so a previously skipped vertex can be safely re-enqueued.

Safety argument: every completion is an induced subgraph of the active graph;
its distances cannot decrease when vertices are removed. Thus a distance > k
to an already selected vertex excludes a candidate from every completion.
Two incompatible selected vertices invalidate the node. Optional deletions
still use the existing certified neighborhood rule; STOP merely leaves more
vertices for exact search. Existing branching and coloring bounds remain.

Run: `python3 LGR-Club/tests/check_node_policy.py`

Independent Python oracle enumerates vertex subsets and computes BFS distances
inside each subset. 72 graphs (paths, cycles, cliques, empty and 60 fixed-seed
random graphs), k=2,3,4; 216 oracle cases; 864 solver runs under baseline,
always-STOP, always-CONTINUE and frozen V30. All answers matched. The test driver
uses a valid trivial incumbent and all anchored searches to avoid heuristic
solutions bypassing the tested search. 137 policy STOP events and 12,578
mandatory distance deletions were exercised across the policy runs.

After each anchored search, assert selected/candidate sets, active flags,
queue flags, and neighborhood counts restore. Independently recompute all-pairs
BFS on the original subgraph and compare every restored truncated distance.
All assertions passed. This validates the modified search path; finite tests
are not a formal verification of the entire existing solver. Performance of
the additional scans has not been established; the feature remains opt-in.
