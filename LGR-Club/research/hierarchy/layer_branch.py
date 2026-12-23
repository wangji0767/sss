"""Reference implementation for LAYER_BRANCH.md. Vertices are numbered from zero."""
from dataclasses import dataclass
from math import prod


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


@dataclass
class Stats:
    intervals: int = 0
    forced: int = 0
    empty: int = 0
    skipped: int = 0
    children: int = 0
    max_fanout: int = 0
    leaves: int = 0


def solve(adj, k, check=False, use_bound=True):
    """Return one maximum club as a bit mask, plus search counters."""
    rows = {1 << i: sum(1 << j for j in set(row)) for i, row in enumerate(adj)}
    stats = Stats()
    best = 0
    phi = (1+5**.5)/2

    def layers(domain, root, depth):
        seen = front = root
        for _ in range(depth+1):
            yield front
            neighbors = 0
            for v in bits(front):
                neighbors |= rows[v]
            front = neighbors & domain & ~seen
            if not front:
                break
            seen |= front

    def search(domain, fixed, required):
        nonlocal best
        # One multiway node. Keep following the exclusion prefix locally.
        count = 0
        while True:
            if use_bound and domain.bit_count() <= best.bit_count():
                break
            pending = []
            for group in required:
                if group & fixed:
                    continue
                live = group & domain
                if not live:
                    stats.empty += 1
                    stats.max_fanout = max(stats.max_fanout, count)
                    return
                if live.bit_count() == 1:
                    fixed |= live
                    stats.forced += 1
                    stats.skipped += 1
                else:
                    pending.append(live)
            required = pending
            # Recompute a mandatory ball after every domain change.
            for v in bits(fixed):
                ball = sum(layers(domain, v, k))
                if fixed & ~ball:
                    stats.max_fanout = max(stats.max_fanout, count)
                    return
                if ball != domain:
                    domain = ball
                    break
            else:
                rank = {v: g.bit_count() for g in pending for v in bits(g)}
                chosen = 0
                key = None
                for v in bits(domain & ~fixed):
                    bad = domain & ~sum(layers(domain, v, k))
                    if bad:
                        score = (rank.get(v, len(adj)+1), -bad.bit_count())
                        if key is None or score < key:
                            key, chosen, conflicts = score, v, bad
                if not chosen:
                    if domain.bit_count() > best.bit_count():
                        best = domain
                    stats.leaves += 1
                    break
                # First chosen vertex in the current conflict order.
                child = domain & ~conflicts
                if all(g & child for g in pending):
                    count += 1
                    stats.children += 1
                    search(child, fixed | chosen, pending)
                else:
                    stats.empty += 1
                domain ^= chosen
            # Either the hull shrank or one more pivot has been excluded.
        stats.max_fanout = max(stats.max_fanout, count)

    rest = (1 << len(adj))-1
    while rest:
        comp = sum(layers(rest, rest & -rest, len(adj)))
        rest ^= comp
        if use_bound and comp.bit_count() <= best.bit_count():
            continue
        groups = max((list(layers(comp, v, len(adj))) for v in bits(comp)), key=len)
        if len(groups) <= k+1:
            if comp.bit_count() > best.bit_count():
                best = comp
            continue
        # Longer intervals first. The layers are frozen for this component.
        for width in range(k+1, 0, -1):
            for start in range(len(groups)-width+1):
                required = groups[start:start+width]
                domain = sum(required)
                if use_bound and domain.bit_count() <= best.bit_count():
                    continue
                stats.intervals += 1
                before = stats.leaves
                search(domain, 0, required)
                if check:
                    cap = prod(phi**g.bit_count()-1/phi for g in required)
                    assert stats.leaves-before <= cap + 1e-7*cap
    return best, stats
