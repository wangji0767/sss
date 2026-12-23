#pragma once
#include <algorithm>
#include <cassert>
#include <vector>

extern void check_time();

// Threshold oracle for the hierarchy in research/hierarchy/README.md.
// At depth 0 only anchors have to see the entire surviving domain.
// Each further level optimizes over all first-choice orders.
class AnchorBound {
    using Rows = std::vector<std::vector<int>>;
    using List = std::vector<int>;
    using Flags = std::vector<unsigned char>;
    const Rows &graph;
    const int k;
    const long long target;
    const List weight; // Empty means unit weights.
    long long mass = 0;
    List vertices, anchors, trail, queue;
    Flags active, forced, seen;

    int value(int x) const { return weight.empty() ? 1 : weight[x]; }
    int size() const { return int(vertices.size()-trail.size()); }
    void drop(int x) {
        assert(active[x] && !forced[x]);
        mass -= value(x);
        active[x] = 0;
        trail.push_back(x);
    }
    void restore(size_t mark) {
        while (trail.size() > mark) {
            mass += value(trail.back());
            active[trail.back()] = 1;
            trail.pop_back();
        }
    }

    // Largest induced subdomain on which every anchor is universal
    // within k steps. A vertex deleted by one anchor may break another path.
    bool hull() {
        if (mass < target) return false;
        int before;
        do {
            before = size();
            for (auto it=anchors.rbegin(); it!=anchors.rend(); ++it) {
                const int f = *it;
                check_time();
                for (int y : queue) seen[y] = 0;
                queue.clear();
                queue.push_back(f);
                seen[f] = 1;
                size_t head = 0;
                for (int d=0; d<k && head<queue.size() && int(queue.size())<size(); ++d) {
                    const size_t end = queue.size();
                    while (head < end && int(queue.size()) < size()) {
                        if ((head & 1023) == 1023) check_time();
                        for (int y : graph[queue[head++]]) if (active[y] && !seen[y]) {
                            seen[y] = 1;
                            queue.push_back(y);
                        }
                    }
                }
                if (weight.empty() && int(queue.size()) < target) return false;
                if (int(queue.size()) == size()) continue;
                for (int y : vertices) if (active[y] && !seen[y]) {
                    if (forced[y]) return false;
                    drop(y);
                    if (mass < target) return false;
                }
            }
        } while (size() < before);
        return true;
    }

    bool survives(int depth) {
        if (!hull()) return false;
        // An unresolved incompatibility needs two optional endpoints.
        if (!depth || size()-int(anchors.size()) < 2) return true;
        int before;
        do {
            before = size();
            for (int x : vertices) if (active[x] && !forced[x]) {
                const size_t mark = trail.size();
                forced[x] = 1;
                anchors.push_back(x);
                const bool possible = survives(depth-1);
                anchors.pop_back();
                forced[x] = 0;
                // Local omissions only hold under the assumption x is chosen.
                restore(mark);
                if (!possible) {
                    drop(x);
                    if (mass < target) return false;
                }
            }
            if (size() == before) return true;
        } while (hull());
        return false;
    }

public:
    // IDs in fixed and optional must be disjoint and unique.
    AnchorBound(const Rows& g, int radius, const List& fixed, const List& optional,
                long long t, const List& weights = {})
        : graph(g), k(radius), target(t), weight(weights), vertices(fixed), anchors(fixed),
          active(g.size()), forced(g.size()), seen(g.size()) {
        assert(k > 0 && t > 0);
        assert(weight.empty() || weight.size() == g.size());
        vertices.insert(vertices.end(),optional.begin(),optional.end());
        for (int x : vertices) {
            assert(!active[x] && value(x)>0);
            mass += value(x);
            active[x] = 1;
        }
        for (int x : fixed) forced[x] = 1;
    }

    // True certifies that no completion attains target. On a surviving
    // state only top-level exclusions are returned to the caller.
    bool prune(int depth, List* excluded=nullptr) {
        assert(depth >= 0);
        const int optional = size()-int(anchors.size());
        // Every unresolved level consumes two optional vertices and
        // forces at least one unit of mass to be omitted.
        depth = std::min(depth,optional/2);
        if (target <= mass) depth = int(std::min<long long>(depth,mass-target+1));
        const bool cut = !survives(depth);
        if (excluded) {
            excluded->clear();
            if (!cut) *excluded = trail;
        }
        restore(0);
        return cut;
    }
};
