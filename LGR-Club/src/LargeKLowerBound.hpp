#pragma once

#include <algorithm>
#include <chrono>
#include <functional>
#include <numeric>
#include <vector>

namespace large_k_lb {

struct Result {
    int bound = 0;
    std::vector<int> witness;
    int seeds = 0;
    int inserted = 0;
    double seconds = 0;
    bool budget_exhausted = false;
};

// If G[C] has diameter d, its radius-r expansion has induced diameter
// at most 2r+d: all expansion paths and the connecting paths in C remain
// in the candidate. Edges with r=2 certify k=5; 3/4/5-cycles with r=2
// certify k=6. Single-center radius-3 balls complement the latter seeds.
// Only complete, certified candidates can update the incumbent.
inline Result improve(const std::vector<std::vector<int>>& adj, int k,
                      int incumbent, double budget_seconds,
                      const std::function<void()>& resource_check = [] {}) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    Result result;
    result.bound = incumbent;
    if ((k != 5 && k != 6) || adj.empty() || budget_seconds <= 0) return result;
    struct BudgetExpired {};
    auto elapsed = [&] {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    auto check = [&] {
        resource_check();
        if (elapsed() >= budget_seconds) throw BudgetExpired{};
    };
    const int n = static_cast<int>(adj.size());
    std::vector<int> dist(n, -1), queue(n), order(n);
    std::vector<unsigned char> member(n, 0);
    auto expand = [&](const std::vector<int>& core, int radius) {
        check();
        std::fill(dist.begin(), dist.end(), -1);
        int head = 0, tail = 0;
        for (int v : core) {
            dist[v] = 0;
            queue[tail++] = v;
        }
        unsigned operations = 0;
        while (head < tail) {
            const int u = queue[head++];
            if (dist[u] == radius) continue;
            for (int v : adj[u]) {
                if ((++operations & 1023) == 0) check();
                if (dist[v] != -1) continue;
                dist[v] = dist[u] + 1;
                queue[tail++] = v;
            }
        }
        ++result.seeds;
        if (tail > result.bound || (tail == result.bound && result.witness.empty())) {
            result.witness.assign(queue.begin(), queue.begin() + tail);
            result.bound = tail;
        }
    };

    try {
        check();
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return adj[a].size() != adj[b].size()
                ? adj[a].size() > adj[b].size() : a < b;
        });
        // Combine high-degree roots and roots spread across the degree order.
        std::vector<int> roots;
        for (int i = 0; i < std::min(16, n); ++i) roots.push_back(order[i]);
        for (int i = 0; i < std::min(32, n); ++i) roots.push_back(order[i * n / std::min(32, n)]);
        std::vector<unsigned char> used(n, 0);
        int cycle_seeds = 0, edge_seeds = 0;
        for (int root : roots) {
            if (used[root]) continue;
            used[root] = 1;
            if (result.bound == n || elapsed() >= budget_seconds * 0.75) break;
            expand({root}, k / 2);
            if (result.bound == n) break;
            if (k == 5) {
                // A bounded, evenly spaced sample prevents a hub from using
                // the whole budget on its first few edges.
                const int degree = static_cast<int>(adj[root].size());
                const int count = std::min(8, degree);
                for (int j = 0; j < count && edge_seeds < 256; ++j) {
                    expand({root, adj[root][j * degree / count]}, 2);
                    ++edge_seeds;
                }
            } else {
                // Enumerate only simple short cycles. The per-root traversal
                // cap bounds unsuccessful cycle discovery on trees/sparse graphs.
                std::vector<int> path{root};
                int traversed = 0;
                const int root_cycle_limit = cycle_seeds + 8;
                std::function<void(int)> visit = [&](int u) {
                    for (int v : adj[u]) {
                        if (++traversed > 4096 || cycle_seeds >= 128 ||
                            cycle_seeds >= root_cycle_limit || result.bound == n) return;
                        if ((traversed & 127) == 0) check();
                        if (v == root) {
                            if (path.size() >= 3 && path[1] < path.back()) {
                                expand(path, 2);
                                ++cycle_seeds;
                            }
                        } else if (path.size() < 5 &&
                                   std::find(path.begin(), path.end(), v) == path.end()) {
                            path.push_back(v);
                            visit(v);
                            path.pop_back();
                        }
                        if (traversed >= 4096 || cycle_seeds >= 128 ||
                            cycle_seeds >= root_cycle_limit || result.bound == n) return;
                    }
                };
                if (cycle_seeds < 128) visit(root);
            }
        }

        if (!result.witness.empty() && result.bound < n) {
            for (int v : result.witness) member[v] = 1;
            // Inserting v preserves all old paths. It suffices to verify that
            // v reaches every old member within k in G[S union {v}].
            for (int v : order) {
                if (member[v]) continue;
                check();
                std::fill(dist.begin(), dist.end(), -1);
                int head = 0, tail = 1, reached = 0;
                queue[0] = v;
                dist[v] = 0;
                unsigned operations = 0;
                while (head < tail && reached < result.bound) {
                    const int u = queue[head++];
                    if (dist[u] == k) continue;
                    for (int w : adj[u]) {
                        if ((++operations & 1023) == 0) check();
                        if (!member[w] || dist[w] != -1) continue;
                        dist[w] = dist[u] + 1;
                        queue[tail++] = w;
                        ++reached;
                    }
                }
                if (reached == result.bound) {
                    member[v] = 1;
                    result.witness.push_back(v);
                    ++result.bound;
                    ++result.inserted;
                }
            }
        }
    } catch (const BudgetExpired&) {
        result.budget_exhausted = true;
    }
    result.seconds = elapsed();
    return result;
}

} // namespace large_k_lb
