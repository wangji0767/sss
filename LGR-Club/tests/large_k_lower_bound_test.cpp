#include "../src/LargeKLowerBound.hpp"
#include <cassert>
#include <iostream>
#include <random>
#include <queue>

using Adj = std::vector<std::vector<int>>;
void edge(Adj& a, int u, int v) { a[u].push_back(v); a[v].push_back(u); }

bool feasible(const Adj& a, const std::vector<int>& s, int k) {
    std::vector<bool> member(a.size(), false);
    for (int v : s) { if (member[v]) return false; member[v] = true; }
    for (int source : s) {
        std::vector<int> d(a.size(), -1);
        std::queue<int> q;
        q.push(source); d[source] = 0;
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (int v : a[u]) if (member[v] && d[v] == -1) {
                d[v] = d[u] + 1; q.push(v);
            }
        }
        for (int v : s) if (d[v] == -1 || d[v] > k) return false;
    }
    return true;
}

int ball_bound(const Adj& a, int radius) {
    int best = 0;
    for (int root = 0; root < (int)a.size(); ++root) {
        std::vector<int> d(a.size(), -1), q{root}; d[root] = 0;
        for (size_t i = 0; i < q.size(); ++i) {
            int u = q[i];
            if (d[u] == radius) continue;
            for (int v : a[u]) if (d[v] < 0) { d[v] = d[u] + 1; q.push_back(v); }
        }
        best = std::max(best, (int)q.size());
    }
    return best;
}

int main() {
    // Double-centered depth-2 tree: all 14 vertices form a 5-club.
    Adj tree(14); edge(tree, 0, 1);
    int next = 2;
    for (int root : {0, 1}) for (int j = 0; j < 3; ++j) {
        edge(tree, root, next); edge(tree, next, next + 1); next += 2;
    }
    auto five = large_k_lb::improve(tree, 5, 0, 1);
    assert(five.bound == 14 && feasible(tree, five.witness, 5));
    assert(five.bound > ball_bound(tree, 2));
    std::cout << "k=5: ball=" << ball_bound(tree, 2) << " new=" << five.bound << '\n';

    // C5 with one length-2 arm at every cycle vertex is a 6-club,
    // although no radius-3 ball contains it.
    Adj ring(15);
    for (int i = 0; i < 5; ++i) {
        edge(ring, i, (i + 1) % 5);
        edge(ring, i, 5 + 2 * i); edge(ring, 5 + 2 * i, 6 + 2 * i);
    }
    auto six = large_k_lb::improve(ring, 6, 0, 1);
    assert(six.bound == 15 && feasible(ring, six.witness, 6));
    assert(six.bound > ball_bound(ring, 3));
    std::cout << "k=6: ball=" << ball_bound(ring, 3) << " new=" << six.bound << '\n';

    // Exhaustive induced-subgraph oracle, including disconnected graphs.
    std::mt19937 rng(20261029);
    for (int trial = 0; trial < 120; ++trial) {
        Adj a(9);
        const int probability = 5 + trial % 9 * 10;
        for (int u = 0; u < 9; ++u) for (int v = u + 1; v < 9; ++v)
            if ((int)(rng() % 100) < probability) edge(a, u, v);
        for (int k : {5, 6}) {
            int optimum = 0;
            for (int mask = 1; mask < (1 << 9); ++mask) {
                if (__builtin_popcount((unsigned)mask) <= optimum) continue;
                std::vector<int> s;
                for (int v = 0; v < 9; ++v) if (mask & (1 << v)) s.push_back(v);
                if (feasible(a, s, k)) optimum = s.size();
            }
            auto r = large_k_lb::improve(a, k, 0, 0.1);
            assert(r.bound == (int)r.witness.size());
            assert(feasible(a, r.witness, k) && r.bound <= optimum);
            auto tiny = large_k_lb::improve(a, k, 0, 1e-12);
            assert(tiny.bound == 0 && tiny.budget_exhausted);
            auto unchanged = large_k_lb::improve(a, k, optimum, 0.01);
            assert(unchanged.bound == optimum);
        }
    }
    assert(large_k_lb::improve(tree, 4, 3, 1).bound == 3);
    assert(large_k_lb::improve(tree, 5, 3, 0).bound == 3);
    std::cout << "240 exhaustive-oracle cases and budget/disabled checks passed\n";
}
