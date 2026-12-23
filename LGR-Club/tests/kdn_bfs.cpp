#include "../src/KDN.hpp"
#include "../src/Graph.hpp"
#include <random>
#include <iostream>
#include <numeric>
void check_time() {}
void check_mb() {}
void check_mb_alloc(long long) {}

int main(int argc, char** argv) {
    if (argc != 1 && argc != 3 && argc != 4) {
        std::cerr << "usage: test_bfs [graph k | n k permille]\n";
        return 2;
    }
    std::mt19937 rng(42);
    KDN::KDN index;
    for (int trial = 0; trial < (argc > 1 ? 1 : 134); ++trial) {
        int n = argc == 3 ? 0 : argc == 4 ? std::atoi(argv[1]) : 3 + rng() % 32;
        int k = argc > 1 ? std::atoi(argv[2]) : 1 + trial % 6;
        if (n < 0 || k < 1) return 2;
        std::vector<std::vector<int>> g(n);
        if (argc == 3) {
            g = Graph(argv[1]).adj;
            n = int(g.size());
        } else {
            int threshold = argc == 4 ? std::atoi(argv[3]) : rng() % 650;
            for (int u = 0; u < n; ++u)
                for (int v = 0; v < u; ++v)
                    if (int(rng() % 1000) < threshold) {
                        g[u].push_back(v);
                        g[v].push_back(u);
                    }
        }
        // Delete the center first. Exercise widths 63/64/65/129, both
        // at distance 1 and across two large disjoint distance-2 arms.
        if (argc == 1 && trial >= 120) {
            const int widths[] = {63, 64, 65, 129};
            int width = widths[trial % 4];
            bool arms = trial >= 128;
            k = arms ? 4 + trial % 3 : 2 + trial % 4;
            n = width + (arms ? 3 : 1);
            g.assign(n, {});
            auto link = [&](int a, int b) {
                g[a].push_back(b);
                g[b].push_back(a);
            };
            for (int v = 1; v < n; ++v)
                link(v, arms && v > 2 ? 1 + (v % 2) : 0);
            if (trial % 3 == 0)
                for (int v = 4; v < n; ++v) link(v, v-1);
        }
        index.init(n, k, g, false);
        std::vector<int> order(n), alive(n, 1);
        std::iota(order.begin(), order.end(), 0);
        if (trial < 120) std::shuffle(order.begin(), order.end(), rng);
        long long checksum = 0;
        for (int u : order) {
            if (argc == 1) {
                long long edges = 0;
                for (int a : order) if (alive[a])
                    for (int b : g[a]) edges += alive[b];
                assert(index.get_active_edge_count() == edges/2);
                for (int r : order) {
                    assert(index.is_active(r) == bool(alive[r]));
                    if (!alive[r]) continue;
                    std::vector<int> d(n, INT_MAX), q{r}, counts(k+1);
                    d[r] = 0;
                    for (size_t i = 0; i < q.size(); ++i) {
                        int x = q[i];
                        if (d[x] == k) break;
                        for (int v : g[x]) if (alive[v] && d[v] == INT_MAX) {
                            d[v] = d[x]+1;
                            ++counts[d[v]];
                            q.push_back(v);
                        }
                    }
                    counts[0] = q.size()-1;
                    assert(index.get_layer(r,k) == counts);
                    assert(index.get_current_size(r) == int(q.size()));
                    assert(index.get_k_degree(r) == counts[0]);
                    for (int j = 1; j <= k; ++j)
                        assert(index.get_current_size_layer(r, j) == counts[j]);
                    for (int v : order) assert(index.get_distance(r,v) == d[v]);
                    q.erase(q.begin());
                    auto got = index.get_k_neighbors(r,k);
                    std::sort(got.begin(), got.end());
                    std::sort(q.begin(), q.end());
                    assert(got == q);
                }
            }
            auto affected = index.get_k_neighbors(u,k);
            checksum += affected.size();
            if (argc == 1 && u % 2) index.get_k_neighbors(order.back(), k);
            index.delete_vertex(u);
            if (argc == 1) index.delete_vertex(u);
            alive[u] = 0;
            for (int v : affected) checksum += index.get_current_size(v);
        }
        assert(index.get_total_active_count() == 0);
        if (argc > 1) std::cout << checksum << '\n';
    }
}
