#pragma once
#include "KDN.hpp"
#include <numeric>

namespace KDN {

// A search checkpoint saves an offset, not a graph. The forward batch kernel
// owns the distance histograms. The optional pair index caches only k-hop reachability.
class SearchIndex : private SparseKDN {
    struct Change { int a, b, before, after; };
    struct Removal { int x; size_t begin; bool replay; };
#ifndef LGR_NO_POWER
    std::vector<uint64_t> compatible_bits;
#endif
    std::vector<Change> trail;
    std::vector<Removal> removals;
    std::vector<size_t> marks;
    std::vector<unsigned char> reported;
    size_t budget = 0;
    size_t replays = 0;
    unsigned roots = 0;

#ifndef LGR_NO_POWER
    static size_t bit(int a, int b) {
        if (a < b) std::swap(a,b);
        return size_t(a)*(a-1)/2 + b;
    }

    void toggle(int a, int b) {
        const size_t pos = bit(a,b);
        compatible_bits[pos >> 6] ^= uint64_t(1) << (pos & 63);
    }

#endif
    void apply(const Change& c, int sign) {
        const size_t a = size_t(c.a)*(k+1), b = size_t(c.b)*(k+1);
        list_counts[a+c.before] -= sign;
        list_counts[b+c.before] -= sign;
        if (c.after <= k) {
            list_counts[a+c.after] += sign;
            list_counts[b+c.after] += sign;
        } else {
            k_degree[c.a] -= sign;
            k_degree[c.b] -= sign;
#ifndef LGR_NO_POWER
            toggle(c.a,c.b);
#endif
        }
    }

    void undo(const Removal& r) {
        const int x = r.x;
        // x still owns its outgoing adjacency at deletion. After LIFO undo
        // of later removals, BFS from x sees precisely the old ball: no
        // simple path starting at x needs an edge back into x.
        scan_ball(x);
        cached_root = -1;
        for (int p = 1; p < cached_end; ++p) {
            const int v = bfs_queue[p];
            ++list_counts[size_t(v)*(k+1) + bfs_dist[v]];
            ++k_degree[v];
            affected_source[v] = 0;
        }
        if (r.replay) {
            ++replays;
            // The induced graph is still G-x, so the same kernel generates
            // the exact forward transitions. Apply their inverses.
            propagate_pairs(x, [&](int a,int b,int d,int t) {
                apply({a,b,d,t}, -1);
            });
        } else {
            while (trail.size() > r.begin) {
                apply(trail.back(), -1);
                trail.pop_back();
            }
        }
        for (int v : compact_adj_storage[x]) {
            auto& adj = compact_adj_storage[v];
            adj.insert(std::lower_bound(adj.begin(),adj.end(),x),x);
        }
        active[x] = 1;
        ++current_active_count;
    }

public:
    using SparseKDN::bound_scratch;
    using SparseKDN::get_n;
    using SparseKDN::get_current_size;
    using SparseKDN::is_active;
    using SparseKDN::get_total_active_count;
    using SparseKDN::get_k_neighbors;
    using SparseKDN::get_active_edge_count;

    void init(int n, int radius, std::vector<std::vector<int>> graph,
              size_t max_changes = SIZE_MAX) {
        assert(size_t(n) == graph.size());
        check_time();
        // Search domains are already numbered consecutively. Own the
        // caller's rows and skip the global pruning/compaction pass.
        n_raw = n_compact = n;
        k = radius;
        mode = Mode::Batch;
        cached_root = -1;
        compact_adj_storage = std::move(graph);
        for (auto& row : compact_adj_storage) std::sort(row.begin(),row.end());
        marks.clear();
        removals.clear();
        trail.clear();
        replays = 0;
        budget = std::min(max_changes, size_t(n)*4);
#ifndef LGR_NO_POWER
        const size_t words = (size_t(n)*(n-1)/2 + 63)/64;
#endif
        // A single preflight accounts for growing arrays on this root.
        // Unchanged capacities need no per-array procfs reads.
        long long extra = 0;
#ifndef LGR_NO_POWER
        if (words > compatible_bits.capacity()) extra += words*sizeof(uint64_t);
#endif
        if (size_t(n) > active.capacity()) extra += 28LL*n;
        if (size_t(n) > reach.capacity()) extra += 25LL*n;
        if (size_t(n)*(k+1) > list_counts.capacity()) extra += 4LL*n*(k+1);
        if (extra || (roots++ & 63) == 0) check_mb_alloc(extra);
        map_raw_to_compact.resize(n);
        std::iota(map_raw_to_compact.begin(),map_raw_to_compact.end(),0);
        map_compact_to_raw = map_raw_to_compact;
        reported.assign(n,0);
#ifndef LGR_NO_POWER
        compatible_bits.assign(words,0);
        finish_init([&](int u,int first,uint64_t mask) {
            const size_t offset = bit(u,first);
            const int shift = offset & 63;
            compatible_bits[offset>>6] |= mask << shift;
            if (shift && (mask >> (64-shift)))
                compatible_bits[(offset>>6)+1] |= mask >> (64-shift);
        });
#else
        finish_init(nullptr);
#endif
    }

    const auto& adjacency() const { return compact_adj_storage; }

    // Without the pair index, consecutive queries from a share one BFS.
    bool compatible(int a, int b) const {
        assert(active[a] && active[b]);
        if (a == b) return true;
#ifndef LGR_NO_POWER
        const size_t pos = bit(a,b);
        return (compatible_bits[pos>>6] >> (pos&63)) & 1;
#else
        scan_ball(a);
        return bfs_token[b] == global_token;
#endif
    }

    int get_distance(int a, int b) const {
        if (a == b) return 0;
        if (!active[a] || !active[b] || !compatible(a,b)) return k+1;
        scan_ball(a);
        return bfs_dist[b];
    }

    std::vector<int> get_layer(int u) const {
        return active[u] ? SparseKDN::get_layer(u,k) : std::vector<int>(k+1);
    }

    bool layer_less(int a, int b) const {
        if (k_degree[a] != k_degree[b]) return k_degree[a] < k_degree[b];
        auto start = list_counts.begin() + size_t(a)*(k+1)+1;
        auto other = list_counts.begin() + size_t(b)*(k+1)+1;
        return std::lexicographical_compare(start,start+k,other,other+k);
    }

    void push_checkpoint() { marks.push_back(removals.size()); }
    void pop_checkpoint() {
        assert(!marks.empty());
        while (removals.size() > marks.back()) {
            undo(removals.back());
            removals.pop_back();
        }
        marks.pop_back();
    }

    // Broken pairs only matter to RULE3 when one endpoint is selected.
    // Keep one witness per forced vertex and one selected-pair conflict.
    template<class Selected>
    void delete_selected(int x, std::vector<std::pair<int,int>>& broken, Selected selected) {
        bool conflict = false;
        erase(x,[&](int a, int b) {
            if (conflict) return;
            if (!selected(a)) std::swap(a,b);
            if (!selected(a)) return;
            if (selected(b)) conflict = true;
            if (conflict || !reported[b]) {
                reported[b] = 1;
                broken.emplace_back(a,b);
            }
        });
        for (auto e : broken) reported[e.second] = 0;
    }

    void delete_vertex(int x, std::vector<std::pair<int,int>>* broken = nullptr) {
        erase(x,[&](int a,int b) { if (broken) broken->emplace_back(a,b); });
    }

    size_t replay_count() const { return replays; }
    size_t logged_changes() const { return trail.size(); }

    bool validate_current_sizes(int max_roots=64) const {
        for (int v=0; v<std::min(max_roots,n_raw); ++v) if (active[v]) {
            scan_ball(v);
            if (get_current_size(v)!=cached_end) return false;
            for (int w=0; w<n_raw; ++w)
                if (active[w] && compatible(v,w)!=(bfs_token[w]==global_token)) return false;
        }
        return true;
    }

private:
    template<class Broken>
    void erase(int x, Broken broken) {
        if (!active[x]) return;
        check_time();
        Removal r{x,trail.size(),false};
        remove_center(x);
        propagate_pairs(x,[&](int a,int b,int d,int t) {
            Change c{a,b,d,t};
            apply(c,1);
            if (!r.replay && !marks.empty()) {
                if (trail.size() == budget) {
                    trail.resize(r.begin);
                    r.replay = true;
                } else trail.push_back(c);
            }
            if (t>k) broken(a,b);
        });
        if (!marks.empty()) {
            removals.push_back(r);
            // A leaf often rewinds immediately. The queue is still the old
            // ball of x (permutations within a layer do not matter).
            cached_root = x;
        }
    }
};
}
