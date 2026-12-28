#pragma once

// Exact Linear-Space DROP + Greedy Backfill
// for the Maximum k-Club Problem (arbitrary k >= 2).
//
// O(m + nk) space. Input is a simple undirected graph with zero-based IDs.
//   1. Exact Linear-Space Peeling (GuardPeeler):
//      - Bit-for-bit exact lexicographic order [|B_k(v)|, |L_1(v)|, ..., |L_k(v)|, id(v)]
//      - First-Hop Branch Exclusion
//      - Symmetric 2-Bypass Invariance
//      - Standard 64-way bit-parallel BFS
//   2. Single-Pass Greedy Backfill:
//      - One pass gives a feasible lower bound. A later insertion may enable a skipped vertex.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace clean_drop {

using Word = std::uint64_t;
using Graph = std::vector<std::vector<int>>;

struct DropResult {
    std::vector<int> club;
    int bound = 0;
    long long batches = 0;
    long long refreshed = 0;
};

namespace detail {

struct NoopPoll {
    void operator()() const noexcept {}
};

// Checks whether vertex s reaches all target_size vertices in `in_c` within distance k.
inline bool ecc_at_most_k(const Graph& g, int s, int k, int target_size,
                          const std::vector<std::uint8_t>& in_c,
                          std::vector<std::uint32_t>& stamp,
                          std::uint32_t& epoch,
                          std::vector<int>& bq) {
    if (++epoch == 0u) {
        std::fill(stamp.begin(), stamp.end(), 0u);
        epoch = 1u;
    }
    int h = 0, t = 0;
    stamp[s] = epoch;
    bq[t++] = s;
    if (t == target_size) return true;
    for (int d = 0; d < k && h < t; ++d) {
        const int le = t;
        while (h < le) {
            const int x = bq[h++];
            for (int y : g[x]) {
                if (in_c[y] && stamp[y] != epoch) {
                    stamp[y] = epoch;
                    bq[t++] = y;
                    if (t == target_size) return true;
                }
            }
        }
    }
    return false;
}

}  // namespace detail

// Exact O(m + nk) Dynamic Peeler using First-Hop Branch Exclusion & 2-Bypass Invariance.
class GuardPeeler {
    Graph g_;
    int n_ = 0;
    int k_ = 0;
    int alive_ = 0;

    std::vector<int> key_;  // flat n * (k + 1): [|B_k(v)|, |L_1(v)|, ..., |L_k(v)|]
    std::vector<int> lb_;   // guaranteed lower bound on |B_k(v)|
    std::vector<std::uint8_t> dirty_;
    std::vector<std::uint8_t> live_;

    std::vector<int> heap_;
    std::vector<int> pos_;

    std::vector<int> q_;
    std::vector<int> dist_;
    std::vector<int> port_;
    std::vector<int> ends_;
    std::vector<int> per_port_;
    std::vector<std::uint8_t> bypass_;
    std::vector<std::uint32_t> stamp_;
    std::uint32_t epoch_ = 0u;

    std::vector<int> rem_;
    std::vector<int> rev_;
    std::vector<Word> seen_;
    std::vector<Word> next_;

    int* row(int v) {
        return key_.data() + static_cast<std::size_t>(v) * static_cast<std::size_t>(k_ + 1);
    }

    bool less(int a, int b) {
        if (lb_[a] != lb_[b]) return lb_[a] < lb_[b];
        if (dirty_[a] != dirty_[b]) return dirty_[a] > dirty_[b];
        if (!dirty_[a]) {
            const int* x = row(a);
            const int* y = row(b);
            for (int i = 1; i <= k_; ++i) {
                if (x[i] != y[i]) return x[i] < y[i];
            }
        }
        return a < b;
    }

    void up(int i) {
        const int v = heap_[i];
        while (i > 0) {
            const int j = (i - 1) >> 1;
            const int p = heap_[j];
            if (!less(v, p)) break;
            pos_[p] = i;
            heap_[i] = p;
            i = j;
        }
        heap_[i] = v;
        pos_[v] = i;
    }

    void down(int i) {
        const int v = heap_[i];
        const int sz = static_cast<int>(heap_.size());
        while (i < (sz >> 1)) {
            int j = (i << 1) + 1;
            if (j + 1 < sz && less(heap_[j + 1], heap_[j])) ++j;
            if (!less(heap_[j], v)) break;
            pos_[heap_[j]] = i;
            heap_[i] = heap_[j];
            i = j;
        }
        heap_[i] = v;
        pos_[v] = i;
    }

    void push(int v) {
        heap_.push_back(v);
        up(static_cast<int>(heap_.size()) - 1);
    }

    int pop() {
        const int x = heap_[0];
        pos_[x] = -1;
        heap_[0] = heap_.back();
        heap_.pop_back();
        if (!heap_.empty()) down(0);
        return x;
    }

    void erase(int u) {
        for (int v : g_[u]) {
            auto& a = g_[v];
            auto it = std::find(a.begin(), a.end(), u);
            *it = a.back();
            a.pop_back();
        }
        g_[u].clear();
        live_[u] = 0u;
        const int last = rem_.back();
        rem_[rev_[u]] = last;
        rev_[last] = rev_[u];
        rem_.pop_back();
        --alive_;
    }

    void bfs_layers(int u, int radius) {
        q_.clear();
        q_.push_back(u);
        dist_[u] = 0;
        ends_[0] = 1;
        int p = 0;
        for (int d = 1; d <= radius; ++d) {
            for (; p < ends_[d - 1]; ++p) {
                const int x = q_[p];
                for (int y : g_[x]) {
                    if (!dist_[y] && y != u) {
                        dist_[y] = d;
                        port_[y] = (d == 1 ? y : port_[x]);
                        q_.push_back(y);
                    }
                }
            }
            ends_[d] = static_cast<int>(q_.size());
        }
    }

    void clear_dist() {
        for (int v : q_) dist_[v] = 0;
    }

    void eval_single(int v) {
        bfs_layers(v, k_);
        int* a = row(v);
        a[0] = static_cast<int>(q_.size());
        for (int d = 1; d <= k_; ++d) a[d] = ends_[d] - ends_[d - 1];
        clear_dist();
    }

    // Standard 64-way bit-parallel BFS for exact distance layer counts.
    void eval_parallel(const int* roots, int count) {
        for (int i = 0; i < count; ++i) {
            const int x = roots[i];
            const Word bit = Word(1) << i;
            seen_[x] |= bit;
            for (int y : g_[x]) seen_[y] |= bit;
            row(x)[1] = static_cast<int>(g_[x].size());
            row(x)[0] = row(x)[1] + 1;
        }

        for (int d = 2; d <= k_; ++d) {
            if (d == 2) {
                for (int x : rem_) next_[x] = seen_[x];
                for (int i = 0; i < count; ++i) {
                    const int x = roots[i];
                    const Word bit = Word(1) << i;
                    for (int y : g_[x]) {
                        for (int z : g_[y]) next_[z] |= bit;
                    }
                }
            } else {
                for (int x : rem_) {
                    Word f = seen_[x];
                    for (int y : g_[x]) f |= seen_[y];
                    next_[x] = f;
                }
            }

            int cnt[64] = {0};
            for (int x : rem_) {
                Word bits = next_[x] & ~seen_[x];
                while (bits) {
                    ++cnt[__builtin_ctzll(bits)];
                    bits &= bits - 1ULL;
                }
            }
            for (int i = 0; i < count; ++i) {
                const int x = roots[i];
                row(x)[d] = cnt[i];
                row(x)[0] += cnt[i];
            }
            if (d < k_) next_.swap(seen_);
        }
        for (int x : rem_) seen_[x] = next_[x] = 0ULL;
    }

    void evaluate(const int* roots, int count) {
        if (count == 1 || k_ <= 3) {
            for (int i = 0; i < count; ++i) eval_single(roots[i]);
        } else {
            eval_parallel(roots, count);
        }
        for (int i = 0; i < count; ++i) {
            const int v = roots[i];
            lb_[v] = row(v)[0];
            dirty_[v] = 0u;
        }
    }

    // Symmetric 2-hop timestamp intersection for 2-Bypass Invariance.
    void bypass_ports(int u) {
        const auto& nbrs = g_[u];
        const int deg_u = static_cast<int>(nbrs.size());
        for (int a : nbrs) bypass_[a] = 1u;
        if (deg_u <= 1) return;

        for (int i = 0; i < deg_u; ++i) {
            const int a = nbrs[i];
            if (++epoch_ == 0u) {
                std::fill(stamp_.begin(), stamp_.end(), 0u);
                epoch_ = 1u;
            }
            for (int x : g_[a]) {
                if (x != u) stamp_[x] = epoch_;
            }
            for (int j = i + 1; j < deg_u; ++j) {
                const int b = nbrs[j];
                if (stamp_[b] == epoch_) continue;
                bool has_c = false;
                for (int x : g_[b]) {
                    if (stamp_[x] == epoch_) {
                        has_c = true;
                        break;
                    }
                }
                if (!has_c) {
                    bypass_[a] = 0u;
                    bypass_[b] = 0u;
                }
            }
        }
    }

    void remove_vertex(int u) {
        bfs_layers(u, k_);
        bypass_ports(u);

        // First-hop branch prefix counts C_a(r).
        for (int a : g_[u]) {
            std::fill_n(&per_port_[static_cast<std::size_t>(a) * k_], k_, 0);
        }
        for (int j = 1; j < ends_[k_ - 1]; ++j) {
            const int y = q_[j];
            ++per_port_[static_cast<std::size_t>(port_[y]) * k_ + dist_[y]];
        }
        for (int a : g_[u]) {
            int* h = &per_port_[static_cast<std::size_t>(a) * k_];
            for (int i = 2; i < k_; ++i) h[i] += h[i - 1];
        }

        for (int i = 1; i < static_cast<int>(q_.size()); ++i) {
            const int v = q_[i];
            const int d = dist_[v];
            if (d == k_ || bypass_[port_[v]]) {
                if (!dirty_[v]) {
                    --row(v)[0];
                    --row(v)[d];
                }
                --lb_[v];
            } else {
                dirty_[v] = 1u;
                const int loss = ends_[k_ - d] - 1;
                const int same = per_port_[static_cast<std::size_t>(port_[v]) * k_ + (k_ - d)];
                lb_[v] -= 1 + (loss - same);
            }
            if (lb_[v] < 1) lb_[v] = 1;
            up(pos_[v]);
        }

        clear_dist();
        erase(u);
    }

public:
    long long batches = 0;
    long long refreshed = 0;

    template <class Poll = detail::NoopPoll>
    void run(Graph input, int k_val,
             std::vector<int>& out_core,
             std::vector<int>& out_removed,
             Poll poll = {}) {
        if (k_val < 2) throw std::invalid_argument("GuardPeeler requires k >= 2");
        g_ = std::move(input);
        n_ = static_cast<int>(g_.size());
        // Distances beyond n-1 add only trailing zeros to the key.
        k_ = std::min(k_val, std::max(2, n_ - 1));
        alive_ = n_;
        batches = 0;
        refreshed = 0;

        key_.assign(static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_ + 1), 0);
        lb_.assign(n_, 0);
        dirty_.assign(n_, 0u);
        live_.assign(n_, 1u);
        heap_.clear();
        heap_.reserve(n_);
        pos_.assign(n_, -1);
        q_.reserve(n_);
        dist_.assign(n_, 0);
        port_.assign(n_, 0);
        ends_.assign(static_cast<std::size_t>(k_) + 1u, 0);
        per_port_.assign(static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_), 0);
        bypass_.assign(n_, 0u);
        stamp_.assign(n_, 0u);
        epoch_ = 0u;
        rem_.resize(n_);
        std::iota(rem_.begin(), rem_.end(), 0);
        rev_ = rem_;
        seen_.assign(n_, 0ULL);
        next_.assign(n_, 0ULL);

        std::vector<int> ids(n_);
        std::iota(ids.begin(), ids.end(), 0);
        for (int i = 0; i < n_; i += 64) {
            poll();
            evaluate(ids.data() + i, std::min(64, n_ - i));
        }
        for (int v = 0; v < n_; ++v) push(v);

        out_removed.clear();
        out_removed.reserve(n_);

        while (alive_ > 0) {
            poll();
            while (dirty_[heap_[0]]) {
                poll();
                int roots[64];
                int c = 0;
                while (c < 64 && !heap_.empty() && dirty_[heap_[0]]) roots[c++] = pop();
                ++batches;
                refreshed += c;
                evaluate(roots, c);
                for (int i = 0; i < c; ++i) push(roots[i]);
            }
            const int u = pop();
            if (row(u)[0] == alive_) break;
            out_removed.push_back(u);
            remove_vertex(u);
        }

        out_core.clear();
        out_core.reserve(alive_);
        for (int v = 0; v < n_; ++v) {
            if (live_[v]) out_core.push_back(v);
        }
    }
};

// Single-pass greedy backfill in vertex-ID order.
template <class Poll = detail::NoopPoll>
inline void greedy_backfill(const Graph& g, int k, std::vector<int>& club, Poll poll = {}) {
    const int n = static_cast<int>(g.size());
    std::vector<std::uint8_t> in_c(n, 0u);
    std::vector<int> conn(n, 0);
    for (int c : club) {
        in_c[c] = 1u;
        for (int y : g[c]) ++conn[y];
    }

    std::vector<std::uint32_t> stamp(n, 0u);
    std::uint32_t epoch = 0u;
    std::vector<int> bq(n);

    for (int v = 0; v < n; ++v) {
        if ((v & 63) == 0) poll();
        if (!in_c[v] && conn[v] > 0) {
            if (detail::ecc_at_most_k(g, v, k, static_cast<int>(club.size()) + 1,
                                      in_c, stamp, epoch, bq)) {
                in_c[v] = 1u;
                club.push_back(v);
                for (int y : g[v]) ++conn[y];
            }
        }
    }
}

// When no component beats current_lb, club stays empty. Keep the incumbent witness.
template <class Poll = detail::NoopPoll>
inline DropResult solve_drop(const Graph& adj, int k,
                             const std::vector<std::uint8_t>& alive,
                             int current_lb = 0,
                             std::vector<int>* out_rank = nullptr,
                             Poll poll = {}) {
    if (k < 2) throw std::invalid_argument("solve_drop requires k >= 2");
    if (alive.size() != adj.size()) throw std::invalid_argument("alive size mismatch");
    const int n = static_cast<int>(adj.size());
    DropResult res;
    res.bound = std::max(0, current_lb);
    if (out_rank) out_rank->assign(n, n);
    if (n == 0) return res;

    // Decompose G[alive] into connected components larger than res.bound (largest first).
    std::vector<std::uint8_t> vis(n, 0u);
    std::vector<int> q;
    q.reserve(n);
    std::vector<std::vector<int>> comps;

    for (int s = 0; s < n; ++s) {
        if (!alive[s] || vis[s]) continue;
        q.clear();
        vis[s] = 1u;
        q.push_back(s);
        for (std::size_t h = 0; h < q.size(); ++h) {
            for (int y : adj[q[h]]) {
                if (alive[y] && !vis[y]) {
                    vis[y] = 1u;
                    q.push_back(y);
                }
            }
        }
        if (static_cast<int>(q.size()) > res.bound) {
            std::sort(q.begin(), q.end());
            comps.push_back(q);
        }
    }
    std::sort(comps.begin(), comps.end(),
              [](const auto& a, const auto& b) { return a.size() > b.size(); });

    std::vector<int> local_id(n, -1);
    GuardPeeler peeler;
    int next_rank = 0;

    for (const auto& comp : comps) {
        poll();
        const int nc = static_cast<int>(comp.size());
        if (nc <= res.bound) break;
        if (k >= nc - 1) {
            res.bound = nc;
            res.club = comp;
            continue;
        }

        for (int i = 0; i < nc; ++i) local_id[comp[i]] = i;
        Graph sub(nc);
        for (int i = 0; i < nc; ++i) {
            for (int y : adj[comp[i]]) {
                if (local_id[y] >= 0) sub[i].push_back(local_id[y]);
            }
        }
        for (int orig : comp) local_id[orig] = -1;

        std::vector<int> core, removed;
        peeler.run(sub, k, core, removed, poll);
        res.batches += peeler.batches;
        res.refreshed += peeler.refreshed;
        if (out_rank) {
            for (int u : removed) (*out_rank)[comp[u]] = next_rank++;
        }

        greedy_backfill(sub, k, core, poll);

        if (static_cast<int>(core.size()) > res.bound) {
            res.bound = static_cast<int>(core.size());
            res.club.resize(core.size());
            for (std::size_t i = 0; i < core.size(); ++i) res.club[i] = comp[core[i]];
        }
    }

    return res;
}

inline DropResult solve_drop(const Graph& adj, int k, int current_lb = 0) {
    std::vector<std::uint8_t> alive(adj.size(), 1u);
    return solve_drop(adj, k, alive, current_lb);
}

}  // namespace clean_drop
