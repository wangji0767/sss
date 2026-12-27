#pragma once

// Exact-Peeling Drop-Bound DROP + Low-Eccentricity Shortcut-Revival Backfill
// for the Maximum k-Club Problem (arbitrary k >= 2).
//
// Core Algorithmic Innovations (zero O(n^2) KDN tables; O(k*n' + m') space):
//   1. Boundary-Layer Exactness Theorem (Theorem 1):
//      When deleting u, for every surviving vertex w at distance d = k from u,
//      u cannot lie on any path of length <= k from w to any z != u. Thus
//      |N_k[w]| and |L_k(w)| decrease by exactly 1 with ZERO BFS recomputation,
//      and w remains strictly clean (exact).
//   2. Drop-Bound Lower-Bound Invariant (Theorem 2):
//      For every inner vertex w at distance 1 <= d <= k - 1 from u, every vertex
//      z lost from N_k[w] must lie in N_{k-d}[u] (excluding w itself when
//      2d <= k). Hence lb_size[w] <- max(1, lb_size[w] - max_drop) is a
//      mathematically sound lower bound on |N_k[w]|, enabling a lazy-exact
//      indexed min-heap keyed by (lb_size, dirty_first, L_1..L_k) that reproduces
//      the 100% bit-for-bit exact dynamic KDN-DROP peeling sequence with zero
//      O(n^2) distance storage and zero full-graph verification passes.
//   3. Low-Eccentricity-First + Non-Hereditary Shortcut Revival Backfill:
//      Re-inserts peeled vertices in descending initial k-ball size order:
//      first absorbs slack-preserving vertices (ecc(v -> C) <= k - 1) that
//      create shortcuts without tightening diameter to k, then runs revival
//      passes exploiting non-heredity until a fixed point (with O(1) conn[v]==0
//      filtering).
//
// Preconditions: adj is a simple undirected graph; k >= 2.

#include <algorithm>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace distance_aware_drop {

struct Result {
    std::vector<int> club;            // Original vertex IDs of best k-club found
    int bound = 0;                    // best known bound (>= current_lb)
    std::uint64_t bfs_calls = 0;      // Total BFS invocations
    std::uint64_t components_run = 0; // Connected components processed
    bool timed_out = false;           // true if stop flag aborted the search
};

namespace detail {

constexpr std::uint32_t kDeadStamp = std::numeric_limits<std::uint32_t>::max();

// Set by a process-level signal handler to request a safe partial return.
inline volatile std::sig_atomic_t stop_flag = 0;

inline bool stop_requested() {
    return stop_flag != 0;
}

struct LexMinHeap {
    std::vector<int> heap;
    std::vector<int> pos;
    const std::vector<int>* lb_size = nullptr;
    const std::vector<std::uint8_t>* dirty = nullptr;
    const std::vector<int>* layer = nullptr;
    int k = 0;

    void init(int n, int eff_k, const std::vector<int>& lbs,
              const std::vector<std::uint8_t>& drt,
              const std::vector<int>& lay) {
        lb_size = &lbs;
        dirty = &drt;
        layer = &lay;
        k = eff_k;
        heap.resize(static_cast<std::size_t>(n));
        pos.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            heap[static_cast<std::size_t>(i)] = i;
            pos[static_cast<std::size_t>(i)] = i;
        }
        rebuild();
    }

    bool less(int a, int b) const {
        const std::size_t ai = static_cast<std::size_t>(a);
        const std::size_t bi = static_cast<std::size_t>(b);
        if ((*lb_size)[ai] != (*lb_size)[bi]) {
            return (*lb_size)[ai] < (*lb_size)[bi];
        }
        // On equal lb_size, pop dirty vertices first so a clean top is guaranteed
        // to be the true exact global lexicographical minimum.
        if ((*dirty)[ai] != (*dirty)[bi]) {
            return (*dirty)[ai] > (*dirty)[bi];
        }
        const int* la = &(*layer)[ai * static_cast<std::size_t>(k)];
        const int* lb = &(*layer)[bi * static_cast<std::size_t>(k)];
        for (int d = 0; d < k; ++d) {
            if (la[d] != lb[d]) return la[d] < lb[d];
        }
        return a < b;
    }

    void swap_nodes(int i, int j) {
        const int u = heap[static_cast<std::size_t>(i)];
        const int v = heap[static_cast<std::size_t>(j)];
        heap[static_cast<std::size_t>(i)] = v;
        heap[static_cast<std::size_t>(j)] = u;
        pos[static_cast<std::size_t>(v)] = i;
        pos[static_cast<std::size_t>(u)] = j;
    }

    void sift_up(int i) {
        while (i > 0) {
            const int p = (i - 1) >> 1;
            if (!less(heap[static_cast<std::size_t>(i)],
                      heap[static_cast<std::size_t>(p)])) {
                break;
            }
            swap_nodes(i, p);
            i = p;
        }
    }

    void sift_down(int i) {
        const int sz = static_cast<int>(heap.size());
        while (true) {
            int best = i;
            const int l = (i << 1) + 1;
            const int r = l + 1;
            if (l < sz && less(heap[static_cast<std::size_t>(l)],
                               heap[static_cast<std::size_t>(best)])) {
                best = l;
            }
            if (r < sz && less(heap[static_cast<std::size_t>(r)],
                               heap[static_cast<std::size_t>(best)])) {
                best = r;
            }
            if (best == i) break;
            swap_nodes(i, best);
            i = best;
        }
    }

    void rebuild() {
        const int sz = static_cast<int>(heap.size());
        for (int i = (sz >> 1) - 1; i >= 0; --i) {
            sift_down(i);
        }
    }

    int top() const { return heap[0]; }

    int pop() {
        const int root = heap[0];
        const int last = heap.back();
        heap.pop_back();
        pos[static_cast<std::size_t>(root)] = -1;
        if (!heap.empty()) {
            heap[0] = last;
            pos[static_cast<std::size_t>(last)] = 0;
            sift_down(0);
        }
        return root;
    }

    void update(int v) {
        const int i = pos[static_cast<std::size_t>(v)];
        if (i < 0) return;
        sift_up(i);
        sift_down(pos[static_cast<std::size_t>(v)]);
    }
};

struct CSRGraph {
    int n = 0;
    std::vector<int> offsets;
    std::vector<int> edges;
    std::vector<int> deg;
};

// Runs Lazy-Exact Drop-Bound Peeling + Low-Eccentricity Shortcut-Revival Backfill
// on a single connected component represented in compact CSR format.
inline std::vector<int> run_on_component(const CSRGraph& g, int k,
                                         std::uint64_t& bfs_calls,
                                         bool& timed_out) {
    timed_out = false;
    const int nc = g.n;
    if (nc <= 1 || k >= nc - 1) {
        std::vector<int> c(static_cast<std::size_t>(nc));
        std::iota(c.begin(), c.end(), 0);
        return c;
    }

    const int eff_k = k;  // eff_k < nc - 1 here.
    std::vector<std::uint32_t> stamp(static_cast<std::size_t>(nc), 0u);
    std::vector<int> bfs_queue(static_cast<std::size_t>(nc));
    std::vector<int> level_bounds(static_cast<std::size_t>(eff_k) + 2u, 0);
    std::uint32_t epoch = 0u;

    auto next_epoch = [&]() -> std::uint32_t {
        ++epoch;
        if (epoch == kDeadStamp) {
            for (std::uint32_t& s : stamp) {
                if (s != kDeadStamp) s = 0u;
            }
            epoch = 1u;
        }
        return epoch;
    };

    std::vector<int> lb_size(static_cast<std::size_t>(nc), 0);
    std::vector<int> init_k_size(static_cast<std::size_t>(nc), 0);
    std::vector<std::uint8_t> dirty(static_cast<std::size_t>(nc), 0u);
    std::vector<int> layer(
        static_cast<std::size_t>(nc) * static_cast<std::size_t>(eff_k), 0);

    int active_cnt = nc;
    int last_bfs_src = -1;
    int last_bfs_max_d = 0;

    // Exact depth-k BFS on currently active vertices (stamp != kDeadStamp).
    // Stops immediately once all `active_cnt` vertices are reached.
    auto compute_exact = [&](int src) -> int {
        if (stop_requested()) {
            timed_out = true;
            return 0;
        }
        ++bfs_calls;
        const std::uint32_t mark = next_epoch();
        unsigned check_counter = 0;
        int head = 0;
        int tail = 0;
        const std::size_t si = static_cast<std::size_t>(src);
        stamp[si] = mark;
        bfs_queue[tail++] = src;
        level_bounds[0] = 0;
        level_bounds[1] = 1;

        int* lv = &layer[si * static_cast<std::size_t>(eff_k)];
        for (int d = 0; d < eff_k; ++d) lv[d] = 0;

        int max_d = 0;
        for (int depth = 0; depth < eff_k && head < tail; ++depth) {
            if (stop_requested()) {
                timed_out = true;
                return 0;
            }
            const int next_d = depth + 1;
            const int level_end = tail;
            const int prev_tail = tail;

            while (head < level_end) {
                const int x = bfs_queue[static_cast<std::size_t>(head++)];
                const int e_beg = g.offsets[static_cast<std::size_t>(x)];
                const int e_end = g.offsets[static_cast<std::size_t>(x) + 1u];
                for (int e = e_beg; e < e_end; ++e) {
                    if (((++check_counter) & 1023u) == 0u && stop_requested()) {
                        timed_out = true;
                        return 0;
                    }
                    const int y = g.edges[static_cast<std::size_t>(e)];
                    const std::size_t yi = static_cast<std::size_t>(y);
                    if (stamp[yi] < mark) {
                        stamp[yi] = mark;
                        bfs_queue[static_cast<std::size_t>(tail++)] = y;
                        if (tail == active_cnt) {
                            lv[depth] = tail - prev_tail;
                            level_bounds[static_cast<std::size_t>(next_d) + 1u] = tail;
                            lb_size[si] = tail;
                            dirty[si] = 0u;
                            last_bfs_src = src;
                            last_bfs_max_d = next_d;
                            return next_d;
                        }
                    }
                }
            }

            if (tail == prev_tail) break;
            lv[depth] = tail - prev_tail;
            level_bounds[static_cast<std::size_t>(next_d) + 1u] = tail;
            max_d = next_d;
        }

        lb_size[si] = tail;
        dirty[si] = 0u;
        last_bfs_src = src;
        last_bfs_max_d = max_d;
        return max_d;
    };

    // ------------------------------------------------------------------
    // Stage 1: Lazy-Exact Drop-Bound Peeling (Theorem 1 + Theorem 2)
    // ------------------------------------------------------------------
    for (int v = 0; v < nc; ++v) {
        if ((v & 1023) == 0 && stop_requested()) {
            timed_out = true;
            return {};
        }
        compute_exact(v);
        if (timed_out) return {};
        init_k_size[static_cast<std::size_t>(v)] = lb_size[static_cast<std::size_t>(v)];
    }

    LexMinHeap min_heap;
    min_heap.init(nc, eff_k, lb_size, dirty, layer);

    std::vector<int> removed;
    removed.reserve(static_cast<std::size_t>(nc));
    std::vector<int> prefix_n(static_cast<std::size_t>(eff_k) + 1u, 0);

    while (active_cnt > 1) {
        if (stop_requested()) {
            timed_out = true;
            return {};
        }
        const int u = min_heap.top();
        const std::size_t ui = static_cast<std::size_t>(u);

        if (dirty[ui]) {
            compute_exact(u);
            if (timed_out) return {};
            min_heap.update(u);
            continue;
        }

        // Clean top with lb_size == active_cnt => 100% exact termination.
        if (lb_size[ui] == active_cnt) break;

        min_heap.pop();
        const int max_d =
            (last_bfs_src == u) ? last_bfs_max_d : compute_exact(u);
        if (timed_out) return {};
        if (stop_requested()) {
            timed_out = true;
            return {};
        }
        stamp[ui] = kDeadStamp;
        --active_cnt;
        last_bfs_src = -1;
        removed.push_back(u);

        prefix_n[0] = 1;
        for (int r = 1; r <= eff_k; ++r) {
            prefix_n[static_cast<std::size_t>(r)] =
                (r <= max_d)
                    ? level_bounds[static_cast<std::size_t>(r) + 1u]
                    : level_bounds[static_cast<std::size_t>(max_d) + 1u];
        }

        for (int d = 1; d <= max_d; ++d) {
            if (stop_requested()) {
                timed_out = true;
                return {};
            }
            const int beg = level_bounds[static_cast<std::size_t>(d)];
            const int end = level_bounds[static_cast<std::size_t>(d) + 1u];
            if (d == eff_k) {
                // Theorem 1 (Boundary-Layer Exactness): O(1) exact update.
                for (int idx = beg; idx < end; ++idx) {
                    if ((idx & 1023) == 0 && stop_requested()) {
                        timed_out = true;
                        return {};
                    }
                    const int w = bfs_queue[static_cast<std::size_t>(idx)];
                    const std::size_t wi = static_cast<std::size_t>(w);
                    if (lb_size[wi] > 1) --lb_size[wi];
                    if (!dirty[wi]) {
                        --layer[wi * static_cast<std::size_t>(eff_k) +
                                static_cast<std::size_t>(eff_k - 1)];
                    }
                    min_heap.update(w);
                }
            } else {
                // Theorem 2 (Drop-Bound Lower Bound): sound lower bound update.
                int max_drop = prefix_n[static_cast<std::size_t>(eff_k - d)];
                if (2 * d <= eff_k && max_drop > 1) --max_drop;  // w cannot lose itself
                for (int idx = beg; idx < end; ++idx) {
                    if ((idx & 1023) == 0 && stop_requested()) {
                        timed_out = true;
                        return {};
                    }
                    const int w = bfs_queue[static_cast<std::size_t>(idx)];
                    const std::size_t wi = static_cast<std::size_t>(w);
                    dirty[wi] = 1u;
                    const int next_lb = lb_size[wi] - max_drop;
                    lb_size[wi] = (next_lb > 1) ? next_lb : 1;
                    min_heap.update(w);
                }
            }
        }
    }

    // Core C = remaining vertices in min_heap.
    std::vector<int> club = min_heap.heap;
    if (removed.empty()) return club;

    // ------------------------------------------------------------------
    // Stage 2: Low-Eccentricity-First + Non-Hereditary Shortcut Revival Backfill
    // ------------------------------------------------------------------
    if (stop_requested()) {
        timed_out = true;
        return {};
    }
    std::vector<std::uint8_t> in_c(static_cast<std::size_t>(nc), 0u);
    std::vector<int> conn(static_cast<std::size_t>(nc), 0);

    auto mark_in_club = [&](int v) {
        const std::size_t vi = static_cast<std::size_t>(v);
        in_c[vi] = 1u;
        const int e_beg = g.offsets[vi];
        const int e_end = g.offsets[vi + 1u];
        for (int e = e_beg; e < e_end; ++e) {
            ++conn[static_cast<std::size_t>(g.edges[static_cast<std::size_t>(e)])];
        }
    };

    for (int c : club) mark_in_club(c);

    // Sort peeled vertices by descending initial k-ball size (tie-break by deg).
    std::sort(removed.begin(), removed.end(), [&](int a, int b) {
        const std::size_t ai = static_cast<std::size_t>(a);
        const std::size_t bi = static_cast<std::size_t>(b);
        if (init_k_size[ai] != init_k_size[bi]) return init_k_size[ai] > init_k_size[bi];
        if (g.deg[ai] != g.deg[bi]) return g.deg[ai] > g.deg[bi];
        return a < b;
    });

    std::fill(stamp.begin(), stamp.end(), 0u);
    epoch = 0u;

    // Returns max distance from v to C in G[C U {v}] if <= eff_k, else eff_k + 1.
    auto can_add_ecc = [&](int v) -> int {
        if (stop_requested()) {
            timed_out = true;
            return eff_k + 1;
        }
        const std::size_t vi = static_cast<std::size_t>(v);
        if (conn[vi] == 0) return eff_k + 1;

        ++bfs_calls;
        const std::uint32_t mark = next_epoch();
        unsigned check_counter = 0;
        int head = 0;
        int tail = 0;
        stamp[vi] = mark;
        bfs_queue[tail++] = v;

        const int target = static_cast<int>(club.size()) + 1;
        for (int depth = 0; depth < eff_k && head < tail; ++depth) {
            if (stop_requested()) {
                timed_out = true;
                return eff_k + 1;
            }
            const int next_d = depth + 1;
            const int level_end = tail;
            while (head < level_end) {
                if (stop_requested()) {
                    timed_out = true;
                    return eff_k + 1;
                }
                const int x = bfs_queue[static_cast<std::size_t>(head++)];
                const int e_beg = g.offsets[static_cast<std::size_t>(x)];
                const int e_end = g.offsets[static_cast<std::size_t>(x) + 1u];
                for (int e = e_beg; e < e_end; ++e) {
                    if (((++check_counter) & 1023u) == 0u && stop_requested()) {
                        timed_out = true;
                        return eff_k + 1;
                    }
                    const int y = g.edges[static_cast<std::size_t>(e)];
                    const std::size_t yi = static_cast<std::size_t>(y);
                    if (in_c[yi] && stamp[yi] < mark) {
                        stamp[yi] = mark;
                        bfs_queue[static_cast<std::size_t>(tail++)] = y;
                        if (tail == target) return next_d;
                    }
                }
            }
        }
        return eff_k + 1;
    };

    // Pass 1: Absorb slack-preserving vertices (ecc(v -> C) <= k - 1) first.
    std::vector<int> remaining;
    remaining.reserve(removed.size());
    for (int v : removed) {
        if (stop_requested()) {
            timed_out = true;
            return {};
        }
        const int ecc = can_add_ecc(v);
        if (timed_out) return {};
        if (ecc <= eff_k - 1) {
            club.push_back(v);
            mark_in_club(v);
        } else {
            remaining.push_back(v);
        }
    }

    // Pass 2+: Non-hereditary shortcut revival until fixed point.
    std::vector<int> next_rem;
    next_rem.reserve(remaining.size());
    bool changed = true;
    while (changed && !remaining.empty()) {
        changed = false;
        next_rem.clear();
        for (int v : remaining) {
            if (stop_requested()) {
                timed_out = true;
                return {};
            }
            const int ecc = can_add_ecc(v);
            if (timed_out) return {};
            if (ecc <= eff_k) {
                club.push_back(v);
                mark_in_club(v);
                changed = true;
            } else {
                next_rem.push_back(v);
            }
        }
        remaining.swap(next_rem);
    }

    return club;
}

}  // namespace detail

// Runs Exact-Peeling Drop-Bound DROP on the surviving induced subgraph G[alive].
// Skips any connected component with size <= current_lb.
inline Result solve(const std::vector<std::vector<int>>& adj, int k,
                    const std::vector<std::uint8_t>& alive,
                    int current_lb = 0) {
    if (k < 2) {
        throw std::invalid_argument("distance_aware_drop requires k >= 2");
    }
    const int n = static_cast<int>(adj.size());
    if (static_cast<int>(alive.size()) != n) {
        throw std::invalid_argument("alive mask size must match graph size");
    }

    Result res;
    res.bound = std::max(0, current_lb);
    if (n == 0) return res;

    // 1. Decompose G[alive] into connected components.
    std::vector<std::uint8_t> vis(static_cast<std::size_t>(n), 0u);
    std::vector<int> q;
    q.reserve(static_cast<std::size_t>(n));
    std::vector<std::vector<int>> comps;

    for (int s = 0; s < n; ++s) {
        if ((s & 1023) == 0 && detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const std::size_t si = static_cast<std::size_t>(s);
        if (!alive[si] || vis[si]) continue;
        q.clear();
        vis[si] = 1u;
        q.push_back(s);
        for (std::size_t head = 0; head < q.size(); ++head) {
            if ((head & 1023u) == 0u && detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            const int x = q[head];
            for (int y : adj[static_cast<std::size_t>(x)]) {
                const std::size_t yi = static_cast<std::size_t>(y);
                if (alive[yi] && !vis[yi]) {
                    vis[yi] = 1u;
                    q.push_back(y);
                }
            }
        }
        if (static_cast<int>(q.size()) > res.bound) {
            comps.push_back(q);
        }
    }

    // Process largest components first so best_lb rises early and prunes small ones.
    std::sort(comps.begin(), comps.end(),
              [](const std::vector<int>& a, const std::vector<int>& b) {
                  return a.size() > b.size();
              });

    std::vector<int> local_id(static_cast<std::size_t>(n), -1);

    for (const auto& comp : comps) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const int nc = static_cast<int>(comp.size());
        if (nc <= res.bound) break;

        ++res.components_run;

        for (int i = 0; i < nc; ++i) {
            local_id[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])] = i;
        }

        detail::CSRGraph g;
        g.n = nc;
        g.offsets.assign(static_cast<std::size_t>(nc) + 1u, 0);
        g.deg.assign(static_cast<std::size_t>(nc), 0);

        std::size_t total_edges = 0;
        for (int i = 0; i < nc; ++i) {
            if ((i & 1023) == 0 && detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            int d = 0;
            for (int y : adj[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])]) {
                if (local_id[static_cast<std::size_t>(y)] >= 0) ++d;
            }
            g.deg[static_cast<std::size_t>(i)] = d;
            g.offsets[static_cast<std::size_t>(i) + 1u] =
                g.offsets[static_cast<std::size_t>(i)] + d;
            total_edges += static_cast<std::size_t>(d);
        }

        g.edges.resize(total_edges);
        for (int i = 0; i < nc; ++i) {
            if ((i & 1023) == 0 && detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            int write_pos = g.offsets[static_cast<std::size_t>(i)];
            for (int y : adj[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])]) {
                const int ly = local_id[static_cast<std::size_t>(y)];
                if (ly >= 0) {
                    g.edges[static_cast<std::size_t>(write_pos++)] = ly;
                }
            }
        }

        for (int orig : comp) {
            local_id[static_cast<std::size_t>(orig)] = -1;
        }

        bool component_timed_out = false;
        std::vector<int> local_club =
            detail::run_on_component(g, k, res.bfs_calls, component_timed_out);
        if (component_timed_out) {
            res.timed_out = true;
            return res;
        }

        if (static_cast<int>(local_club.size()) > res.bound) {
            res.bound = static_cast<int>(local_club.size());
            res.club.resize(local_club.size());
            for (std::size_t i = 0; i < local_club.size(); ++i) {
                res.club[i] = comp[static_cast<std::size_t>(local_club[i])];
            }
        }
    }

    return res;
}

// Convenience overload: runs DROP on the full graph.
inline Result solve(const std::vector<std::vector<int>>& adj, int k,
                    int current_lb = 0) {
    std::vector<std::uint8_t> alive(adj.size(), 1u);
    return solve(adj, k, alive, current_lb);
}

}  // namespace distance_aware_drop
