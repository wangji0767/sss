#pragma once

// Exact and dynamic k-neighborhood reductions for the Maximum k-Club Problem:
//   1. reduce_trim      : Static iterative TRIM (Moradi & Balasundaram, 2018).
//   2. reduce_drm       : Dynamic Reduction Method from NukCP (Chen et al., AAAI 2022).
//   3. reduce_cert_peel : Certificate-Radius Exact Dynamic Reduction (ours):
//        * U_k(v) <= lb zero-BFS pre-peeling using the t >= 3 tightened recurrence
//        * U_k(v) ascending initial scan + pre-certification of deg[v] >= lb
//        * 1-hop transitive certificate check before launching BFS
//        * Pure early-stopping depth-k BFS (stops at lb + 1) with a single
//          unified alive/visited timestamp lookup (`stamp[y] < mark`) per edge
//        * Contiguous BFS level slices (no dist[] array) for radius-filtered
//          wakeup (`d_cert[w] >= d`) + packed state in d_cert (no in_dirty[])
//          + O(n) ring-buffer dirty queue + global `remaining <= lb` exit.
//
// Preconditions: adj is a simple undirected graph; k >= 1; lb >= 0.
// Auxiliary memory: O(n) for all three implementations.

#include <algorithm>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace k_club_reduction {

struct Result {
    std::vector<std::uint8_t> alive;  // 1 = surviving, 0 = deleted
    int remaining = 0;
    int deleted = 0;
    std::uint64_t bfs_calls = 0;
    std::uint64_t edges_scanned = 0;
    bool timed_out = false;
};

namespace detail {

constexpr std::uint32_t kDeadStamp = std::numeric_limits<std::uint32_t>::max();

// Set by a process-level SIGTERM/SIGINT handler to request a safe partial return.
inline volatile std::sig_atomic_t stop_flag = 0;

inline bool stop_requested() {
    return stop_flag != 0;
}

inline void validate_inputs(const std::vector<std::vector<int>>& adj, int k, int lb) {
    if (k < 1) {
        throw std::invalid_argument("k_club_reduction requires k >= 1");
    }
    if (lb < 0) {
        throw std::invalid_argument("k_club_reduction requires lb >= 0");
    }
    if (adj.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - 1)) {
        throw std::invalid_argument("graph has too many vertices");
    }
}

inline void counting_sort_asc(std::vector<int>& order,
                              std::vector<int>& buffer,
                              std::vector<int>& count,
                              const std::vector<std::uint32_t>& keys,
                              std::uint32_t min_key,
                              std::uint32_t max_key) {
    if (order.size() <= 1u || min_key >= max_key) return;

    std::fill(count.begin(),
              count.begin() + static_cast<std::ptrdiff_t>(max_key) + 1,
              0);
    for (int v : order) {
        ++count[static_cast<std::size_t>(keys[static_cast<std::size_t>(v)])];
    }

    int offset = 0;
    for (std::uint32_t key = min_key; key <= max_key; ++key) {
        const int c = count[static_cast<std::size_t>(key)];
        count[static_cast<std::size_t>(key)] = offset;
        offset += c;
    }

    for (int v : order) {
        const std::size_t key =
            static_cast<std::size_t>(keys[static_cast<std::size_t>(v)]);
        buffer[static_cast<std::size_t>(count[key]++)] = v;
    }
    order.swap(buffer);
}

struct StampBfs {
    int n = 0;
    std::vector<std::uint32_t> stamp;
    std::vector<int> queue;
    std::uint32_t epoch = 0;
    bool aborted = false;

    explicit StampBfs(int num_vertices)
        : n(num_vertices),
          stamp(static_cast<std::size_t>(num_vertices), 0u),
          queue(static_cast<std::size_t>(num_vertices)) {}

    std::uint32_t next_epoch() {
        ++epoch;
        if (epoch == kDeadStamp) {
            for (std::uint32_t& s : stamp) {
                if (s != kDeadStamp) s = 0u;
            }
            epoch = 1u;
        }
        return epoch;
    }

    // Full depth-k BFS on currently alive vertices (stamp[y] != kDeadStamp).
    // Leaves all reached vertices in queue[0 .. returned_value).
    int full_k_bfs(const std::vector<std::vector<int>>& adj,
                   int source,
                   int k,
                   std::uint64_t& bfs_calls,
                   std::uint64_t& edges_scanned) {
        aborted = false;
        if (stop_requested()) {
            aborted = true;
            return 0;
        }
        ++bfs_calls;
        const std::uint32_t mark = next_epoch();
        int head = 0;
        int tail = 0;
        stamp[static_cast<std::size_t>(source)] = mark;
        queue[tail++] = source;
        unsigned check_counter = 0;

        for (int depth = 0; depth < k && head < tail; ++depth) {
            if (stop_requested()) {
                aborted = true;
                return tail;
            }
            const int level_end = tail;
            while (head < level_end) {
                if (stop_requested()) {
                    aborted = true;
                    return tail;
                }
                const int x = queue[static_cast<std::size_t>(head++)];
                const auto& x_adj = adj[static_cast<std::size_t>(x)];
                edges_scanned += static_cast<std::uint64_t>(x_adj.size());
                for (int y : x_adj) {
                    if (((++check_counter) & 1023u) == 0u && stop_requested()) {
                        aborted = true;
                        return tail;
                    }
                    const std::size_t yi = static_cast<std::size_t>(y);
                    if (stamp[yi] < mark) {
                        stamp[yi] = mark;
                        queue[static_cast<std::size_t>(tail++)] = y;
                    }
                }
            }
        }
        return tail;
    }
};

}  // namespace detail

// ============================================================================
// 1. TRIM (Moradi & Balasundaram, 2018)
// Static iterative reduction: each round computes exact |N_k[v]| for every
// surviving vertex and batch-deletes all vertices with |N_k[v]| <= lb.
// ============================================================================
inline Result reduce_trim(const std::vector<std::vector<int>>& adj, int k, int lb) {
    detail::validate_inputs(adj, k, lb);
    const int n = static_cast<int>(adj.size());

    Result res;
    res.alive.assign(static_cast<std::size_t>(n), 1u);
    res.remaining = n;
    if (n == 0 || lb == 0) return res;
    if (lb >= n) {
        std::fill(res.alive.begin(), res.alive.end(), 0u);
        res.remaining = 0;
        res.deleted = n;
        return res;
    }

    detail::StampBfs bfs(n);
    std::vector<int> to_delete;
    to_delete.reserve(static_cast<std::size_t>(n));

    while (res.remaining > 0) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        to_delete.clear();
        for (int v = 0; v < n; ++v) {
            if (detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            if (!res.alive[static_cast<std::size_t>(v)]) continue;
            const int cnt = bfs.full_k_bfs(
                adj, v, k, res.bfs_calls, res.edges_scanned);
            if (bfs.aborted) {
                res.timed_out = true;
                return res;
            }
            if (cnt <= lb) {
                to_delete.push_back(v);
            }
        }
        if (to_delete.empty()) break;
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        for (int v : to_delete) {
            const std::size_t vi = static_cast<std::size_t>(v);
            res.alive[vi] = 0u;
            bfs.stamp[vi] = detail::kDeadStamp;
        }
        const int batch = static_cast<int>(to_delete.size());
        res.remaining -= batch;
        res.deleted += batch;
    }
    return res;
}

// ============================================================================
// 2. NukCP DRM (Chen et al., AAAI 2022, Algorithm 1, mode = 1)
// Dynamic Calculation Phase (degree ascending + on-the-fly deletion + DUR for
// j < i) followed by Iterative Deletion Phase (queue Qd + DUR ub(u) -= 1).
// ============================================================================
inline Result reduce_drm(const std::vector<std::vector<int>>& adj, int k, int lb) {
    detail::validate_inputs(adj, k, lb);
    const int n = static_cast<int>(adj.size());

    Result res;
    res.alive.assign(static_cast<std::size_t>(n), 1u);
    res.remaining = n;
    if (n == 0 || lb == 0) return res;
    if (lb >= n) {
        std::fill(res.alive.begin(), res.alive.end(), 0u);
        res.remaining = 0;
        res.deleted = n;
        return res;
    }

    std::vector<std::uint32_t> deg(static_cast<std::size_t>(n));
    std::uint32_t min_deg = static_cast<std::uint32_t>(n);
    std::uint32_t max_deg = 0;
    for (int v = 0; v < n; ++v) {
        const std::uint32_t d =
            static_cast<std::uint32_t>(adj[static_cast<std::size_t>(v)].size());
        deg[static_cast<std::size_t>(v)] = d;
        if (d < min_deg) min_deg = d;
        if (d > max_deg) max_deg = d;
    }

    std::vector<int> order(static_cast<std::size_t>(n));
    std::vector<int> buffer(static_cast<std::size_t>(n));
    std::vector<int> count(static_cast<std::size_t>(max_deg) + 1u, 0);
    std::iota(order.begin(), order.end(), 0);
    detail::counting_sort_asc(order, buffer, count, deg, min_deg, max_deg);

    std::vector<int> pos(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        pos[static_cast<std::size_t>(order[static_cast<std::size_t>(i)])] = i;
    }

    std::vector<int> ub(static_cast<std::size_t>(n), 0);
    std::vector<std::uint8_t> in_qd(static_cast<std::size_t>(n), 0u);
    std::vector<int> qd;
    qd.reserve(static_cast<std::size_t>(n));

    detail::StampBfs bfs(n);

    // Phase 1: Dynamic Calculation Phase.
    for (int i = 0; i < n; ++i) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const int v = order[static_cast<std::size_t>(i)];
        const std::size_t vi = static_cast<std::size_t>(v);
        const int cnt = bfs.full_k_bfs(
            adj, v, k, res.bfs_calls, res.edges_scanned);
        if (bfs.aborted) {
            res.timed_out = true;
            return res;
        }
        ub[vi] = cnt;

        if (cnt <= lb) {
            res.alive[vi] = 0u;
            bfs.stamp[vi] = detail::kDeadStamp;
            --res.remaining;
            ++res.deleted;

            // DUR for already-initialized neighbors (pos[u] < i).
            for (int idx = 1; idx < cnt; ++idx) {
                if ((idx & 1023) == 0 && detail::stop_requested()) {
                    res.timed_out = true;
                    return res;
                }
                const int u = bfs.queue[static_cast<std::size_t>(idx)];
                const std::size_t ui = static_cast<std::size_t>(u);
                if (pos[ui] < i) {
                    --ub[ui];
                    if (ub[ui] <= lb && !in_qd[ui]) {
                        in_qd[ui] = 1u;
                        qd.push_back(u);
                    }
                }
            }
        }
    }

    // Phase 2: Iterative Deletion Phase.
    std::size_t q_head = 0;
    while (q_head < qd.size()) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const int v = qd[q_head++];
        const std::size_t vi = static_cast<std::size_t>(v);
        if (!res.alive[vi]) continue;

        const int cnt = bfs.full_k_bfs(
            adj, v, k, res.bfs_calls, res.edges_scanned);
        if (bfs.aborted) {
            res.timed_out = true;
            return res;
        }
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        res.alive[vi] = 0u;
        bfs.stamp[vi] = detail::kDeadStamp;
        --res.remaining;
        ++res.deleted;

        for (int idx = 1; idx < cnt; ++idx) {
            if ((idx & 1023) == 0 && detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            const int u = bfs.queue[static_cast<std::size_t>(idx)];
            const std::size_t ui = static_cast<std::size_t>(u);
            --ub[ui];
            if (ub[ui] <= lb && !in_qd[ui]) {
                in_qd[ui] = 1u;
                qd.push_back(u);
            }
        }
    }

    return res;
}

// ============================================================================
// 3. Cert-Peel (Certificate-Radius Exact Dynamic Reduction)
// Exact TRIM fixed point with:
//   (a) Zero-BFS pre-peeling via tightened U_k(v) <= lb recurrence,
//   (b) U_k(v) ascending initial scan + pre-certification of deg[v] >= lb,
//   (c) 1-hop transitive certificate check (d_cert[y] < k) before BFS,
//   (d) Pure early-stopping depth-k BFS (single `stamp[y] < mark` lookup per
//       edge, no dist[] array, no in_dirty[] array),
//   (e) Contiguous BFS level slices for radius-filtered wakeup + global
//       `remaining <= lb` instant termination.
// ============================================================================
inline Result reduce_cert_peel(const std::vector<std::vector<int>>& adj, int k, int lb) {
    detail::validate_inputs(adj, k, lb);
    const int n = static_cast<int>(adj.size());

    Result res;
    res.alive.assign(static_cast<std::size_t>(n), 1u);
    res.remaining = n;
    if (n == 0 || lb == 0) return res;
    if (lb >= n) {
        std::fill(res.alive.begin(), res.alive.end(), 0u);
        res.remaining = 0;
        res.deleted = n;
        return res;
    }

    const std::uint32_t n_u32 = static_cast<std::uint32_t>(n);
    const std::uint64_t n_u64 = static_cast<std::uint64_t>(n);
    const std::uint32_t lb_u32 = static_cast<std::uint32_t>(lb);

    // Step 1: Compute U_k(v) via the tightened t >= 3 recurrence.
    std::vector<std::uint32_t> cur_deg(static_cast<std::size_t>(n));
    std::vector<std::uint32_t> u(static_cast<std::size_t>(n));
    std::vector<std::uint32_t> next(static_cast<std::size_t>(n), 0u);

    std::uint32_t min_u = n_u32;
    std::uint32_t max_u = 0;

    for (int v = 0; v < n; ++v) {
        if ((v & 1023) == 0 && detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const std::size_t vi = static_cast<std::size_t>(v);
        const std::uint32_t d = static_cast<std::uint32_t>(adj[vi].size());
        cur_deg[vi] = d;

        const std::uint32_t val = (d + 1u < n_u32) ? (d + 1u) : n_u32;
        u[vi] = val;
        if (val < min_u) min_u = val;
        if (val > max_u) max_u = val;
    }

    for (int t = 2; t <= k && min_u < n_u32; ++t) {
        std::uint32_t next_min = n_u32;
        std::uint32_t next_max = 0;
        bool unchanged = true;

        for (int v = 0; v < n; ++v) {
            if ((v & 1023) == 0 && detail::stop_requested()) {
                res.timed_out = true;
                return res;
            }
            const std::size_t vi = static_cast<std::size_t>(v);
            const std::uint32_t prev = u[vi];
            if (prev == n_u32) {
                next[vi] = n_u32;
                next_max = n_u32;
                continue;
            }

            const std::uint32_t d = cur_deg[vi];
            std::uint32_t val;
            if (d == 0u) {
                val = 1u;
            } else if (d == 1u) {
                val = u[static_cast<std::size_t>(adj[vi][0])];
            } else {
                const std::uint64_t d64 = static_cast<std::uint64_t>(d);
                const std::uint64_t offset =
                    (t == 2) ? (d64 - 1u) : (d64 * d64 - 1u);
                const std::uint64_t threshold = n_u64 + offset;
                std::uint64_t sum = 0;
                for (int w : adj[vi]) {
                    sum += static_cast<std::uint64_t>(
                        u[static_cast<std::size_t>(w)]);
                    if (sum >= threshold) break;
                }
                val = (sum >= threshold)
                    ? n_u32
                    : static_cast<std::uint32_t>(sum - offset);
            }

            next[vi] = val;
            if (val != prev) unchanged = false;
            if (val < next_min) next_min = val;
            if (val > next_max) next_max = val;
        }

        u.swap(next);
        min_u = next_min;
        max_u = next_max;
        if (unchanged) break;
    }

    // Reuse `next` as the unified alive/visited timestamp array (`stamp`).
    std::vector<std::uint32_t>& stamp = next;
    std::fill(stamp.begin(), stamp.end(), 0u);

    // Zero-BFS pre-peeling: any vertex with U_k(v) <= lb is provably dead.
    for (int v = 0; v < n; ++v) {
        if ((v & 1023) == 0 && detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const std::size_t vi = static_cast<std::size_t>(v);
        if (u[vi] <= lb_u32) {
            res.alive[vi] = 0u;
            stamp[vi] = detail::kDeadStamp;
            --res.remaining;
            ++res.deleted;
            for (int w : adj[vi]) {
                const std::size_t wi = static_cast<std::size_t>(w);
                if (res.alive[wi]) --cur_deg[wi];
            }
        }
    }

    auto wipe_all_remaining = [&]() {
        std::fill(res.alive.begin(), res.alive.end(), 0u);
        res.remaining = 0;
        res.deleted = n;
    };

    if (res.remaining <= lb) {
        wipe_all_remaining();
        return res;
    }

    // Packed certificate state per vertex:
    //   d_cert[v] ==  0 : not yet certified in the initial pass
    //   d_cert[v]  >  0 : clean intact survival certificate of radius d_cert[v]
    //   d_cert[v] == -1 : invalidated and currently queued in dirty_q
    std::vector<int> d_cert(static_cast<std::size_t>(n), 0);
    std::vector<int> order;
    order.reserve(static_cast<std::size_t>(res.remaining));

    std::uint32_t rem_min_deg = n_u32;
    std::uint32_t rem_max_deg = 0;
    std::uint32_t rem_min_u = n_u32;
    std::uint32_t rem_max_u = 0;

    for (int v = 0; v < n; ++v) {
        if ((v & 1023) == 0 && detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const std::size_t vi = static_cast<std::size_t>(v);
        if (!res.alive[vi]) continue;
        if (cur_deg[vi] >= lb_u32) {
            d_cert[vi] = 1;
            continue;
        }
        order.push_back(v);
        if (cur_deg[vi] < rem_min_deg) rem_min_deg = cur_deg[vi];
        if (cur_deg[vi] > rem_max_deg) rem_max_deg = cur_deg[vi];
        if (u[vi] < rem_min_u) rem_min_u = u[vi];
        if (u[vi] > rem_max_u) rem_max_u = u[vi];
    }

    if (order.empty()) return res;

    // Sort uncertified surviving vertices by (U_k(v), cur_deg(v), v) ascending.
    {
        std::vector<int> sort_buf(order.size());
        const std::uint32_t max_key = std::max(rem_max_deg, rem_max_u);
        std::vector<int> count(static_cast<std::size_t>(max_key) + 1u, 0);
        detail::counting_sort_asc(
            order, sort_buf, count, cur_deg, rem_min_deg, rem_max_deg);
        detail::counting_sort_asc(
            order, sort_buf, count, u, rem_min_u, rem_max_u);
    }

    // Step 2: Certificate-Radius Early-Stopping Peeling.
    std::vector<int> dirty_q(static_cast<std::size_t>(n));
    int q_head = 0;
    int q_tail = 0;
    int q_size = 0;

    auto push_dirty = [&](int w) {
        const std::size_t wi = static_cast<std::size_t>(w);
        if (d_cert[wi] < 0) return;
        d_cert[wi] = -1;
        dirty_q[static_cast<std::size_t>(q_tail)] = w;
        if (++q_tail == n) q_tail = 0;
        ++q_size;
    };

    auto pop_dirty = [&]() -> int {
        const int w = dirty_q[static_cast<std::size_t>(q_head)];
        if (++q_head == n) q_head = 0;
        --q_size;
        d_cert[static_cast<std::size_t>(w)] = 0;
        return w;
    };

    std::vector<int> bfs_queue(static_cast<std::size_t>(n));
    const int max_depth = std::min(k, n);
    std::vector<int> level_bounds(static_cast<std::size_t>(max_depth) + 2u, 0);
    std::uint32_t epoch = 0;

    auto next_epoch = [&]() -> std::uint32_t {
        ++epoch;
        if (epoch == detail::kDeadStamp) {
            for (std::uint32_t& s : stamp) {
                if (s != detail::kDeadStamp) s = 0u;
            }
            epoch = 1u;
        }
        return epoch;
    };

    // Returns true iff global remaining <= lb triggers immediate termination.
    auto check_and_peel = [&](int v) -> bool {
        if (detail::stop_requested()) return false;
        const std::size_t vi = static_cast<std::size_t>(v);
        if (!res.alive[vi]) return false;

        // Instant 1-hop survival.
        if (cur_deg[vi] >= lb_u32) {
            d_cert[vi] = 1;
            return false;
        }

        // Instant isolated-vertex deletion (lb >= 1 here).
        if (cur_deg[vi] == 0u) {
            res.alive[vi] = 0u;
            stamp[vi] = detail::kDeadStamp;
            --res.remaining;
            ++res.deleted;
            return res.remaining <= lb;
        }

        // Depth-0 expansion + 1-hop transitive certificate check:
        // picks the tightest inherited radius 1 + min_y d_cert[y] <= k if one
        // exists, avoiding any multi-level BFS without polluting the inner loop.
        const auto& v_adj = adj[vi];
        if (k >= 2) {
            int best_inherited = k + 1;
            unsigned check_counter = 0;
            for (int y : v_adj) {
                if (((++check_counter) & 1023u) == 0u &&
                    detail::stop_requested()) {
                    return false;
                }
                const std::size_t yi = static_cast<std::size_t>(y);
                const int cy = d_cert[yi];
                if (cy > 0 && res.alive[yi] && cy + 1 < best_inherited) {
                    best_inherited = cy + 1;
                    if (best_inherited == 2) break;
                }
            }
            if (detail::stop_requested()) return false;
            if (best_inherited <= k) {
                d_cert[vi] = best_inherited;
                return false;
            }
        }

        ++res.bfs_calls;
        const std::uint32_t mark = next_epoch();
        int head = 0;
        int tail = 0;
        stamp[vi] = mark;
        bfs_queue[tail++] = v;
        level_bounds[0] = 0;
        level_bounds[1] = 1;

        int max_reached_depth = 0;
        unsigned edge_check_counter = 0;
        for (int depth = 0; depth < k && head < tail; ++depth) {
            if (detail::stop_requested()) return false;
            const int next_depth = depth + 1;
            const int level_end = tail;

            while (head < level_end) {
                if (detail::stop_requested()) return false;
                const int x = bfs_queue[static_cast<std::size_t>(head++)];
                const auto& x_adj = adj[static_cast<std::size_t>(x)];
                res.edges_scanned += static_cast<std::uint64_t>(x_adj.size());

                for (int y : x_adj) {
                    if (((++edge_check_counter) & 1023u) == 0u &&
                        detail::stop_requested()) {
                        return false;
                    }
                    const std::size_t yi = static_cast<std::size_t>(y);
                    if (stamp[yi] < mark) {
                        stamp[yi] = mark;
                        bfs_queue[static_cast<std::size_t>(tail++)] = y;
                        if (tail > lb) {
                            d_cert[vi] = next_depth;
                            return false;
                        }
                    }
                }
            }

            level_bounds[static_cast<std::size_t>(next_depth) + 1u] = tail;
            max_reached_depth = next_depth;
        }

        if (detail::stop_requested()) return false;
        // v is provably dead (|N_k[v]| <= lb): delete v and update 1-hop degrees.
        res.alive[vi] = 0u;
        stamp[vi] = detail::kDeadStamp;
        --res.remaining;
        ++res.deleted;
        if (res.remaining <= lb) return true;

        for (int w : v_adj) {
            if (detail::stop_requested()) return false;
            const std::size_t wi = static_cast<std::size_t>(w);
            if (res.alive[wi]) --cur_deg[wi];
        }

        // Radius-filtered wakeup directly over contiguous depth slices
        // [level_bounds[d], level_bounds[d + 1]) without any dist[] array.
        for (int d = 1; d <= max_reached_depth; ++d) {
            if (detail::stop_requested()) return false;
            const int begin_idx = level_bounds[static_cast<std::size_t>(d)];
            const int end_idx = level_bounds[static_cast<std::size_t>(d) + 1u];
            for (int idx = begin_idx; idx < end_idx; ++idx) {
                if ((idx & 1023) == 0 && detail::stop_requested()) return false;
                const int w = bfs_queue[static_cast<std::size_t>(idx)];
                const std::size_t wi = static_cast<std::size_t>(w);
                if (d_cert[wi] >= d) {
                    if (cur_deg[wi] >= lb_u32) {
                        d_cert[wi] = 1;
                    } else {
                        push_dirty(w);
                    }
                }
            }
        }
        return false;
    };

    // Initial scan in U_k(v) ascending order.
    for (int v : order) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        if (check_and_peel(v)) {
            wipe_all_remaining();
            return res;
        }
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
    }

    // Drain dirty queue until exact TRIM fixed point.
    while (q_size > 0) {
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
        const int v = pop_dirty();
        if (check_and_peel(v)) {
            wipe_all_remaining();
            return res;
        }
        if (detail::stop_requested()) {
            res.timed_out = true;
            return res;
        }
    }

    return res;
}

}  // namespace k_club_reduction
