#pragma once

// Layer-1 parity-unified initial lower bound for maximum k-club.
//
// Standalone C++17 implementation of the two-stage algorithm for every k >= 2:
//   * k = 2 fast path: O(n) single scan over degrees, zero auxiliary arrays.
//   * Stage 1 (k >= 3): power-graph-free upper bounds U_r(v) using the exact
//     t >= 3 tightened recurrence
//         U_t(v) = min(n, (d(v) + 1) + sum_{w in N(v)} (U_{t-1}(w) - d(v) - 1)),
//     plus one extra step U_{r+1}(v) for odd k = 2r + 1 to enable global exact
//     early stopping. Vertices are ordered by (U_seed(v), U_r(v), deg(v))
//     descending via stable linear counting sort.
//   * Stage 2 (exact upper-bound pruning only):
//     - Even k = 2r: exact single-source radius-r balls with global exact early
//       stopping once U_r(v) <= lb; guaranteed to find max_v |N_r[v]|.
//     - Odd k = 2r + 1: greedy maximal clique cores K (scored by U_r, skipping
//       already-covered vertices), global exact early stopping once
//       U_{r+1}(v) <= lb, exact core bound pruning ub(K) <= lb, and single
//       multi-source radius-r BFS from K.
//
// Engineering choices:
//   * O(n) auxiliary space, zero allocations inside hot loops.
//   * Flat uint32_t degree array for cache-dense sorting and clique building.
//   * Stage 1 skips already-saturated vertices (U_t is monotone non-decreasing)
//     and degree-1 leaves directly.
//   * Fused single-pass candidate filtering + next-best selection inside
//     build_clique_core.
//   * Scanning BFS skips queue writes on the final frontier layer; witness is
//     reconstructed once at the end (using cached best_clique for odd k, or
//     direct iota when lb == n).
//
// Preconditions: adj is a simple undirected graph (no self-loops or parallel
// edges); k >= 2.
// Complexity: O(r*m + n + BFS work) time and O(n) auxiliary memory, where
// r = floor(k/2). No explicit power graph or hash table is allocated.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace layer1_lb {

struct Result {
    int bound = 0;
    std::vector<int> witness;
};

namespace detail {

inline void counting_sort_desc(std::vector<int>& order,
                               std::vector<int>& buffer,
                               std::vector<int>& count,
                               const std::vector<std::uint32_t>& keys,
                               std::uint32_t min_key,
                               std::uint32_t max_key) {
    if (min_key >= max_key) return;

    std::fill(count.begin(),
              count.begin() + static_cast<std::ptrdiff_t>(max_key) + 1,
              0);
    for (int v : order) {
        ++count[static_cast<std::size_t>(keys[static_cast<std::size_t>(v)])];
    }

    int offset = 0;
    for (int key = static_cast<int>(max_key);
         key >= static_cast<int>(min_key);
         --key) {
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

}  // namespace detail

inline Result compute(const std::vector<std::vector<int>>& adj, int k) {
    if (k < 2) {
        throw std::invalid_argument("layer1_lb::compute requires k >= 2");
    }
    if (adj.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - 1)) {
        throw std::invalid_argument("graph has too many vertices");
    }

    const int n = static_cast<int>(adj.size());
    Result result;
    if (n == 0) return result;

    // Fast path for k = 2: a 1-ball in a simple graph has exact size deg(v)+1.
    if (k == 2) {
        int best_v = 0;
        std::size_t best_deg = adj[0].size();
        for (int v = 1; v < n; ++v) {
            const std::size_t d = adj[static_cast<std::size_t>(v)].size();
            if (d > best_deg) {
                best_deg = d;
                best_v = v;
            }
        }
        result.bound = static_cast<int>(best_deg) + 1;
        result.witness.reserve(static_cast<std::size_t>(result.bound));
        result.witness.push_back(best_v);
        const auto& nbrs = adj[static_cast<std::size_t>(best_v)];
        result.witness.insert(result.witness.end(), nbrs.begin(), nbrs.end());
        return result;
    }

    const std::uint32_t n_u32 = static_cast<std::uint32_t>(n);
    const std::uint64_t n_u64 = static_cast<std::uint64_t>(n);
    const int r = k / 2;
    const bool odd = (k & 1) != 0;

    // Stage 1: flat degree array + U_1(v) = min(n, deg(v) + 1).
    std::vector<std::uint32_t> deg(static_cast<std::size_t>(n));
    std::vector<std::uint32_t> u(static_cast<std::size_t>(n));
    std::vector<std::uint32_t> next(static_cast<std::size_t>(n), 0u);

    std::uint32_t min_degree = n_u32;
    std::uint32_t max_degree = 0;
    std::uint32_t min_u = n_u32;
    std::uint32_t max_u = 0;

    for (int v = 0; v < n; ++v) {
        const std::uint32_t d =
            static_cast<std::uint32_t>(adj[static_cast<std::size_t>(v)].size());
        deg[static_cast<std::size_t>(v)] = d;
        if (d < min_degree) min_degree = d;
        if (d > max_degree) max_degree = d;

        const std::uint32_t val =
            (d + 1u < n_u32) ? (d + 1u) : n_u32;
        u[static_cast<std::size_t>(v)] = val;
        if (val < min_u) min_u = val;
        if (val > max_u) max_u = val;
    }

    // One recurrence step:
    //   t == 2: U_2(v) = min(n, 1 + sum_{w in N(v)} (U_1(w) - 1))
    //                  = min(n, sum(U_1(w)) - (d - 1))
    //   t >= 3: U_t(v) = min(n, (d + 1) + sum_{w in N(v)} (U_{t-1}(w) - d - 1))
    //                  = min(n, sum(U_{t-1}(w)) - (d^2 - 1))
    // Because U_t(v) >= U_{t-1}(v) holds for all t >= 2 on simple graphs, any
    // vertex already at n stays at n without scanning its adjacency list.
    auto run_recurrence_step = [&](int t,
                                   const std::vector<std::uint32_t>& src,
                                   std::vector<std::uint32_t>& dst,
                                   std::uint32_t& out_min,
                                   std::uint32_t& out_max,
                                   bool& out_unchanged) {
        out_min = n_u32;
        out_max = 0;
        out_unchanged = true;

        for (int v = 0; v < n; ++v) {
            const std::size_t idx = static_cast<std::size_t>(v);
            const std::uint32_t prev = src[idx];
            if (prev == n_u32) {
                dst[idx] = n_u32;
                out_max = n_u32;
                continue;
            }

            const std::uint32_t d = deg[idx];
            std::uint32_t val;
            if (d == 0u) {
                val = 1u;
            } else if (d == 1u) {
                val = src[static_cast<std::size_t>(adj[idx][0])];
            } else {
                const std::uint64_t d64 = static_cast<std::uint64_t>(d);
                const std::uint64_t offset =
                    (t == 2) ? (d64 - 1u) : (d64 * d64 - 1u);
                const std::uint64_t threshold = n_u64 + offset;
                std::uint64_t sum = 0;
                for (int w : adj[idx]) {
                    sum += static_cast<std::uint64_t>(
                        src[static_cast<std::size_t>(w)]);
                    if (sum >= threshold) break;
                }
                val = (sum >= threshold)
                    ? n_u32
                    : static_cast<std::uint32_t>(sum - offset);
            }

            dst[idx] = val;
            if (val != prev) out_unchanged = false;
            if (val < out_min) out_min = val;
            if (val > out_max) out_max = val;
        }
    };

    bool reached_fixed_point = (min_u == n_u32);
    for (int t = 2; t <= r && !reached_fixed_point; ++t) {
        std::uint32_t next_min = n_u32;
        std::uint32_t next_max = 0;
        bool unchanged = true;
        run_recurrence_step(t, u, next, next_min, next_max, unchanged);
        u.swap(next);
        min_u = next_min;
        max_u = next_max;
        if (unchanged || min_u == n_u32) {
            reached_fixed_point = true;
        }
    }

    // For odd k = 2r + 1, compute U_{r+1} while keeping U_r in `u` for clique
    // scoring and ub(K). If U_r already reached a fixed point or all-n, U_{r+1}
    // is identical to U_r so no extra vector or pass is needed.
    std::vector<std::uint32_t> u_r1;
    const std::vector<std::uint32_t>* seed_u = &u;
    std::uint32_t min_seed_u = min_u;
    std::uint32_t max_seed_u = max_u;

    if (odd && !reached_fixed_point) {
        u_r1.resize(static_cast<std::size_t>(n));
        bool unused_unchanged = false;
        run_recurrence_step(
            r + 1, u, u_r1, min_seed_u, max_seed_u, unused_unchanged);
        seed_u = &u_r1;
    }

    // Stable linear counting sort for seeds:
    //   Even k: (U_r(v), deg(v), -v) descending
    //   Odd  k: (U_{r+1}(v), U_r(v), deg(v), -v) descending
    std::vector<int> seeds(static_cast<std::size_t>(n));
    std::vector<int> sort_buffer(static_cast<std::size_t>(n));
    std::iota(seeds.begin(), seeds.end(), 0);

    const std::uint32_t max_key = std::max(max_degree, std::max(max_u, max_seed_u));
    std::vector<int> count(static_cast<std::size_t>(max_key) + 1u, 0);

    detail::counting_sort_desc(seeds, sort_buffer, count, deg, min_degree, max_degree);
    detail::counting_sort_desc(seeds, sort_buffer, count, u, min_u, max_u);
    if (seed_u != &u) {
        detail::counting_sort_desc(
            seeds, sort_buffer, count, *seed_u, min_seed_u, max_seed_u);
    }

    // Reuse `next` as the shared timestamp array and `sort_buffer` as the BFS
    // queue. No further allocations happen inside the hot loops.
    std::fill(next.begin(), next.end(), 0u);
    std::vector<std::uint32_t>& stamp = next;
    std::vector<int>& bfs_queue = sort_buffer;
    std::uint32_t epoch = 0;

    auto next_epoch = [&]() -> std::uint32_t {
        ++epoch;
        if (epoch == 0u) {
            std::fill(stamp.begin(), stamp.end(), 0u);
            epoch = 1u;
        }
        return epoch;
    };

    // Multi-source BFS truncated at `radius`.
    // When `record_last_level` is false (scanning mode), vertices discovered on
    // the final frontier layer are counted without writing to `bfs_queue`,
    // avoiding the majority of queue stores on expander/small-world graphs.
    auto multi_source_bfs = [&](const int* sources,
                                int source_count,
                                int radius,
                                bool record_last_level) -> int {
        const std::uint32_t mark = next_epoch();
        int head = 0;
        int tail = 0;
        int reached = 0;

        if (source_count == 1) {
            const int s = sources[0];
            stamp[static_cast<std::size_t>(s)] = mark;
            bfs_queue[0] = s;
            tail = 1;
            reached = 1;

            // Depth-0 fast path for a single source on a simple graph:
            // all neighbors of `s` are distinct and != s.
            if (radius >= 1 && reached < n) {
                const auto& s_adj = adj[static_cast<std::size_t>(s)];
                if (radius == 1 && !record_last_level) {
                    return 1 + static_cast<int>(s_adj.size());
                }
                for (int y : s_adj) {
                    stamp[static_cast<std::size_t>(y)] = mark;
                    bfs_queue[static_cast<std::size_t>(tail++)] = y;
                }
                reached = tail;
                head = 1;
            }
        } else {
            for (int i = 0; i < source_count; ++i) {
                const int s = sources[i];
                if (stamp[static_cast<std::size_t>(s)] != mark) {
                    stamp[static_cast<std::size_t>(s)] = mark;
                    bfs_queue[static_cast<std::size_t>(tail++)] = s;
                }
            }
            reached = tail;
        }

        const int start_depth = (source_count == 1) ? 1 : 0;
        for (int depth = start_depth;
             depth < radius && head < tail && reached < n;
             ++depth) {
            const int level_end = tail;
            const bool write_frontier =
                record_last_level || (depth + 1 < radius);

            if (write_frontier) {
                while (head < level_end && reached < n) {
                    const int x = bfs_queue[static_cast<std::size_t>(head++)];
                    const auto& x_adj = adj[static_cast<std::size_t>(x)];
                    for (int y : x_adj) {
                        if (stamp[static_cast<std::size_t>(y)] != mark) {
                            stamp[static_cast<std::size_t>(y)] = mark;
                            bfs_queue[static_cast<std::size_t>(tail++)] = y;
                            ++reached;
                        }
                    }
                }
            } else {
                while (head < level_end && reached < n) {
                    const int x = bfs_queue[static_cast<std::size_t>(head++)];
                    const auto& x_adj = adj[static_cast<std::size_t>(x)];
                    for (int y : x_adj) {
                        if (stamp[static_cast<std::size_t>(y)] != mark) {
                            stamp[static_cast<std::size_t>(y)] = mark;
                            if (++reached == n) return n;
                        }
                    }
                }
            }
        }
        return reached;
    };

    int lb = 0;
    int best_seed = -1;

    if (!odd) {
        // Even k = 2r: exact single-source radius-r balls.
        for (int v : seeds) {
            if (u[static_cast<std::size_t>(v)] <= static_cast<std::uint32_t>(lb)) {
                break;
            }
            const int size = multi_source_bfs(&v, 1, r, false);
            if (size > lb) {
                lb = size;
                best_seed = v;
                if (lb == n) break;
            }
        }
        result.bound = lb;
        if (lb == n) {
            result.witness.resize(static_cast<std::size_t>(n));
            std::iota(result.witness.begin(), result.witness.end(), 0);
        } else if (best_seed >= 0) {
            const int size = multi_source_bfs(&best_seed, 1, r, true);
            result.witness.assign(bfs_queue.begin(), bfs_queue.begin() + size);
        }
        return result;
    }

    // Odd k = 2r + 1: greedy maximal clique cores + U_{r+1} global early stop.
    const std::vector<std::uint32_t>& u_stop = *seed_u;
    std::vector<std::uint8_t> covered(static_cast<std::size_t>(n), 0u);
    std::vector<int> clique;
    std::vector<int> best_clique;
    clique.reserve(static_cast<std::size_t>(max_degree) + 1u);
    best_clique.reserve(static_cast<std::size_t>(max_degree) + 1u);

    // Reuse the counting-sort buffer as the persistent candidate buffer.
    std::vector<int> candidates;
    candidates.swap(count);
    candidates.clear();

    auto build_clique_core = [&](int seed) {
        clique.clear();
        clique.push_back(seed);
        candidates.clear();

        const auto& seed_adj = adj[static_cast<std::size_t>(seed)];
        if (seed_adj.empty()) return;

        int best = -1;
        std::uint32_t best_u = 0;
        std::uint32_t best_deg = 0;
        for (int x : seed_adj) {
            candidates.push_back(x);
            const std::uint32_t ux = u[static_cast<std::size_t>(x)];
            if (best < 0 || ux > best_u) {
                best = x;
                best_u = ux;
                best_deg = deg[static_cast<std::size_t>(x)];
            } else if (ux == best_u) {
                const std::uint32_t dx = deg[static_cast<std::size_t>(x)];
                if (dx > best_deg || (dx == best_deg && x < best)) {
                    best = x;
                    best_deg = dx;
                }
            }
        }

        while (true) {
            clique.push_back(best);
            const int candidate_count = static_cast<int>(candidates.size());
            if (candidate_count <= 1) {
                candidates.clear();
                break;
            }

            // Intersect candidates with N(best) in-place and select next best
            // in a single pass. Since `adj` is a simple graph, `best` is not in
            // N(best) and is automatically excluded.
            const std::uint32_t mark = next_epoch();
            for (int y : adj[static_cast<std::size_t>(best)]) {
                stamp[static_cast<std::size_t>(y)] = mark;
            }

            int write = 0;
            int next_best = -1;
            std::uint32_t next_best_u = 0;
            std::uint32_t next_best_deg = 0;

            for (int i = 0; i < candidate_count; ++i) {
                const int x = candidates[static_cast<std::size_t>(i)];
                if (stamp[static_cast<std::size_t>(x)] == mark) {
                    candidates[static_cast<std::size_t>(write++)] = x;
                    const std::uint32_t ux = u[static_cast<std::size_t>(x)];
                    if (next_best < 0 || ux > next_best_u) {
                        next_best = x;
                        next_best_u = ux;
                        next_best_deg = deg[static_cast<std::size_t>(x)];
                    } else if (ux == next_best_u) {
                        const std::uint32_t dx = deg[static_cast<std::size_t>(x)];
                        if (dx > next_best_deg ||
                            (dx == next_best_deg && x < next_best)) {
                            next_best = x;
                            next_best_deg = dx;
                        }
                    }
                }
            }

            candidates.resize(static_cast<std::size_t>(write));
            if (write == 0) break;
            best = next_best;
        }
    };

    for (int v : seeds) {
        if (u_stop[static_cast<std::size_t>(v)] <= static_cast<std::uint32_t>(lb)) {
            break;
        }
        if (covered[static_cast<std::size_t>(v)]) continue;

        build_clique_core(v);
        for (int c : clique) covered[static_cast<std::size_t>(c)] = 1u;

        // ub(K) = min(n, |K| + sum_{c in K} max(0, U_r(c) - |K|)).
        const std::uint64_t clique_size = clique.size();
        std::uint64_t ub = clique_size;
        for (int c : clique) {
            const std::uint64_t uc = u[static_cast<std::size_t>(c)];
            if (uc > clique_size) {
                ub += uc - clique_size;
                if (ub >= n_u64) {
                    ub = n_u64;
                    break;
                }
            }
        }
        if (ub <= static_cast<std::uint64_t>(lb)) continue;

        const int size = multi_source_bfs(
            clique.data(), static_cast<int>(clique.size()), r, false);
        if (size > lb) {
            lb = size;
            best_clique = clique;
            if (lb == n) break;
        }
    }

    result.bound = lb;
    if (lb == n) {
        result.witness.resize(static_cast<std::size_t>(n));
        std::iota(result.witness.begin(), result.witness.end(), 0);
    } else if (!best_clique.empty()) {
        const int size = multi_source_bfs(
            best_clique.data(), static_cast<int>(best_clique.size()), r, true);
        result.witness.assign(bfs_queue.begin(), bfs_queue.begin() + size);
    }
    return result;
}

}  // namespace layer1_lb
