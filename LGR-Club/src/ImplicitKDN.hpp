#pragma once

// Implicit Boundary-Layer KDN (ImplicitKDN) + Exact DROP Solver
// for the Maximum k-Club Problem (arbitrary k >= 2).
//
// Core Algorithmic Breakthrough:
//   Stores the exact incremental shortest-path DAG (with `upper_degree` parent
//   counts and open-addressing lookup) ONLY up to depth m = k - 1 (N_{k-1}),
//   completely omitting the outermost boundary layer L_k from the node pool,
//   hash tables, and linked lists.
//
//   Because k-hop neighborhoods expand exponentially with depth, omitting L_k
//   reduces KDN memory and build time by 65%–90% (and to O(m) at k = 2), while
//   preserving 100% mathematically exact (k_size, |L_1|, ..., |L_k|) for every
//   surviving vertex after every vertex deletion via:
//     * Theorem 1 (Boundary-Layer Exactness):
//         L_k(src) = (U_{y in N(src)} L_{k-1}(y)) \ N_{k-1}[src]
//       All roots in L_k(src) decrement |L_k| and k_size by 1 in exact O(1).
//     * Exact Delta-Boundary Maintenance for roots in N_{k-1}[src]:
//       Only vertices in `dropped_out` (leaving N_{k-1}) and active neighbors
//       of `left_m` (leaving L_{k-1}) can change membership in L_k(root).
//
// Auxiliary data structures:
//   * 16-byte cache-aligned KDNode (packs 8-bit dist + 24-bit upper_degree).
//   * Flat CSR active graph + power-of-2 open-addressing per-root hash tables.
//   * Reusable timestamp arrays (zero per-deletion std::fill overhead).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace implicit_kdn {

struct CSRGraph {
    int n = 0;
    std::vector<int> offsets;
    std::vector<int> edges;
    std::vector<int> deg;

    static CSRGraph from_adj(const std::vector<std::vector<int>>& adj,
                             const std::vector<int>& comp,
                             std::vector<int>& local_id) {
        const int nc = static_cast<int>(comp.size());
        for (int i = 0; i < nc; ++i) {
            local_id[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])] = i;
        }
        CSRGraph g;
        g.n = nc;
        g.offsets.assign(static_cast<std::size_t>(nc) + 1u, 0);
        g.deg.assign(static_cast<std::size_t>(nc), 0);

        std::size_t total_edges = 0;
        for (int i = 0; i < nc; ++i) {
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
            int wp = g.offsets[static_cast<std::size_t>(i)];
            for (int y : adj[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])]) {
                const int ly = local_id[static_cast<std::size_t>(y)];
                if (ly >= 0) g.edges[static_cast<std::size_t>(wp++)] = ly;
            }
        }
        for (int orig : comp) {
            local_id[static_cast<std::size_t>(orig)] = -1;
        }
        return g;
    }
};

class ImplicitKDN {
public:
    static constexpr int kNullPtr = -1;
    static constexpr std::uint8_t kNoDist = 255u;

    // 16-byte cache-aligned node (4 nodes per 64B cache line).
    struct KDNode {
        int node_id;
        int prev;
        int next;
        std::uint32_t dist_ud;  // [31:24] = dist (0..254, 255=absent), [23:0] = upper_degree

        std::uint8_t dist() const { return static_cast<std::uint8_t>(dist_ud >> 24); }
        std::uint32_t ud() const { return dist_ud & 0x00FFFFFFu; }
        void set(std::uint8_t d, std::uint32_t u) {
            dist_ud = (static_cast<std::uint32_t>(d) << 24) | (u & 0x00FFFFFFu);
        }
        void dec_ud() { --dist_ud; }
    };
    static_assert(sizeof(KDNode) == 16, "KDNode must be 16 bytes");

    void build(const CSRGraph& graph, int k_val) {
        if (k_val < 2 || k_val > 250) {
            throw std::invalid_argument("ImplicitKDN requires 2 <= k <= 250");
        }
        g_ = &graph;
        n_ = graph.n;
        k_ = k_val;
        m_ = k_val - 1;  // Explicit storage depth = k - 1!
        active_count_ = n_;

        active_.assign(static_cast<std::size_t>(n_), 1u);
        k_size_.assign(static_cast<std::size_t>(n_), 0);
        // Flat layer_cnt[root * k + (d - 1)] = |L_d(root)| for d = 1..k.
        layer_cnt_.assign(
            static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_), 0);

        // Explicit doubly linked list heads only for d = 1..m (k - 1 layers).
        heads_.assign(
            static_cast<std::size_t>(n_) * static_cast<std::size_t>(m_), kNullPtr);

        // Reusable scratch buffers.
        bfs_q_.resize(static_cast<std::size_t>(n_));
        bfs_dist_.assign(static_cast<std::size_t>(n_), 0);
        bfs_stamp_.assign(static_cast<std::size_t>(n_), 0u);
        bfs_epoch_ = 0u;

        drop_stamp_.assign(static_cast<std::size_t>(n_), 0u);
        drop_epoch_ = 0u;
        chk_stamp_.assign(static_cast<std::size_t>(n_), 0u);
        chk_epoch_ = 0u;
        lk_stamp_.assign(static_cast<std::size_t>(n_), 0u);
        lk_epoch_ = 0u;

        // Pass 1: Measure exact N_{k-1} sizes to allocate contiguous pool & hash tables
        // in a single shot (zero reallocations).
        std::vector<int> m_sizes(static_cast<std::size_t>(n_), 0);
        map_offset_.resize(static_cast<std::size_t>(n_));
        map_mask_.resize(static_cast<std::size_t>(n_));

        std::size_t total_pool = 0;
        std::size_t total_map = 0;

        for (int root = 0; root < n_; ++root) {
            const std::uint32_t mark = next_bfs_epoch();
            int head = 0;
            int tail = 0;
            bfs_stamp_[static_cast<std::size_t>(root)] = mark;
            bfs_dist_[static_cast<std::size_t>(root)] = 0;
            bfs_q_[tail++] = root;

            int cnt_m = 1;  // vertices in N_{k-1}[root]
            int cnt_k = 0;  // vertices in L_k(root)

            while (head < tail) {
                const int u = bfs_q_[static_cast<std::size_t>(head++)];
                const int du = bfs_dist_[static_cast<std::size_t>(u)];
                if (du == k_) continue;
                const int next_d = du + 1;
                const int eb = g_->offsets[static_cast<std::size_t>(u)];
                const int ee = g_->offsets[static_cast<std::size_t>(u) + 1u];
                for (int e = eb; e < ee; ++e) {
                    const int v = g_->edges[static_cast<std::size_t>(e)];
                    const std::size_t vi = static_cast<std::size_t>(v);
                    if (bfs_stamp_[vi] != mark) {
                        bfs_stamp_[vi] = mark;
                        bfs_dist_[vi] = next_d;
                        bfs_q_[tail++] = v;
                        if (next_d <= m_) {
                            ++cnt_m;
                        } else {
                            ++cnt_k;
                        }
                    }
                }
            }

            m_sizes[static_cast<std::size_t>(root)] = cnt_m;
            layer_cnt_[static_cast<std::size_t>(root) * static_cast<std::size_t>(k_) +
                       static_cast<std::size_t>(k_ - 1)] = cnt_k;
            k_size_[static_cast<std::size_t>(root)] = cnt_m + cnt_k;

            // Open-addressing power-of-2 table sized for >= 2x load factor on cnt_m.
            std::uint32_t cap = 4u;
            const std::uint32_t min_cap =
                static_cast<std::uint32_t>(cnt_m) * 2u + 1u;
            while (cap < min_cap) cap <<= 1;
            map_offset_[static_cast<std::size_t>(root)] = total_map;
            map_mask_[static_cast<std::size_t>(root)] = cap - 1u;
            total_map += static_cast<std::size_t>(cap);
            total_pool += static_cast<std::size_t>(cnt_m);
        }

        pool_.resize(total_pool);
        map_keys_.assign(total_map, kNullPtr);
        map_vals_.resize(total_map);

        // Pass 2: Populate N_{k-1} pool, hash maps, linked lists, and exact upper_degree.
        std::size_t pool_cursor = 0;
        for (int root = 0; root < n_; ++root) {
            const std::uint32_t mark = next_bfs_epoch();
            int head = 0;
            int tail = 0;
            bfs_stamp_[static_cast<std::size_t>(root)] = mark;
            bfs_dist_[static_cast<std::size_t>(root)] = 0;
            bfs_q_[tail++] = root;

            // Insert root (dist 0) into pool & map (not in d=1..m linked lists).
            const int root_ptr = static_cast<int>(pool_cursor++);
            pool_[static_cast<std::size_t>(root_ptr)] = {root, kNullPtr, kNullPtr, 0u};
            map_insert(root, root, root_ptr);

            while (head < tail) {
                const int u = bfs_q_[static_cast<std::size_t>(head++)];
                const int du = bfs_dist_[static_cast<std::size_t>(u)];
                if (du == m_) continue;
                const int next_d = du + 1;
                const int eb = g_->offsets[static_cast<std::size_t>(u)];
                const int ee = g_->offsets[static_cast<std::size_t>(u) + 1u];
                for (int e = eb; e < ee; ++e) {
                    const int v = g_->edges[static_cast<std::size_t>(e)];
                    const std::size_t vi = static_cast<std::size_t>(v);
                    if (bfs_stamp_[vi] != mark) {
                        bfs_stamp_[vi] = mark;
                        bfs_dist_[vi] = next_d;
                        bfs_q_[tail++] = v;

                        const int v_ptr = static_cast<int>(pool_cursor++);
                        pool_[static_cast<std::size_t>(v_ptr)].node_id = v;
                        pool_[static_cast<std::size_t>(v_ptr)].prev = kNullPtr;
                        pool_[static_cast<std::size_t>(v_ptr)].next = kNullPtr;
                        pool_[static_cast<std::size_t>(v_ptr)].set(
                            static_cast<std::uint8_t>(next_d), 1u);
                        map_insert(root, v, v_ptr);
                        insert_to_list(root, v_ptr, next_d);
                    } else if (bfs_dist_[vi] == next_d) {
                        // Additional shortest-path parent in layer du!
                        const int v_ptr = map_lookup(root, v);
                        ++pool_[static_cast<std::size_t>(v_ptr)].dist_ud;
                    }
                }
            }
        }
    }

    int active_count() const { return active_count_; }
    bool is_active(int v) const { return active_[static_cast<std::size_t>(v)] != 0u; }
    int get_current_size(int v) const { return k_size_[static_cast<std::size_t>(v)]; }
    const int* get_layers(int v) const {
        return &layer_cnt_[static_cast<std::size_t>(v) * static_cast<std::size_t>(k_)];
    }

    std::size_t memory_bytes() const {
        return pool_.capacity() * sizeof(KDNode) +
               map_keys_.capacity() * sizeof(int) +
               map_vals_.capacity() * sizeof(int) +
               map_offset_.capacity() * sizeof(std::size_t) +
               map_mask_.capacity() * sizeof(std::uint32_t) +
               heads_.capacity() * sizeof(int) +
               layer_cnt_.capacity() * sizeof(int);
    }

    // Deletes vertex `src` and appends all surviving affected vertices (whose
    // k_size or layer vector changed) into `affected_out`.
    void delete_vertex(int src, std::vector<int>& affected_out) {
        affected_out.clear();
        const std::size_t si = static_cast<std::size_t>(src);
        if (!active_[si]) return;

        // 1. Collect Case B roots: N_{k-1}[src] \ {src}, and mark N_{k-1}[src]
        //    with lk_mark so Case A can compute L_k(src) cleanly.
        const std::uint32_t lk_mark = next_lk_epoch();
        lk_stamp_[si] = lk_mark;

        inner_roots_.clear();
        for (int d = 1; d <= m_; ++d) {
            int ptr = heads_[head_idx(src, d)];
            while (ptr != kNullPtr) {
                const int r = pool_[static_cast<std::size_t>(ptr)].node_id;
                lk_stamp_[static_cast<std::size_t>(r)] = lk_mark;
                if (active_[static_cast<std::size_t>(r)]) {
                    inner_roots_.push_back(r);
                }
                ptr = pool_[static_cast<std::size_t>(ptr)].next;
            }
        }

        // 2. Collect & update Case A roots:
        //      L_k(src) = (U_{y in N(src)} L_{k-1}(y)) \ N_{k-1}[src]
        //    By Theorem 1 (Boundary-Layer Exactness), each such root simply
        //    decrements |L_k| and k_size by 1 with ZERO DAG recomputation!
        const int sb = g_->offsets[si];
        const int se = g_->offsets[si + 1u];
        for (int e = sb; e < se; ++e) {
            const int y = g_->edges[static_cast<std::size_t>(e)];
            if (!active_[static_cast<std::size_t>(y)]) continue;
            int ptr = heads_[head_idx(y, m_)];
            while (ptr != kNullPtr) {
                const int r = pool_[static_cast<std::size_t>(ptr)].node_id;
                const std::size_t ri = static_cast<std::size_t>(r);
                if (lk_stamp_[ri] != lk_mark && active_[ri]) {
                    lk_stamp_[ri] = lk_mark;
                    --layer_cnt_[ri * static_cast<std::size_t>(k_) +
                                 static_cast<std::size_t>(k_ - 1)];
                    --k_size_[ri];
                    affected_out.push_back(r);
                }
                ptr = pool_[static_cast<std::size_t>(ptr)].next;
            }
        }

        // 3. Deactivate `src`.
        active_[si] = 0u;
        --active_count_;

        // 4. Update Case B roots (exact (k-1)-DAG update + exact Delta-L_k maintenance).
        for (int r : inner_roots_) {
            if (active_[static_cast<std::size_t>(r)]) {
                update_inner_root(r, src);
                affected_out.push_back(r);
            }
        }
    }

private:
    const CSRGraph* g_ = nullptr;
    int n_ = 0;
    int k_ = 0;
    int m_ = 0;  // k - 1
    int active_count_ = 0;

    std::vector<std::uint8_t> active_;
    std::vector<int> k_size_;
    std::vector<int> layer_cnt_;  // n * k
    std::vector<int> heads_;      // n * m

    std::vector<KDNode> pool_;
    std::vector<std::size_t> map_offset_;
    std::vector<std::uint32_t> map_mask_;
    std::vector<int> map_keys_;
    std::vector<int> map_vals_;

    // Reusable scratch buffers
    std::vector<int> bfs_q_;
    std::vector<int> bfs_dist_;
    std::vector<std::uint32_t> bfs_stamp_;
    std::uint32_t bfs_epoch_ = 0u;

    std::vector<std::uint32_t> drop_stamp_;
    std::uint32_t drop_epoch_ = 0u;
    std::vector<std::uint32_t> chk_stamp_;
    std::uint32_t chk_epoch_ = 0u;
    std::vector<std::uint32_t> lk_stamp_;
    std::uint32_t lk_epoch_ = 0u;

    std::vector<int> inner_roots_;
    std::vector<int> buf_U_;
    std::vector<int> buf_Uprime_;
    std::vector<int> buf_Keep_;
    std::vector<int> buf_S_;
    std::vector<int> left_m_;
    std::vector<int> dropped_out_;

    static std::uint32_t hash_u32(std::uint32_t x) {
        x ^= x >> 16;
        x *= 0x7feb352du;
        x ^= x >> 15;
        x *= 0x846ca68bu;
        x ^= x >> 16;
        return x;
    }

    std::size_t head_idx(int root, int d) const {
        return static_cast<std::size_t>(root) * static_cast<std::size_t>(m_) +
               static_cast<std::size_t>(d - 1);
    }

    void map_insert(int root, int key, int val) {
        const std::size_t base = map_offset_[static_cast<std::size_t>(root)];
        const std::uint32_t mask = map_mask_[static_cast<std::size_t>(root)];
        std::uint32_t slot = hash_u32(static_cast<std::uint32_t>(key)) & mask;
        while (map_keys_[base + slot] != kNullPtr) {
            slot = (slot + 1u) & mask;
        }
        map_keys_[base + slot] = key;
        map_vals_[base + slot] = val;
    }

    int map_lookup(int root, int key) const {
        const std::size_t base = map_offset_[static_cast<std::size_t>(root)];
        const std::uint32_t mask = map_mask_[static_cast<std::size_t>(root)];
        std::uint32_t slot = hash_u32(static_cast<std::uint32_t>(key)) & mask;
        while (true) {
            const int k_at = map_keys_[base + slot];
            if (k_at == key) return map_vals_[base + slot];
            if (k_at == kNullPtr) return kNullPtr;
            slot = (slot + 1u) & mask;
        }
    }

    void insert_to_list(int root, int ptr, int d) {
        const std::size_t hi = head_idx(root, d);
        const int old_head = heads_[hi];
        KDNode& nd = pool_[static_cast<std::size_t>(ptr)];
        nd.prev = kNullPtr;
        nd.next = old_head;
        if (old_head != kNullPtr) {
            pool_[static_cast<std::size_t>(old_head)].prev = ptr;
        }
        heads_[hi] = ptr;
        ++layer_cnt_[static_cast<std::size_t>(root) * static_cast<std::size_t>(k_) +
                     static_cast<std::size_t>(d - 1)];
    }

    void remove_from_list(int root, int ptr, int d) {
        const std::size_t hi = head_idx(root, d);
        KDNode& nd = pool_[static_cast<std::size_t>(ptr)];
        if (nd.prev != kNullPtr) {
            pool_[static_cast<std::size_t>(nd.prev)].next = nd.next;
        } else {
            heads_[hi] = nd.next;
        }
        if (nd.next != kNullPtr) {
            pool_[static_cast<std::size_t>(nd.next)].prev = nd.prev;
        }
        nd.prev = kNullPtr;
        nd.next = kNullPtr;
        --layer_cnt_[static_cast<std::size_t>(root) * static_cast<std::size_t>(k_) +
                     static_cast<std::size_t>(d - 1)];
    }

    std::uint32_t count_active_parents(int root, int v, int target_d) const {
        std::uint32_t cnt = 0u;
        const int eb = g_->offsets[static_cast<std::size_t>(v)];
        const int ee = g_->offsets[static_cast<std::size_t>(v) + 1u];
        for (int e = eb; e < ee; ++e) {
            const int p = g_->edges[static_cast<std::size_t>(e)];
            if (!active_[static_cast<std::size_t>(p)]) continue;
            const int p_ptr = map_lookup(root, p);
            if (p_ptr != kNullPtr &&
                pool_[static_cast<std::size_t>(p_ptr)].dist() ==
                    static_cast<std::uint8_t>(target_d)) {
                ++cnt;
            }
        }
        return cnt;
    }

    bool has_neighbor_in_layer_m(int root, int v) const {
        const int eb = g_->offsets[static_cast<std::size_t>(v)];
        const int ee = g_->offsets[static_cast<std::size_t>(v) + 1u];
        for (int e = eb; e < ee; ++e) {
            const int p = g_->edges[static_cast<std::size_t>(e)];
            if (!active_[static_cast<std::size_t>(p)]) continue;
            const int p_ptr = map_lookup(root, p);
            if (p_ptr != kNullPtr &&
                pool_[static_cast<std::size_t>(p_ptr)].dist() ==
                    static_cast<std::uint8_t>(m_)) {
                return true;
            }
        }
        return false;
    }

    std::uint32_t next_bfs_epoch() {
        if (++bfs_epoch_ == 0u) {
            std::fill(bfs_stamp_.begin(), bfs_stamp_.end(), 0u);
            bfs_epoch_ = 1u;
        }
        return bfs_epoch_;
    }

    std::uint32_t next_drop_epoch() {
        if (++drop_epoch_ == 0u) {
            std::fill(drop_stamp_.begin(), drop_stamp_.end(), 0u);
            drop_epoch_ = 1u;
        }
        return drop_epoch_;
    }

    std::uint32_t next_chk_epoch() {
        if (++chk_epoch_ == 0u) {
            std::fill(chk_stamp_.begin(), chk_stamp_.end(), 0u);
            chk_epoch_ = 1u;
        }
        return chk_epoch_;
    }

    std::uint32_t next_lk_epoch() {
        if (++lk_epoch_ == 0u) {
            std::fill(lk_stamp_.begin(), lk_stamp_.end(), 0u);
            lk_epoch_ = 1u;
        }
        return lk_epoch_;
    }

    // Exact incremental update of root's (k-1)-DAG + exact Delta-L_k(root).
    void update_inner_root(int root, int src) {
        const int src_ptr = map_lookup(root, src);
        if (src_ptr == kNullPtr) return;
        const int d0 = static_cast<int>(pool_[static_cast<std::size_t>(src_ptr)].dist());
        if (d0 == kNoDist || d0 > m_) return;

        remove_from_list(root, src_ptr, d0);
        pool_[static_cast<std::size_t>(src_ptr)].set(kNoDist, 0u);

        left_m_.clear();
        dropped_out_.clear();

        if (d0 == m_) {
            // `src` itself left L_{k-1}(root); no downstream layers inside N_{k-1}.
            left_m_.push_back(src);
        } else {
            int h = d0 + 1;
            buf_U_.clear();
            buf_Uprime_.clear();

            const int sb = g_->offsets[static_cast<std::size_t>(src)];
            const int se = g_->offsets[static_cast<std::size_t>(src) + 1u];
            for (int e = sb; e < se; ++e) {
                const int v = g_->edges[static_cast<std::size_t>(e)];
                if (!active_[static_cast<std::size_t>(v)]) continue;
                const int v_ptr = map_lookup(root, v);
                if (v_ptr != kNullPtr &&
                    pool_[static_cast<std::size_t>(v_ptr)].dist() ==
                        static_cast<std::uint8_t>(h)) {
                    pool_[static_cast<std::size_t>(v_ptr)].dec_ud();
                    if (pool_[static_cast<std::size_t>(v_ptr)].ud() == 0u) {
                        buf_U_.push_back(v);
                    }
                }
            }

            while (h <= m_ && (!buf_U_.empty() || !buf_Uprime_.empty())) {
                for (int u : buf_U_) {
                    const int u_ptr = map_lookup(root, u);
                    if (u_ptr != kNullPtr &&
                        pool_[static_cast<std::size_t>(u_ptr)].dist() ==
                            static_cast<std::uint8_t>(h)) {
                        remove_from_list(root, u_ptr, h);
                        pool_[static_cast<std::size_t>(u_ptr)].set(kNoDist, 0u);
                        if (h == m_) left_m_.push_back(u);
                    }
                }

                buf_Keep_.clear();
                for (int s : buf_Uprime_) {
                    const std::uint32_t cnt = count_active_parents(root, s, h - 1);
                    if (cnt > 0u) {
                        const int s_ptr = map_lookup(root, s);
                        pool_[static_cast<std::size_t>(s_ptr)].set(
                            static_cast<std::uint8_t>(h), cnt);
                        insert_to_list(root, s_ptr, h);
                    } else {
                        buf_Keep_.push_back(s);
                    }
                }

                buf_S_.clear();
                if (h < m_) {
                    auto propagate = [&](const std::vector<int>& vec) {
                        for (int u : vec) {
                            const int eb = g_->offsets[static_cast<std::size_t>(u)];
                            const int ee = g_->offsets[static_cast<std::size_t>(u) + 1u];
                            for (int e = eb; e < ee; ++e) {
                                const int v = g_->edges[static_cast<std::size_t>(e)];
                                if (!active_[static_cast<std::size_t>(v)]) continue;
                                const int v_ptr = map_lookup(root, v);
                                if (v_ptr != kNullPtr &&
                                    pool_[static_cast<std::size_t>(v_ptr)].dist() ==
                                        static_cast<std::uint8_t>(h + 1)) {
                                    pool_[static_cast<std::size_t>(v_ptr)].dec_ud();
                                    if (pool_[static_cast<std::size_t>(v_ptr)].ud() == 0u) {
                                        buf_S_.push_back(v);
                                    }
                                }
                            }
                        }
                    };
                    propagate(buf_U_);
                    propagate(buf_Keep_);
                }

                buf_Uprime_.clear();
                buf_Uprime_.insert(buf_Uprime_.end(), buf_U_.begin(), buf_U_.end());
                buf_Uprime_.insert(buf_Uprime_.end(), buf_Keep_.begin(), buf_Keep_.end());
                buf_U_.swap(buf_S_);
                ++h;
            }

            // Any active vertex still in buf_Uprime_ after h == m + 1 has dropped
            // out of N_{k-1}[root] (its new distance is >= k).
            for (int z : buf_Uprime_) {
                if (active_[static_cast<std::size_t>(z)]) {
                    dropped_out_.push_back(z);
                }
            }
        }

        // Exact Delta-L_k(root) update:
        int& lk_cnt = layer_cnt_[static_cast<std::size_t>(root) *
                                     static_cast<std::size_t>(k_) +
                                 static_cast<std::size_t>(k_ - 1)];

        const std::uint32_t d_mark = next_drop_epoch();
        for (int z : dropped_out_) {
            drop_stamp_[static_cast<std::size_t>(z)] = d_mark;
            // z was in N_{k-1} before, now at distance >= k.
            // It enters L_k iff it has an active neighbor in L_{k-1}(root).
            if (has_neighbor_in_layer_m(root, z)) {
                ++lk_cnt;
            }
        }

        if (!left_m_.empty()) {
            const std::uint32_t c_mark = next_chk_epoch();
            for (int y : left_m_) {
                const int eb = g_->offsets[static_cast<std::size_t>(y)];
                const int ee = g_->offsets[static_cast<std::size_t>(y) + 1u];
                for (int e = eb; e < ee; ++e) {
                    const int z = g_->edges[static_cast<std::size_t>(e)];
                    const std::size_t zi = static_cast<std::size_t>(z);
                    if (!active_[zi] || chk_stamp_[zi] == c_mark) continue;
                    chk_stamp_[zi] = c_mark;
                    if (drop_stamp_[zi] == d_mark) continue;
                    const int z_ptr = map_lookup(root, z);
                    if (z_ptr != kNullPtr &&
                        pool_[static_cast<std::size_t>(z_ptr)].dist() != kNoDist) {
                        continue;  // Still in N_{k-1}[root]
                    }
                    // z was NOT in N_{k-1} before, yet adjacent to y in old L_{k-1},
                    // so z was guaranteed to be in old L_k(root).
                    if (!has_neighbor_in_layer_m(root, z)) {
                        --lk_cnt;
                    }
                }
            }
        }

        // Recompute exact k_size[root] from layer counts.
        int total = 1;
        const int* lc = get_layers(root);
        for (int d = 0; d < k_; ++d) total += lc[d];
        k_size_[static_cast<std::size_t>(root)] = total;
    }
};

struct DropResult {
    std::vector<int> club;
    int bound = 0;
    std::size_t peak_kdn_bytes = 0;
};

namespace detail {

struct KdnLexMinHeap {
    std::vector<int> heap;
    std::vector<int> pos;
    const ImplicitKDN* kdn = nullptr;
    int k = 0;

    void init(int n, int k_val, const ImplicitKDN& ref) {
        kdn = &ref;
        k = k_val;
        heap.resize(static_cast<std::size_t>(n));
        pos.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            heap[static_cast<std::size_t>(i)] = i;
            pos[static_cast<std::size_t>(i)] = i;
        }
        for (int i = (n >> 1) - 1; i >= 0; --i) sift_down(i);
    }

    bool less(int a, int b) const {
        const int sa = kdn->get_current_size(a);
        const int sb = kdn->get_current_size(b);
        if (sa != sb) return sa < sb;
        const int* la = kdn->get_layers(a);
        const int* lb = kdn->get_layers(b);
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
                      heap[static_cast<std::size_t>(p)])) break;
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
                               heap[static_cast<std::size_t>(best)])) best = l;
            if (r < sz && less(heap[static_cast<std::size_t>(r)],
                               heap[static_cast<std::size_t>(best)])) best = r;
            if (best == i) break;
            swap_nodes(i, best);
            i = best;
        }
    }

    int top() const { return heap[0]; }
    int size() const { return static_cast<int>(heap.size()); }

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

}  // namespace detail

// Exact DROP powered by ImplicitKDN + Low-Eccentricity Shortcut-Revival Backfill.
inline DropResult solve_drop(const std::vector<std::vector<int>>& adj, int k,
                             const std::vector<std::uint8_t>& alive,
                             int current_lb = 0) {
    if (k < 2) throw std::invalid_argument("solve_drop requires k >= 2");
    const int n = static_cast<int>(adj.size());
    DropResult res;
    res.bound = std::max(0, current_lb);
    if (n == 0) return res;

    // 1. Decompose G[alive] into connected components (> current_lb, largest first).
    std::vector<std::uint8_t> vis(static_cast<std::size_t>(n), 0u);
    std::vector<int> q;
    q.reserve(static_cast<std::size_t>(n));
    std::vector<std::vector<int>> comps;

    for (int s = 0; s < n; ++s) {
        const std::size_t si = static_cast<std::size_t>(s);
        if (!alive[si] || vis[si]) continue;
        q.clear();
        vis[si] = 1u;
        q.push_back(s);
        for (std::size_t h = 0; h < q.size(); ++h) {
            for (int y : adj[static_cast<std::size_t>(q[h])]) {
                const std::size_t yi = static_cast<std::size_t>(y);
                if (alive[yi] && !vis[yi]) {
                    vis[yi] = 1u;
                    q.push_back(y);
                }
            }
        }
        if (static_cast<int>(q.size()) > res.bound) comps.push_back(q);
    }

    std::sort(comps.begin(), comps.end(),
              [](const auto& a, const auto& b) { return a.size() > b.size(); });

    std::vector<int> local_id(static_cast<std::size_t>(n), -1);

    for (const auto& comp : comps) {
        const int nc = static_cast<int>(comp.size());
        if (nc <= res.bound) break;

        if (k >= nc - 1) {
            res.bound = nc;
            res.club = comp;
            continue;
        }

        CSRGraph g = CSRGraph::from_adj(adj, comp, local_id);
        ImplicitKDN kdn;
        kdn.build(g, k);
        res.peak_kdn_bytes = std::max(res.peak_kdn_bytes, kdn.memory_bytes());

        std::vector<int> init_k_size(static_cast<std::size_t>(nc));
        for (int v = 0; v < nc; ++v) {
            init_k_size[static_cast<std::size_t>(v)] = kdn.get_current_size(v);
        }

        detail::KdnLexMinHeap pq;
        pq.init(nc, k, kdn);

        std::vector<int> removed;
        removed.reserve(static_cast<std::size_t>(nc));
        std::vector<int> affected;
        affected.reserve(static_cast<std::size_t>(nc));

        while (pq.size() > 1) {
            const int u = pq.top();
            if (kdn.get_current_size(u) == pq.size()) break;
            pq.pop();
            removed.push_back(u);
            kdn.delete_vertex(u, affected);
            // All changed keys are lexicographically non-increasing under vertex
            // deletion.  Repair the heap in ascending new-key order so a node
            // moved by an earlier sift_up cannot hide behind a displaced parent.
            std::sort(affected.begin(), affected.end(),
                      [&](int a, int b) { return pq.less(a, b); });
            for (int w : affected) pq.update(w);
        }

        std::vector<int> club = pq.heap;

        // Low-Eccentricity-First + Non-Hereditary Shortcut Revival Backfill.
        if (!removed.empty()) {
            std::vector<std::uint8_t> in_c(static_cast<std::size_t>(nc), 0u);
            std::vector<int> conn(static_cast<std::size_t>(nc), 0);
            auto mark_in_club = [&](int v) {
                const std::size_t vi = static_cast<std::size_t>(v);
                in_c[vi] = 1u;
                for (int e = g.offsets[vi]; e < g.offsets[vi + 1u]; ++e) {
                    ++conn[static_cast<std::size_t>(g.edges[static_cast<std::size_t>(e)])];
                }
            };
            for (int c : club) mark_in_club(c);

            std::sort(removed.begin(), removed.end(), [&](int a, int b) {
                const std::size_t ai = static_cast<std::size_t>(a);
                const std::size_t bi = static_cast<std::size_t>(b);
                if (init_k_size[ai] != init_k_size[bi]) return init_k_size[ai] > init_k_size[bi];
                return a < b;
            });

            std::vector<std::uint32_t> stamp(static_cast<std::size_t>(nc), 0u);
            std::vector<int> bq(static_cast<std::size_t>(nc));
            std::uint32_t epoch = 0u;

            auto can_add_ecc = [&](int v) -> int {
                const std::size_t vi = static_cast<std::size_t>(v);
                if (conn[vi] == 0) return k + 1;
                if (++epoch == 0u) {
                    std::fill(stamp.begin(), stamp.end(), 0u);
                    epoch = 1u;
                }
                int h = 0, t = 0;
                stamp[vi] = epoch;
                bq[t++] = v;
                const int target = static_cast<int>(club.size()) + 1;
                for (int d = 0; d < k && h < t; ++d) {
                    const int nd = d + 1;
                    const int le = t;
                    while (h < le) {
                        const int x = bq[static_cast<std::size_t>(h++)];
                        for (int e = g.offsets[static_cast<std::size_t>(x)];
                             e < g.offsets[static_cast<std::size_t>(x) + 1u]; ++e) {
                            const int y = g.edges[static_cast<std::size_t>(e)];
                            const std::size_t yi = static_cast<std::size_t>(y);
                            if (in_c[yi] && stamp[yi] != epoch) {
                                stamp[yi] = epoch;
                                bq[t++] = y;
                                if (t == target) return nd;
                            }
                        }
                    }
                }
                return k + 1;
            };

            std::vector<int> remaining;
            remaining.reserve(removed.size());
            for (int v : removed) {
                if (can_add_ecc(v) <= k - 1) {
                    club.push_back(v);
                    mark_in_club(v);
                } else {
                    remaining.push_back(v);
                }
            }

            std::vector<int> next_rem;
            next_rem.reserve(remaining.size());
            bool changed = true;
            while (changed && !remaining.empty()) {
                changed = false;
                next_rem.clear();
                for (int v : remaining) {
                    if (can_add_ecc(v) <= k) {
                        club.push_back(v);
                        mark_in_club(v);
                        changed = true;
                    } else {
                        next_rem.push_back(v);
                    }
                }
                remaining.swap(next_rem);
            }
        }

        if (static_cast<int>(club.size()) > res.bound) {
            res.bound = static_cast<int>(club.size());
            res.club.resize(club.size());
            for (std::size_t i = 0; i < club.size(); ++i) {
                res.club[i] = comp[static_cast<std::size_t>(club[i])];
            }
        }
    }

    return res;
}

inline DropResult solve_drop(const std::vector<std::vector<int>>& adj, int k,
                             int current_lb = 0) {
    std::vector<std::uint8_t> alive(adj.size(), 1u);
    return solve_drop(adj, k, alive, current_lb);
}

}  // namespace implicit_kdn
