#pragma once

// Bit-Parallel (k-1)-Implicit Boundary-Layer KDN (BitImplicitKDN) + Exact DROP
// for the Maximum k-Club Problem (arbitrary k >= 2).
//
// Core Algorithmic Design:
//   1. Implicit Boundary Layer (Omit L_k from storage):
//      Stores ONLY bitsets for L_1, ..., L_{k-1} (where L_1 IS the active
//      adjacency bitset, so k - 1 bitsets per vertex total: 1 at k=2, 2 at k=3,
//      3 at k=4). Completely eliminates KDNode pools, linked lists, upper_degree
//      counters, and per-root hash tables (~16x-65x lower memory than pointer KDN,
//      and strictly less memory than full-k BitKDN by omitting L_k).
//   2. Direction-Optimizing Bit-Parallel Build (Zero Magic Numbers):
//      At each BFS layer d, compares exact `frontier_cnt` vs `unvisited_cnt`
//      to choose Push (word-level OR of adj[x]) vs Pull (early-exit word AND
//      `(adj[u] & frontier) != 0`), accelerating dense/high-k construction.
//   3. Three-Zone Exact Deletion Update:
//      * Zone 1 (r in L_k(src)):
//          L_k(src) = (U_{y in N(src)} L_{k-1}(y)) \ N_{k-1}[src]
//          Exact O(1) decrement: --L_k[r]; --k_size[r]; (zero bitset writes).
//      * Zone 2 (r in L_{k-1}(src)):
//          L_1..L_{k-2} are invariant; L_{k-1} only clears `src`.
//          Exact Delta-L_k checks only z in N(src) \ N_{k-1}[r] via word-level
//          `(adj[z] & L_{k-1}(r)) == 0`. Zero BFS.
//      * Zone 3 (r in N_{k-2}[src], distance d0 <= k - 2):
//          Monotonic Delta-Propagation Repair starting at d = d0 + 1:
//          tracks only `changed_prev` (vertices leaving L_{d-1}) and `pending`
//          (vertices displaced from < d), with immediate early-exit once both
//          are empty, followed by exact Delta-L_k update.
//   4. Exact DROP + Low-Eccentricity Shortcut-Revival Backfill:
//      Exact [k_size, |L_1|, ..., |L_k|] lexicographic peeling followed by
//      two-stage backfill (ecc <= k - 1 first, then iterative ecc <= k revival).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace implicit_kdn_bit {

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
    void build(const CSRGraph& graph, int k_val) {
        if (k_val < 2 || k_val > 250) {
            throw std::invalid_argument("ImplicitKDN requires 2 <= k <= 250");
        }
        n_ = graph.n;
        k_ = k_val;
        m_ = k_val - 1;  // Explicit stored layers: d = 1..m_ (d=1 is active adj).
        w_ = (static_cast<std::size_t>(n_) + 63u) >> 6;
        active_count_ = n_;

        active_.assign(static_cast<std::size_t>(n_), 1u);
        active_bits_.assign(w_, ~0ULL);
        if (w_ > 0 && (n_ & 63) != 0) {
            active_bits_[w_ - 1u] = (1ULL << (n_ & 63)) - 1ULL;
        }

        k_size_.assign(static_cast<std::size_t>(n_), 0);
        layer_cnt_.assign(
            static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_), 0);

        // layers_[d - 1] stores layer d (1 <= d <= m_) for all roots: n_ * w_ words.
        layers_.resize(static_cast<std::size_t>(m_));
        for (int d = 0; d < m_; ++d) {
            layers_[static_cast<std::size_t>(d)].assign(
                static_cast<std::size_t>(n_) * w_, 0ULL);
        }

        // Populate layer 1 (active adjacency bitset).
        for (int u = 0; u < n_; ++u) {
            std::uint64_t* adj_u = layer_ptr(1, u);
            const int eb = graph.offsets[static_cast<std::size_t>(u)];
            const int ee = graph.offsets[static_cast<std::size_t>(u) + 1u];
            int deg_u = 0;
            for (int e = eb; e < ee; ++e) {
                const int v = graph.edges[static_cast<std::size_t>(e)];
                adj_u[static_cast<std::size_t>(v) >> 6] |= (1ULL << (v & 63));
                ++deg_u;
            }
            layer_cnt_[static_cast<std::size_t>(u) * static_cast<std::size_t>(k_)] = deg_u;
        }

        // Reusable scratch bitsets (~few KB total, L1-resident).
        scratch_vis_.assign(w_, 0ULL);
        scratch_tmp_.assign(w_, 0ULL);
        scratch_lk_.assign(w_, 0ULL);
        scratch_src_adj_.assign(w_, 0ULL);
        scratch_src_nkm1_.assign(w_, 0ULL);

        src_nbrs_.reserve(static_cast<std::size_t>(n_));
        src_inner_roots_.reserve(static_cast<std::size_t>(n_));
        src_inner_dists_.reserve(static_cast<std::size_t>(n_));
        changed_prev_.reserve(static_cast<std::size_t>(n_));
        left_d_.reserve(static_cast<std::size_t>(n_));
        pending_.reserve(static_cast<std::size_t>(n_));
        next_pending_.reserve(static_cast<std::size_t>(n_));

        // Direction-optimizing bit-parallel BFS build for every root r.
        for (int r = 0; r < n_; ++r) {
            std::fill(scratch_vis_.begin(), scratch_vis_.end(), 0ULL);
            scratch_vis_[static_cast<std::size_t>(r) >> 6] |= (1ULL << (r & 63));

            const std::uint64_t* l1 = layer_ptr(1, r);
            for (std::size_t wi = 0; wi < w_; ++wi) {
                scratch_vis_[wi] |= l1[wi];
            }

            int* lc = &layer_cnt_[static_cast<std::size_t>(r) * static_cast<std::size_t>(k_)];
            int frontier_cnt = lc[0];
            int visited_cnt = 1 + frontier_cnt;

            // Build explicit layers d = 2 .. m_ (= k - 1).
            for (int d = 2; d <= m_; ++d) {
                if (frontier_cnt == 0 || visited_cnt == n_) {
                    lc[d - 1] = 0;
                    frontier_cnt = 0;
                    continue;
                }
                const std::uint64_t* prev = layer_ptr(d - 1, r);
                std::uint64_t* cur = layer_ptr(d, r);
                const int unvisited_cnt = n_ - visited_cnt;
                int cnt = 0;

                if (frontier_cnt <= unvisited_cnt) {
                    // Push: OR adj[x] for x in frontier, then mask ~visited.
                    or_neighbors_of_set(prev, cur);
                    for (std::size_t wi = 0; wi < w_; ++wi) {
                        const std::uint64_t nw = cur[wi] & ~scratch_vis_[wi];
                        cur[wi] = nw;
                        scratch_vis_[wi] |= nw;
                        cnt += popcount64(nw);
                    }
                } else {
                    // Pull: check unvisited u against frontier via early-exit AND.
                    for (std::size_t wi = 0; wi < w_; ++wi) {
                        std::uint64_t unvis = active_bits_[wi] & ~scratch_vis_[wi];
                        std::uint64_t nw = 0ULL;
                        while (unvis) {
                            const unsigned b = ctz64(unvis);
                            unvis &= unvis - 1ULL;
                            const int u = static_cast<int>((wi << 6) + b);
                            if (has_intersection(layer_ptr(1, u), prev)) {
                                nw |= (1ULL << b);
                                ++cnt;
                            }
                        }
                        cur[wi] = nw;
                        scratch_vis_[wi] |= nw;
                    }
                }

                lc[d - 1] = cnt;
                frontier_cnt = cnt;
                visited_cnt += cnt;
            }

            // Compute implicit layer L_k(r) count (NOT stored).
            int lk_cnt = 0;
            const int unvisited_cnt = n_ - visited_cnt;
            if (frontier_cnt > 0 && unvisited_cnt > 0) {
                const std::uint64_t* lm = layer_ptr(m_, r);
                if (frontier_cnt <= unvisited_cnt) {
                    std::fill(scratch_tmp_.begin(), scratch_tmp_.end(), 0ULL);
                    or_neighbors_of_set(lm, scratch_tmp_.data());
                    for (std::size_t wi = 0; wi < w_; ++wi) {
                        lk_cnt += popcount64(scratch_tmp_[wi] & ~scratch_vis_[wi]);
                    }
                } else {
                    for (std::size_t wi = 0; wi < w_; ++wi) {
                        std::uint64_t unvis = active_bits_[wi] & ~scratch_vis_[wi];
                        while (unvis) {
                            const int u = static_cast<int>((wi << 6) + ctz64(unvis));
                            unvis &= unvis - 1ULL;
                            if (has_intersection(layer_ptr(1, u), lm)) {
                                ++lk_cnt;
                            }
                        }
                    }
                }
            }

            lc[k_ - 1] = lk_cnt;
            k_size_[static_cast<std::size_t>(r)] = visited_cnt + lk_cnt;
        }
    }

    int get_current_size(int u) const {
        return k_size_[static_cast<std::size_t>(u)];
    }

    // Returns pointer to exact [|L_1(u)|, |L_2(u)|, ..., |L_k(u)|].
    const int* get_layers(int u) const {
        return &layer_cnt_[static_cast<std::size_t>(u) * static_cast<std::size_t>(k_)];
    }

    bool is_active(int u) const {
        return active_[static_cast<std::size_t>(u)] != 0u;
    }

    int active_count() const { return active_count_; }

    std::size_t memory_bytes() const {
        std::size_t bytes = 0;
        for (const auto& lv : layers_) {
            bytes += lv.capacity() * sizeof(std::uint64_t);
        }
        bytes += k_size_.capacity() * sizeof(int);
        bytes += layer_cnt_.capacity() * sizeof(int);
        bytes += active_.capacity() * sizeof(std::uint8_t);
        bytes += active_bits_.capacity() * sizeof(std::uint64_t);
        bytes += (scratch_vis_.capacity() + scratch_tmp_.capacity() +
                  scratch_lk_.capacity() + scratch_src_adj_.capacity() +
                  scratch_src_nkm1_.capacity()) * sizeof(std::uint64_t);
        return bytes;
    }

    // Exact incremental deletion of `src`.
    // Appends all surviving vertices whose (k_size, L_1..L_k) changed into `affected`.
    void delete_vertex(int src, std::vector<int>& affected) {
        affected.clear();
        const std::size_t si = static_cast<std::size_t>(src);
        if (!active_[si]) return;

        // 1. Snapshot src's active adjacency bitset and N_{k-1}[src] BEFORE modifying adj.
        const std::uint64_t* src_l1 = layer_ptr(1, src);
        std::copy(src_l1, src_l1 + w_, scratch_src_adj_.begin());

        std::fill(scratch_src_nkm1_.begin(), scratch_src_nkm1_.end(), 0ULL);
        scratch_src_nkm1_[si >> 6] |= (1ULL << (src & 63));
        src_inner_roots_.clear();
        src_inner_dists_.clear();
        src_nbrs_.clear();

        for (int d = 1; d <= m_; ++d) {
            const std::uint64_t* ld = layer_ptr(d, src);
            for (std::size_t wi = 0; wi < w_; ++wi) {
                std::uint64_t bits = ld[wi];
                scratch_src_nkm1_[wi] |= bits;
                while (bits) {
                    const int v = static_cast<int>((wi << 6) + ctz64(bits));
                    bits &= bits - 1ULL;
                    src_inner_roots_.push_back(v);
                    src_inner_dists_.push_back(d);
                    if (d == 1) src_nbrs_.push_back(v);
                }
            }
        }

        // 2. Compute exact L_k(src) = (U_{y in N(src)} L_{k-1}(y)) \ N_{k-1}[src].
        std::fill(scratch_lk_.begin(), scratch_lk_.end(), 0ULL);
        for (int y : src_nbrs_) {
            const std::uint64_t* ym = layer_ptr(m_, y);
            for (std::size_t wi = 0; wi < w_; ++wi) {
                scratch_lk_[wi] |= ym[wi];
            }
        }
        for (std::size_t wi = 0; wi < w_; ++wi) {
            scratch_lk_[wi] &= ~scratch_src_nkm1_[wi];
        }

        // 3. Remove `src` from G: deactivate and clear `src` from all neighbors' adj bitsets.
        active_[si] = 0u;
        --active_count_;
        k_size_[si] = 0;
        const std::size_t s_word = si >> 6;
        const std::uint64_t s_clear = ~(1ULL << (src & 63));
        active_bits_[s_word] &= s_clear;
        for (int y : src_nbrs_) {
            layer_ptr(1, y)[s_word] &= s_clear;
        }
        std::fill(layer_ptr(1, src), layer_ptr(1, src) + w_, 0ULL);

        // 4. Zone 1: r in L_k(src) -> exact O(1) decrement, zero bitset writes!
        for (std::size_t wi = 0; wi < w_; ++wi) {
            std::uint64_t bits = scratch_lk_[wi];
            while (bits) {
                const int r = static_cast<int>((wi << 6) + ctz64(bits));
                bits &= bits - 1ULL;
                const std::size_t ri = static_cast<std::size_t>(r);
                --layer_cnt_[ri * static_cast<std::size_t>(k_) + static_cast<std::size_t>(k_ - 1)];
                --k_size_[ri];
                affected.push_back(r);
            }
        }

        // 5. Zone 2 (d0 == m_) & Zone 3 (d0 < m_): r in N_{k-1}[src].
        const std::size_t num_inner = src_inner_roots_.size();
        for (std::size_t idx = 0; idx < num_inner; ++idx) {
            const int r = src_inner_roots_[idx];
            const int d0 = src_inner_dists_[idx];
            update_inner_root(r, src, d0, s_word, s_clear);
            affected.push_back(r);
        }
    }

private:
    int n_ = 0;
    int k_ = 0;
    int m_ = 0;
    std::size_t w_ = 0;
    int active_count_ = 0;

    std::vector<std::uint8_t> active_;
    std::vector<std::uint64_t> active_bits_;
    std::vector<int> k_size_;
    std::vector<int> layer_cnt_;
    std::vector<std::vector<std::uint64_t>> layers_;

    // Reusable scratch buffers.
    std::vector<std::uint64_t> scratch_vis_;
    std::vector<std::uint64_t> scratch_tmp_;
    std::vector<std::uint64_t> scratch_lk_;
    std::vector<std::uint64_t> scratch_src_adj_;
    std::vector<std::uint64_t> scratch_src_nkm1_;

    std::vector<int> src_nbrs_;
    std::vector<int> src_inner_roots_;
    std::vector<int> src_inner_dists_;
    std::vector<int> changed_prev_;
    std::vector<int> left_d_;
    std::vector<int> pending_;
    std::vector<int> next_pending_;

    static inline int popcount64(std::uint64_t x) {
        return __builtin_popcountll(x);
    }

    static inline unsigned ctz64(std::uint64_t x) {
        return static_cast<unsigned>(__builtin_ctzll(x));
    }

    inline std::uint64_t* layer_ptr(int d, int root) {
        return layers_[static_cast<std::size_t>(d - 1)].data() +
               static_cast<std::size_t>(root) * w_;
    }

    inline const std::uint64_t* layer_ptr(int d, int root) const {
        return layers_[static_cast<std::size_t>(d - 1)].data() +
               static_cast<std::size_t>(root) * w_;
    }

    inline bool has_intersection(const std::uint64_t* a, const std::uint64_t* b) const {
        for (std::size_t wi = 0; wi < w_; ++wi) {
            if (a[wi] & b[wi]) return true;
        }
        return false;
    }

    inline void or_neighbors_of_set(const std::uint64_t* set_bits,
                                    std::uint64_t* out_bits) const {
        for (std::size_t wi = 0; wi < w_; ++wi) {
            std::uint64_t bits = set_bits[wi];
            while (bits) {
                const int x = static_cast<int>((wi << 6) + ctz64(bits));
                bits &= bits - 1ULL;
                const std::uint64_t* adj_x = layer_ptr(1, x);
                for (std::size_t wj = 0; wj < w_; ++wj) {
                    out_bits[wj] |= adj_x[wj];
                }
            }
        }
    }

    void update_inner_root(int r, int src, int d0,
                           std::size_t s_word, std::uint64_t s_clear) {
        const std::size_t ri = static_cast<std::size_t>(r);
        int* lc = &layer_cnt_[ri * static_cast<std::size_t>(k_)];

        // Remove `src` from L_{d0}(r) (for d0 == 1, already cleared in Step 3).
        if (d0 >= 2) {
            layer_ptr(d0, r)[s_word] &= s_clear;
        }
        --lc[d0 - 1];

        // Zone 2 fast path: d0 == m_ (= k - 1).
        // L_1..L_{k-2} are invariant; L_{k-1} only lost `src`.
        // Only z in old_adj[src] \ N_{k-1}[r] can leave L_k(r).
        if (d0 == m_) {
            const std::uint64_t* lm = layer_ptr(m_, r);
            int& lk_cnt = lc[k_ - 1];
            for (std::size_t wi = 0; wi < w_; ++wi) {
                std::uint64_t mask = scratch_src_adj_[wi];
                if (!mask) {
                    scratch_tmp_[wi] = 0ULL;
                    continue;
                }
                for (int d = 1; d <= m_; ++d) {
                    mask &= ~layer_ptr(d, r)[wi];
                }
                scratch_tmp_[wi] = mask;
            }
            scratch_tmp_[ri >> 6] &= ~(1ULL << (r & 63));

            for (std::size_t wi = 0; wi < w_; ++wi) {
                std::uint64_t bits = scratch_tmp_[wi];
                while (bits) {
                    const int z = static_cast<int>((wi << 6) + ctz64(bits));
                    bits &= bits - 1ULL;
                    if (!has_intersection(layer_ptr(1, z), lm)) {
                        --lk_cnt;
                    }
                }
            }

            int total = 1;
            for (int d = 0; d < k_; ++d) total += lc[d];
            k_size_[ri] = total;
            return;
        }

        // Zone 3: d0 <= m_ - 1 (<= k - 2).
        // Monotonic Delta-Propagation Repair for d = d0 + 1 .. m_.
        changed_prev_.clear();
        changed_prev_.push_back(src);
        pending_.clear();

        for (int d = d0 + 1; d <= m_; ++d) {
            if (changed_prev_.empty() && pending_.empty()) break;

            const std::uint64_t* prev_layer = layer_ptr(d - 1, r);
            std::uint64_t* cur_layer = layer_ptr(d, r);

            // A. Vertices leaving L_d(r): only neighbors of `changed_prev_` in L_d(r).
            left_d_.clear();
            if (!changed_prev_.empty()) {
                std::fill(scratch_tmp_.begin(), scratch_tmp_.end(), 0ULL);
                for (int x : changed_prev_) {
                    const std::uint64_t* ax = (x == src) ? scratch_src_adj_.data()
                                                         : layer_ptr(1, x);
                    for (std::size_t wi = 0; wi < w_; ++wi) {
                        scratch_tmp_[wi] |= ax[wi];
                    }
                }
                for (std::size_t wi = 0; wi < w_; ++wi) {
                    std::uint64_t suspect = scratch_tmp_[wi] & cur_layer[wi];
                    while (suspect) {
                        const int v = static_cast<int>((wi << 6) + ctz64(suspect));
                        suspect &= suspect - 1ULL;
                        if (!has_intersection(layer_ptr(1, v), prev_layer)) {
                            left_d_.push_back(v);
                            cur_layer[wi] &= ~(1ULL << (v & 63));
                        }
                    }
                }
            }

            // B. Displaced vertices in `pending_` that re-attach at layer d.
            if (!pending_.empty()) {
                next_pending_.clear();
                for (int v : pending_) {
                    if (has_intersection(layer_ptr(1, v), prev_layer)) {
                        cur_layer[static_cast<std::size_t>(v) >> 6] |= (1ULL << (v & 63));
                        ++lc[d - 1];
                    } else {
                        next_pending_.push_back(v);
                    }
                }
                pending_.swap(next_pending_);
            }

            lc[d - 1] -= static_cast<int>(left_d_.size());
            changed_prev_.swap(left_d_);
            for (int v : changed_prev_) {
                pending_.push_back(v);
            }
        }

        // Exact Delta-L_k update:
        //   * `pending_` = exact set of vertices that dropped out of N_{k-1}[r].
        //   * `changed_prev_` = exact set of vertices that left L_{k-1}(r).
        const std::uint64_t* lm = layer_ptr(m_, r);
        int& lk_cnt = lc[k_ - 1];

        for (int v : pending_) {
            if (has_intersection(layer_ptr(1, v), lm)) {
                ++lk_cnt;
            }
        }

        if (!changed_prev_.empty()) {
            std::fill(scratch_tmp_.begin(), scratch_tmp_.end(), 0ULL);
            for (int y : changed_prev_) {
                const std::uint64_t* ay = layer_ptr(1, y);
                for (std::size_t wi = 0; wi < w_; ++wi) {
                    scratch_tmp_[wi] |= ay[wi];
                }
            }
            for (std::size_t wi = 0; wi < w_; ++wi) {
                std::uint64_t mask = scratch_tmp_[wi];
                if (!mask) continue;
                for (int d = 1; d <= m_; ++d) {
                    mask &= ~layer_ptr(d, r)[wi];
                }
                scratch_tmp_[wi] = mask;
            }
            scratch_tmp_[ri >> 6] &= ~(1ULL << (r & 63));
            for (int v : pending_) {
                scratch_tmp_[static_cast<std::size_t>(v) >> 6] &= ~(1ULL << (v & 63));
            }

            for (std::size_t wi = 0; wi < w_; ++wi) {
                std::uint64_t bits = scratch_tmp_[wi];
                while (bits) {
                    const int z = static_cast<int>((wi << 6) + ctz64(bits));
                    bits &= bits - 1ULL;
                    if (!has_intersection(layer_ptr(1, z), lm)) {
                        --lk_cnt;
                    }
                }
            }
        }

        int total = 1;
        for (int d = 0; d < k_; ++d) total += lc[d];
        k_size_[ri] = total;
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

// Exact DROP powered by Bit-Parallel ImplicitKDN + Shortcut-Revival Backfill.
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
            // deletion; repair in ascending new-key order (see KDN_DROP.md).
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

}  // namespace implicit_kdn_bit
