#pragma once

// Exact Dynamic DROP Solver for the Maximum k-Club Problem (arbitrary k >= 2).
//
// Integrates:
//   1. Restricted-Transit Cross-Round Certificate (R_H, Theorems 2 & 3):
//      Maintains an independent lower bound `budget[v]` over paths whose internal
//      vertices lie in a high-rank core H, costing only O(1) integers per vertex
//      (strictly O(m + nk) total memory) while surviving arbitrary sequences of
//      peripheral deletions outside H with loss <= 1 per step.
//   2. First-Hop Branch Exclusion (Proposition 1) + Exact 2-Bypass Invariance:
//      Excludes same-branch targets `C_{p(v)}(k - d_v)` from the deletion cone
//      and uses symmetric 2-hop timestamp intersection (strictly O(deg(u) * sum
//      deg(b)), never scanning non-neighbor hubs) to keep bypassed vertices clean.
//   3. High-Throughput Bit-Parallel Engine:
//      Degree-grouped unrolled pull sweeps (`rows[d]`, `gather<0..15>`), 7-to-3
//      Harley-Seal carry-save bit-sliced popcount (`Sum::reduce`), contiguous-top
//      dirty batching, and automatic scalar BFS fallback for tiny batches.
//   4. Full LGR-Club Pipeline Wrapper (`solve_drop`):
//      Connected-component decomposition with dynamic `current_lb` pruning,
//      exact lexicographic peeling, and Low-Eccentricity-First + Non-Hereditary
//      Shortcut-Revival Backfill (using initial exact `k_size` from `init()`).

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace exact_drop {

using Word = std::uint64_t;
using Graph = std::vector<std::vector<int>>;

struct Step {
    int v = -1;
    std::vector<int> key;  // [k_size (incl. self), |L_1|, ..., |L_k|]
    bool operator==(const Step& b) const { return v == b.v && key == b.key; }
};

struct Stats {
    long long refreshed = 0;
    long long batches = 0;
    long long restricted = 0;
    long long saved = 0;
    long long charged = 0;
    long long marked = 0;
    long long visits = 0;
};

struct EngineResult {
    std::vector<Step> trace;  // peeled vertices + terminal minimum (if nonempty)
    std::vector<int> core;    // surviving k-Club core
    std::vector<int> init_k_size;
    Stats stats;
};

struct DropResult {
    std::vector<int> club;
    int bound = 0;
    Stats stats;
};

enum class Mode { Reference, Eager, Cone, Port, Guard };

// Bit-sliced vertical popcount across 64 roots simultaneously.
struct BitSlicedSum {
    Word bit[32]{};

    void add(Word x) {
        for (int i = 0; x; ++i) {
            const Word t = bit[i] & x;
            bit[i] ^= x;
            x = t;
        }
    }

    int read(int i, int n) const {
        int s = 0;
        for (int b = 0; (n >> b) != 0; ++b) {
            s |= static_cast<int>((bit[b] >> i) & 1ULL) << b;
        }
        return s;
    }
};

class Engine {
    static int checked_radius(int r) {
        if (r < 2 || r > 1000000) throw std::invalid_argument("invalid k radius (must be >= 2)");
        return r;
    }

    Graph g_;  // mutable compact active adjacency (no tombstones)
    int n_ = 0;
    int k_ = 0;
    int alive_ = 0;
    Mode mode_ = Mode::Guard;
    bool audit_ = false;
    bool record_trace_ = false;

    // `budget_` is the independent restricted-ball lower bound (Theorem 3).
    // It MUST absorb a deletion in H even when the full graph has a 2-bypass.
    std::vector<int> key_;
    std::vector<int> lb_;
    std::vector<int> rank_;
    std::vector<int> cut_;
    std::vector<int> budget_;
    std::vector<unsigned char> dirty_;
    std::vector<unsigned char> live_;

    std::vector<int> heap_;
    std::vector<int> pos_;

    std::vector<int> q_;
    std::vector<int> dist_;
    std::vector<int> port_;
    std::vector<int> ends_;

    std::vector<Word> seen_;
    std::vector<Word> front_;
    std::vector<Word> next_;
    std::vector<int> rem_;
    std::vector<int> rev_;

    std::vector<std::vector<int>> rows_;
    std::vector<int> lane_;
    std::vector<Word> accum_;

    std::vector<unsigned char> bypass_;
    std::vector<std::uint32_t> stamp_;
    std::uint32_t epoch_ = 0u;

    std::vector<int> per_port_;
    std::vector<int> delta_;
    std::vector<int> peeled_;

    EngineResult out_;
    enum class State { Fresh, Built, Consumed };
    State state_ = State::Fresh;

    int* row(int v) {
        return key_.data() + static_cast<std::size_t>(v) * static_cast<std::size_t>(k_ + 1);
    }

    int* change(int x) {
        return delta_.data() + static_cast<std::size_t>(x) * static_cast<std::size_t>(k_ + 1);
    }

    bool less(int a, int b) {
        if (lb_[a] != lb_[b]) return lb_[a] < lb_[b];
        if (dirty_[a] != dirty_[b]) return dirty_[a] > dirty_[b];  // dirty BEFORE clean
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

    void unlink(int x) {
        auto& r = rows_[g_[x].size()];
        const int z = r.back();
        r[lane_[x]] = z;
        lane_[z] = lane_[x];
        r.pop_back();
    }

    void erase(int u) {
        for (int v : g_[u]) {
            auto& a = g_[v];
            auto p = std::find(a.begin(), a.end(), u);
            if (!rows_.empty()) {
                unlink(v);
                auto& r = rows_[a.size() - 1];
                lane_[v] = static_cast<int>(r.size());
                r.push_back(v);
            }
            *p = a.back();
            a.pop_back();
        }
        if (!rows_.empty()) unlink(u);
        g_[u].clear();
        live_[u] = 0;
        if (!rem_.empty()) {
            const int x = rem_.back();
            rem_[rev_[u]] = x;
            rev_[x] = rev_[u];
            rem_.pop_back();
        }
        --alive_;
    }

    std::vector<int> truth(int u) const {
        std::vector<int> d(n_, -1);
        std::vector<int> t;
        t.reserve(static_cast<std::size_t>(alive_));
        std::vector<int> a(static_cast<std::size_t>(k_ + 1), 0);
        d[u] = 0;
        t.push_back(u);
        for (std::size_t i = 0; i < t.size(); ++i) {
            const int x = t[i];
            if (d[x] == k_) break;
            for (int y : g_[x]) {
                if (d[y] < 0) {
                    d[y] = d[x] + 1;
                    ++a[d[y]];
                    t.push_back(y);
                }
            }
        }
        a[0] = static_cast<int>(t.size());
        return a;
    }

    Step minimum(bool check) {
        Step s{-1, {}};
        for (int v = 0; v < n_; ++v) {
            if (!live_[v]) continue;
            auto a = truth(v);
            if (check && ((cut_[v] && budget_[v] > a[0]) || lb_[v] > a[0] ||
                          (!dirty_[v] && !std::equal(a.begin(), a.end(), row(v))))) {
                throw std::logic_error("invalid certificate or exact key");
            }
            if (s.v < 0 || a < s.key) s = {v, std::move(a)};
        }
        return s;
    }

    // Truncated BFS from `u` up to `radius`, recording an arbitrary first hop `port_[y]`.
    void layers(int u, int radius) {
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

    void single(int v) {
        layers(v, k_);
        int* a = row(v);
        a[0] = static_cast<int>(q_.size());
        for (int d = 1; d <= k_; ++d) a[d] = ends_[d] - ends_[d - 1];
        clear_dist();
    }

    template <int D>
    void gather(int d) {
        for (int x : rows_[d]) {
            Word f = seen_[x];
            const int* p = g_[x].data();
            const int lim = (D < 0 ? d : D);
            for (int i = 0; i < lim; ++i) f |= seen_[p[i]];
            next_[x] = f;
        }
    }

    void sweep() {
        const int max_d = static_cast<int>(rows_.size());
        for (int d = 0; d < max_d; ++d) {
            if (rows_[d].empty()) continue;
            switch (d) {
#define EXACT_DROP_GATHER(A) case A: gather<A>(d); break
                EXACT_DROP_GATHER(0);  EXACT_DROP_GATHER(1);
                EXACT_DROP_GATHER(2);  EXACT_DROP_GATHER(3);
                EXACT_DROP_GATHER(4);  EXACT_DROP_GATHER(5);
                EXACT_DROP_GATHER(6);  EXACT_DROP_GATHER(7);
                EXACT_DROP_GATHER(8);  EXACT_DROP_GATHER(9);
                EXACT_DROP_GATHER(10); EXACT_DROP_GATHER(11);
                EXACT_DROP_GATHER(12); EXACT_DROP_GATHER(13);
                EXACT_DROP_GATHER(14); EXACT_DROP_GATHER(15);
#undef EXACT_DROP_GATHER
                default: gather<-1>(d);
            }
        }
    }

    // 7-to-3 Harley-Seal carry-save reduction into vertical bit-sliced counters.
    static void reduce(BitSlicedSum& sum, const Word* w, int m) {
        auto add3 = [](Word a, Word b, Word c, Word& carry) {
            const Word t = a ^ b;
            carry = (a & b) | (c & t);
            return t ^ c;
        };
        int j = 0;
        for (; j + 7 <= m; j += 7) {
            Word p, q1, r, z;
            const Word a = add3(w[j], w[j + 1], w[j + 2], p);
            const Word b = add3(w[j + 3], w[j + 4], w[j + 5], q1);
            const Word l = add3(a, b, w[j + 6], r);
            const Word h = add3(p, q1, r, z);
            Word c1, c2, c3;
            sum.bit[0] = add3(sum.bit[0], l, 0ULL, c1);
            sum.bit[1] = add3(sum.bit[1], h, c1, c2);
            sum.bit[2] = add3(sum.bit[2], z, c2, c3);
            for (int i = 3; c3; ++i) {
                const Word t = sum.bit[i] & c3;
                sum.bit[i] ^= c3;
                c3 = t;
            }
        }
        for (; j < m; ++j) sum.add(w[j]);
    }

    // 64-way bit-parallel BFS. If `threshold > 0`, only vertices with `rank[x] >= threshold`
    // may act as internal transit vertices (Theorem 2/3). Endpoints always count.
    void parallel(const int* roots, int count, int threshold) {
        const bool restricted = (threshold > 0);
        for (int i = 0; i < count; ++i) {
            const int x = roots[i];
            const Word f = Word(1) << i;
            seen_[x] |= f;
            for (int y : g_[x]) seen_[y] |= f;
            if (!restricted) {
                row(x)[1] = static_cast<int>(g_[x].size());
                row(x)[0] = row(x)[1] + 1;
            } else {
                cut_[x] = threshold;
            }
        }
        for (int d = 2; d <= k_; ++d) {
            if (restricted) {
                for (int x : rem_) {
                    seen_[x] &= Word(0) - Word(rank_[x] >= threshold);
                }
            }
            if (d == 2) {
                for (int x : rem_) next_[x] = seen_[x];
                for (int i = 0; i < count; ++i) {
                    const int x = roots[i];
                    const Word f = Word(1) << i;
                    for (int y : g_[x]) {
                        if (rank_[y] >= threshold) {
                            for (int z : g_[y]) next_[z] |= f;
                        }
                    }
                }
            } else {
                sweep();
            }
            if (!restricted || d == k_) {
                if (restricted) {
                    for (int i = 0; i < count; ++i) {
                        const int x = roots[i];
                        const Word f = Word(1) << i;
                        next_[x] |= f;
                        for (int y : g_[x]) next_[y] |= f;
                    }
                }
                int t = 0;
                if (restricted) {
                    for (int x : rem_) accum_[t++] = next_[x];
                } else {
                    for (int x : rem_) accum_[t++] = next_[x] & ~seen_[x];
                }
                BitSlicedSum sum;
                reduce(sum, accum_.data(), t);
                for (int i = 0; i < count; ++i) {
                    const int x = roots[i];
                    const int value = sum.read(i, n_);
                    if (restricted) {
                        budget_[x] = value;
                    } else {
                        row(x)[d] = value;
                        row(x)[0] += value;
                    }
                }
            }
            if (d < k_) next_.swap(seen_);
        }
        for (int x : rem_) next_[x] = seen_[x] = 0ULL;
    }

    void evaluate(const int* roots, int count, bool build_guard) {
        long long volume = 0;
        for (int i = 0; i < count; ++i) volume += row(roots[i])[0];
        const bool small = (count <= 8) || (k_ <= 3) || (build_guard && volume < 2LL * alive_);
        if (small) {
            for (int i = 0; i < count; ++i) single(roots[i]);
        } else {
            parallel(roots, count, 0);
        }
        for (int i = 0; i < count; ++i) {
            const int v = roots[i];
            lb_[v] = row(v)[0];
            dirty_[v] = 0;
            cut_[v] = 0;
        }
        if (build_guard && mode_ == Mode::Guard && k_ >= 4 && !small) {
            const int threshold = n_ - alive_ + alive_ / (k_ == 4 ? 2 : 4);
            if (threshold > 0) {
                parallel(roots, count, threshold);
                out_.stats.restricted += count;
            }
        }
    }

    void init() {
        if (mode_ == Mode::Guard || mode_ == Mode::Port) {
            per_port_.resize(static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_));
        }
        std::vector<int> ids(n_);
        std::iota(ids.begin(), ids.end(), 0);
        rem_ = rev_ = ids;

        if (k_ >= 4) {
            lane_.resize(n_);
            accum_.resize(n_);
            for (int x : ids) {
                const std::size_t d = g_[x].size();
                if (rows_.size() <= d) rows_.resize(d + 1);
                lane_[x] = static_cast<int>(rows_[d].size());
                rows_[d].push_back(x);
            }
        }

        for (int i = 0; i < n_; i += 64) {
            evaluate(ids.data() + i, std::min(64, n_ - i), false);
        }

        out_.init_k_size.resize(n_);
        for (int v = 0; v < n_; ++v) out_.init_k_size[v] = row(v)[0];

        std::sort(ids.begin(), ids.end(), [&](int a, int b) { return less(a, b); });
        for (int i = 0; i < n_; ++i) rank_[ids[i]] = i;

        if (mode_ == Mode::Guard && k_ >= 4 && n_ >= 4 && lb_[ids[0]] < n_) {
            const int threshold = n_ / (k_ == 4 ? 2 : 4);
            for (int i = 0; i < n_; i += 64) {
                parallel(ids.data() + i, std::min(64, n_ - i), threshold);
            }
            out_.stats.restricted += n_;
        }

        for (int i : ids) push(i);
    }

    void refresh() {
        int roots[64];
        int c = 0;
        while (c < 64 && !heap_.empty() && dirty_[heap_[0]]) {
            roots[c++] = pop();
        }
        out_.stats.refreshed += c;
        ++out_.stats.batches;
        evaluate(roots, c, true);
        for (int i = 0; i < c; ++i) push(roots[i]);
    }

    // Symmetric 2-hop timestamp intersection:
    // bypass_[a] == 1 iff for every other neighbor b in N(u), dist_{G\{u}}(a, b) <= 2.
    // Strictly O(deg(u) * sum_{b in N(u)} deg(b)); never scans adjacency lists of non-neighbor hubs.
    void bypass_ports(int u) {
        const auto& nbrs = g_[u];
        const int deg_u = static_cast<int>(nbrs.size());
        for (int a : nbrs) bypass_[a] = 1;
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
                if (stamp_[b] == epoch_) continue;  // direct edge (a, b): dist 1
                bool has_common = false;
                for (int x : g_[b]) {
                    if (stamp_[x] == epoch_) {
                        has_common = true;
                        break;
                    }
                }
                if (!has_common) {
                    bypass_[a] = 0;
                    bypass_[b] = 0;
                }
            }
        }
    }

    void remove_lazy(int u) {
        layers(u, k_);
        bypass_ports(u);
        out_.stats.visits += static_cast<long long>(q_.size()) - 1;

        if (!per_port_.empty()) {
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
        }

        for (int i = 1; i < static_cast<int>(q_.size()); ++i) {
            const int v = q_[i];
            const int d = dist_[v];
            const int loss = ends_[k_ - d] - 1;  // excludes deleted endpoint u itself
            if (d == k_ || bypass_[port_[v]]) {
                if (!dirty_[v]) {
                    --row(v)[0];
                    --row(v)[d];
                }
                --lb_[v];
            } else {
                dirty_[v] = 1;
                ++out_.stats.marked;
                const int same = !per_port_.empty()
                    ? per_port_[static_cast<std::size_t>(port_[v]) * k_ + (k_ - d)]
                    : 0;
                out_.stats.charged += (loss - same);
                lb_[v] -= 1 + (loss - same);
            }
            if (cut_[v]) {
                budget_[v] = std::max(1, budget_[v] - 1 - (rank_[u] < cut_[v] ? 0 : loss));
                if (lb_[v] < budget_[v]) {
                    out_.stats.saved += (budget_[v] - lb_[v]);
                    lb_[v] = budget_[v];
                }
            }
            if (lb_[v] < 1) lb_[v] = 1;
            up(pos_[v]);
        }

        clear_dist();
        erase(u);
    }

    void remove_eager(int u) {
        layers(u, k_);
        bypass_ports(u);
        erase(u);
        for (int i = 1; i < static_cast<int>(q_.size()); ++i) {
            const int x = q_[i];
            --change(x)[dist_[x]];
            --change(x)[0];
        }
        std::vector<int> roots, wave, tmp, used;
        for (int d = 1; d <= k_ / 2 && ends_[d] > ends_[d - 1]; ++d) {
            roots.clear();
            for (int i = ends_[d - 1]; i < ends_[d]; ++i) {
                if (!bypass_[port_[q_[i]]]) roots.push_back(q_[i]);
            }
            for (int off = 0; off < static_cast<int>(roots.size()); off += 64) {
                const int c = std::min(64, static_cast<int>(roots.size()) - off);
                const Word all = (c == 64 ? ~Word(0) : (Word(1) << c) - 1ULL);
                wave.clear();
                used.clear();
                for (int j = 0; j < c; ++j) {
                    const int x = roots[off + j];
                    seen_[x] = front_[x] = Word(1) << j;
                    wave.push_back(x);
                    used.push_back(x);
                }
                auto shift = [&](int x, int y, int to) {
                    const int old = d + dist_[y];
                    if (to <= old || (dist_[y] == d && x >= y) || port_[x] == port_[y]) return;
                    for (int v : {x, y}) {
                        --change(v)[old];
                        if (to <= k_) ++change(v)[to];
                        else --change(v)[0];
                    }
                };
                for (int t = 1; t <= k_ && !wave.empty(); ++t) {
                    tmp.clear();
                    for (int x : wave) {
                        for (int y : g_[x]) {
                            if (!dist_[y] || dist_[y] > k_ - d + (k_ - t)) continue;
                            const Word b = front_[x] & ~seen_[y];
                            if (!b) continue;
                            if (!next_[y]) tmp.push_back(y);
                            next_[y] |= b;
                        }
                    }
                    wave.clear();
                    for (int y : tmp) {
                        const Word b = next_[y];
                        next_[y] = 0;
                        if (!seen_[y]) used.push_back(y);
                        seen_[y] |= b;
                        front_[y] = b;
                        if (dist_[y] >= d && d + dist_[y] < t) {
                            for (Word j = b; j; j &= j - 1ULL) {
                                shift(roots[off + __builtin_ctzll(j)], y, t);
                            }
                        }
                        wave.push_back(y);
                    }
                }
                for (int i = ends_[d - 1]; i < ends_[k_ - d]; ++i) {
                    const int y = q_[i];
                    Word miss = all & ~seen_[y];
                    for (; miss; miss &= miss - 1ULL) {
                        shift(roots[off + __builtin_ctzll(miss)], y, k_ + 1);
                    }
                }
                for (int y : used) seen_[y] = 0;
            }
        }
        for (int i = 1; i < static_cast<int>(q_.size()); ++i) {
            const int x = q_[i];
            int* a = row(x);
            int* b = change(x);
            for (int j = 0; j <= k_; ++j) {
                a[j] += b[j];
                b[j] = 0;
            }
            lb_[x] = a[0];
            up(pos_[x]);
        }
        clear_dist();
    }

public:
    Engine(Graph input, int radius, Mode strategy = Mode::Guard,
           bool verify = false, bool record_trace = false)
        : g_(std::move(input)),
          n_(static_cast<int>(g_.size())),
          k_(checked_radius(radius)),
          alive_(n_),
          mode_(strategy),
          audit_(verify),
          record_trace_(record_trace || verify),
          key_(static_cast<std::size_t>(n_) * static_cast<std::size_t>(k_ + 1)),
          lb_(n_),
          rank_(n_),
          cut_(n_),
          budget_(n_),
          dirty_(n_),
          live_(n_, 1),
          pos_(n_),
          dist_(n_),
          port_(n_),
          ends_(static_cast<std::size_t>(k_) + 1u),
          seen_(n_),
          front_(n_),
          next_(n_),
          bypass_(n_),
          stamp_(n_, 0u) {
        if (mode_ == Mode::Eager) delta_.resize(key_.size());
        peeled_.reserve(static_cast<std::size_t>(n_));
    }

    // Build without removing any vertex. A later run() reuses this index.
    void build() {
        if (state_ == State::Built) return;
        if (state_ == State::Consumed) throw std::logic_error("engine already consumed");
        state_ = State::Consumed;  // a failed allocation leaves a partial index
        if (mode_ == Mode::Reference) {
            out_.init_k_size.resize(n_);
            for (int v = 0; v < n_; ++v) {
                single(v);
                out_.init_k_size[v] = row(v)[0];
            }
        } else {
            init();
        }
        state_ = State::Built;
    }

    // Column 0 counts the closed ball. Columns 1..k count exact distances.
    int count(int v, int column = 0) const {
        if (state_ != State::Built) throw std::logic_error("KDN is not available");
        if (v < 0 || v >= n_ || column < 0 || column > k_)
            throw std::out_of_range("invalid KDN vertex or layer");
        return key_[static_cast<std::size_t>(v) * (k_ + 1) + column];
    }

    EngineResult run(std::vector<int>* out_peeled = nullptr) {
        build();
        state_ = State::Consumed;
        while (alive_ > 0) {
            if (mode_ == Mode::Reference) {
                Step s = minimum(false);
                if (record_trace_) out_.trace.push_back(s);
                if (s.key[0] == alive_) break;
                peeled_.push_back(s.v);
                erase(s.v);
                continue;
            }
            Step expected{-1, {}};
            if (audit_) expected = minimum(true);
            while (dirty_[heap_[0]]) refresh();
            const int u = pop();
            const int* a = row(u);
            if (record_trace_) {
                out_.trace.push_back({u, std::vector<int>(a, a + k_ + 1)});
                if (audit_ && !(expected == out_.trace.back())) {
                    throw std::logic_error("minimum mismatch");
                }
            }
            if (a[0] == alive_) break;
            peeled_.push_back(u);
            if (mode_ == Mode::Eager) remove_eager(u);
            else remove_lazy(u);
        }
        out_.core.reserve(static_cast<std::size_t>(alive_));
        for (int i = 0; i < n_; ++i) {
            if (live_[i]) out_.core.push_back(i);
        }
        if (out_peeled) *out_peeled = std::move(peeled_);
        return std::move(out_);
    }
};

// Optional postprocessing uses compact component IDs, before lifting the witness.
using Finalizer = void (*)(const Graph&, int, const EngineResult&, std::vector<int>&);

// Full LGR-Club DROP Wrapper:
//   1. Decomposes G[alive] into connected components > current_lb (largest first).
//   2. Runs exact Engine (default: Mode::Guard) on each qualifying component.
//   3. Runs Low-Eccentricity-First + Non-Hereditary Shortcut-Revival Backfill
//      using initial exact k_size descending order.
inline DropResult solve_drop(const Graph& adj, int k,
                             const std::vector<std::uint8_t>& alive,
                             int current_lb = 0,
                             Mode mode = Mode::Guard,
                             bool backfill = true, Finalizer improve = nullptr) {
    if (k < 2) throw std::invalid_argument("solve_drop requires k >= 2");
    const int n = static_cast<int>(adj.size());
    DropResult res;
    res.bound = std::max(0, current_lb);
    if (n == 0) return res;

    // 1. Connected components of G[alive] with size > res.bound.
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
        if (static_cast<int>(q.size()) > res.bound) {
            std::sort(q.begin(), q.end());
            comps.push_back(q);
        }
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

        // Build compact induced subgraph + flat CSR copy for fast backfill.
        for (int i = 0; i < nc; ++i) local_id[comp[i]] = i;
        Graph sub(nc);
        std::vector<int> csr_off(static_cast<std::size_t>(nc) + 1u, 0);
        std::size_t total_m = 0;
        for (int i = 0; i < nc; ++i) {
            for (int y : adj[comp[i]]) {
                const int ly = local_id[y];
                if (ly >= 0) sub[i].push_back(ly);
            }
            total_m += sub[i].size();
            csr_off[static_cast<std::size_t>(i) + 1u] = static_cast<int>(total_m);
        }
        std::vector<int> csr_edg(total_m);
        for (int i = 0; i < nc; ++i) {
            int wp = csr_off[i];
            for (int y : sub[i]) csr_edg[wp++] = y;
        }
        for (int orig : comp) local_id[orig] = -1;

        // 2. Exact peeling via Engine.
        std::vector<int> removed;
        EngineResult er = Engine(improve ? sub : std::move(sub), k, mode).run(&removed);

        res.stats.refreshed += er.stats.refreshed;
        res.stats.batches += er.stats.batches;
        res.stats.restricted += er.stats.restricted;
        res.stats.saved += er.stats.saved;
        res.stats.charged += er.stats.charged;
        res.stats.marked += er.stats.marked;
        res.stats.visits += er.stats.visits;

        std::vector<int> club = std::move(er.core);

        // 3. Low-Eccentricity-First + Non-Hereditary Shortcut-Revival Backfill.
        if (backfill && !removed.empty()) {
            std::vector<std::uint8_t> in_c(static_cast<std::size_t>(nc), 0u);
            std::vector<int> conn(static_cast<std::size_t>(nc), 0);
            auto mark_in_club = [&](int v) {
                in_c[v] = 1u;
                for (int e = csr_off[v]; e < csr_off[v + 1]; ++e) {
                    ++conn[csr_edg[e]];
                }
            };
            for (int c : club) mark_in_club(c);

            const auto& init_sz = er.init_k_size;
            std::sort(removed.begin(), removed.end(), [&](int a, int b) {
                if (init_sz[a] != init_sz[b]) return init_sz[a] > init_sz[b];
                return a < b;
            });

            std::vector<std::uint32_t> stamp(static_cast<std::size_t>(nc), 0u);
            std::vector<int> bq(static_cast<std::size_t>(nc));
            std::uint32_t epoch = 0u;

            auto can_add_ecc = [&](int v) -> int {
                if (conn[v] == 0) return k + 1;
                if (++epoch == 0u) {
                    std::fill(stamp.begin(), stamp.end(), 0u);
                    epoch = 1u;
                }
                int h = 0, t = 0;
                stamp[v] = epoch;
                bq[t++] = v;
                const int target = static_cast<int>(club.size()) + 1;
                for (int d = 0; d < k && h < t; ++d) {
                    const int nd = d + 1;
                    const int le = t;
                    while (h < le) {
                        const int x = bq[h++];
                        for (int e = csr_off[x]; e < csr_off[x + 1]; ++e) {
                            const int y = csr_edg[e];
                            if (in_c[y] && stamp[y] != epoch) {
                                stamp[y] = epoch;
                                bq[t++] = y;
                                if (t == target) return nd;
                            }
                        }
                    }
                }
                return k + 1;
            };

            // Pass 1: Low-eccentricity vertices (ecc <= k - 1) first to build shortcuts.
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

            // Pass 2: Iterative non-hereditary revival (ecc <= k).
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

        if (improve && static_cast<int>(club.size()) < nc)
            improve(sub, k, er, club);
        if (static_cast<int>(club.size()) > res.bound) {
            res.bound = static_cast<int>(club.size());
            for (int& v : club) v = comp[v];
            res.club = std::move(club);
        }
    }

    return res;
}

inline DropResult solve_drop(const Graph& adj, int k, int current_lb = 0,
                             Mode mode = Mode::Guard) {
    std::vector<std::uint8_t> alive(adj.size(), 1u);
    return solve_drop(adj, k, alive, current_lb, mode);
}

}  // namespace exact_drop
