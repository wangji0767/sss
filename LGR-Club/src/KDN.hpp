 

#pragma once
#include <vector>
#include <cstdlib>
#include <type_traits>
#include <cstdint>
#include <stdexcept>
#include <climits>
#include <algorithm>
#include <queue>
#include <cassert>
#include <cstring>
#include <limits>

 
#if defined(_MSC_VER)
    #define FORCE_INLINE __forceinline
    #include <intrin.h>
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE inline __attribute__((always_inline))
    #include <x86intrin.h>
#else
    #define FORCE_INLINE inline
#endif

 
const int NULL_PTR = -1;
const int EMPTY_KEY = -1;

 
extern void check_time();
extern void check_mb();
extern void check_mb_alloc(long long bytes);
struct KDNode {
    int node_id;       
    int dist;         
    int upper_degree; 
    int prev;         
    int next;         
};

namespace KDN {

// Borrowed only between updates. Batch reinitializes every mask it reads
// on a subsequent deletion. Cone keeps additional state and cannot lend it.
struct BatchScratch {
    uint64_t *current = nullptr, *next = nullptr, *missed = nullptr;
    size_t size = 0;
};

class SparseKDN {
    friend class SearchIndex;
private:
     
    int n_raw;                
    int n_compact;            
    int k;
    
     
    std::vector<int> map_raw_to_compact; 
    std::vector<int> map_compact_to_raw; 

     
    std::vector<std::vector<int>> compact_adj_storage; 
     
    const std::vector<std::vector<int>>* active_adj_ptr; 

     
    std::vector<KDNode> pool;
    int pool_cursor = 0; 

     
    std::vector<size_t> map_offset; 
    std::vector<int> map_mask;   
    std::vector<int> map_keys;   
    std::vector<int> map_vals;   
    std::vector<int> map_ver;    
    int global_map_ver = 0;      

     
    std::vector<int> heads;        
    std::vector<int> list_counts;  

     
    std::vector<int> active;

     
    std::vector<int> buf_U;
    std::vector<int> buf_Uprime;
    std::vector<int> buf_S;
    std::vector<int> buf_Keep;

     
    mutable std::vector<int> bfs_token;
    mutable std::vector<int> bfs_dist;
    mutable std::vector<int> bfs_queue; 
    mutable int global_token = 0;
    enum class Mode { Cone, Batch, Bfs, Original };
    Mode mode = Mode::Batch;
    // Scratch space shared by all batches. Each bit denotes one source.
    std::vector<uint64_t> reach, tmp_mask, pending;
    std::vector<int> end_of_ball;
    std::vector<unsigned char> affected_source;
    mutable std::vector<int> parent;
    // Low four bits indicate cached distances 2..5. Higher bits identify
    // the batch, so a sparse query need not clear the entire k-ball.
    static constexpr unsigned epoch_step = 16;
    unsigned batch_token = 0;
    int source_layer = 0;
    std::vector<unsigned> memo_valid;
    std::vector<std::vector<uint64_t>> memo;
    mutable int cached_root = -1;
    mutable int cached_end = 0;
    std::vector<int> inner_roots;

     
    std::vector<int> k_degree;       
    int current_active_count = 0; 
    
     
    int initial_lb = 0;

     
    const std::vector<std::vector<int>>* _init_adj = nullptr;
    std::vector<bool>* _init_deleted = nullptr;
     
    std::vector<bool> _persistent_pruning_mask;

public:
    SparseKDN(int n_val, int k_val, const std::vector<std::vector<int>>& graph) 
        : n_raw(0), n_compact(0), k(0), active_adj_ptr(nullptr), _init_adj(nullptr), _init_deleted(nullptr) { 
        init(n_val, k_val, graph);
    }

    SparseKDN() : n_raw(0), n_compact(0), k(0), active_adj_ptr(nullptr), _init_adj(nullptr), _init_deleted(nullptr) {}

     
    void init(int n_val, int k_val, const std::vector<std::vector<int>>& graph,
              bool apply_internal_pruning = true) {
        check_time();
        check_mb();
        const char* name = std::getenv("LGR_KDN");
        if (!name || !*name || std::strcmp(name, "batch") == 0) mode = Mode::Batch;
        else if (std::strcmp(name, "cone") == 0)
            mode = k_val >= 3 && k_val <= 6 ? Mode::Cone : Mode::Batch;
        else if (std::strcmp(name, "bfs") == 0) mode = Mode::Bfs;
#ifndef LGR_NO_POWER
        else if (std::strcmp(name, "original") == 0) mode = Mode::Original;
        else throw std::invalid_argument("LGR_KDN must be cone, batch, bfs or original");
#else
        else throw std::invalid_argument("no-power requires LGR_KDN=batch, cone or bfs");
#endif
        cached_root = -1;
        n_raw = n_val;
        k = k_val;
        
         
        if (apply_internal_pruning) {
            run_internal_pruning(n_raw, k, graph);
        } else {
            _persistent_pruning_mask.assign(n_raw, false);
        }
        const std::vector<bool>& pruned_mask = _persistent_pruning_mask;
        
         
        n_compact = 0;
        map_raw_to_compact.assign(n_raw, -1);
        map_compact_to_raw.clear();
        map_compact_to_raw.reserve(n_raw); 

        for (int i = 0; i < n_raw; ++i) {
            if (!pruned_mask[i]) {
                map_raw_to_compact[i] = n_compact;
                map_compact_to_raw.push_back(i);
                n_compact++;
            }
        }

         
        compact_adj_storage.clear();
        compact_adj_storage.resize(n_compact);
        
        for (int raw_u = 0; raw_u < n_raw; ++raw_u) {
            int compact_u = map_raw_to_compact[raw_u];
            if (compact_u == -1) continue; 

            compact_adj_storage[compact_u].reserve(graph[raw_u].size());
            for (int raw_v : graph[raw_u]) {
                int compact_v = map_raw_to_compact[raw_v];
                if (compact_v != -1) {
                    compact_adj_storage[compact_u].push_back(compact_v);
                }
            }
             
            std::sort(compact_adj_storage[compact_u].begin(), compact_adj_storage[compact_u].end());
        }

        finish_init(nullptr);
    }

private:
    template<class OnBlock>
    void finish_init(OnBlock on_block) {
        active_adj_ptr = &compact_adj_storage;

         
        if ((int)active.size() < n_compact) {
            long long est = (long long)n_compact * 28;  
            if constexpr (std::is_same_v<OnBlock,std::nullptr_t>) check_mb_alloc(est);
            active.resize(n_compact);
            bfs_token.resize(n_compact, 0);
            bfs_dist.resize(n_compact);
            bfs_queue.resize(n_compact);

            k_degree.resize(n_compact);
        }

         
        std::fill(active.begin(), active.begin() + n_compact, 1);
        current_active_count = n_compact;
        
        const size_t slots = size_t(n_compact) * (k + 1);
        if constexpr (std::is_same_v<OnBlock,std::nullptr_t>) {
            if (slots > list_counts.capacity() || (mode == Mode::Original && slots > heads.capacity()))
                check_mb_alloc(static_cast<long long>(slots) * (mode != Mode::Original ? 4 : 8));
        }
        list_counts.assign(slots, 0);
        if (mode != Mode::Original) {
            if (mode == Mode::Batch || mode == Mode::Cone) {
                if (std::is_same_v<OnBlock,std::nullptr_t> && size_t(n_compact) > reach.capacity())
                    check_mb_alloc((3 * sizeof(uint64_t) + sizeof(unsigned char)) * n_compact);
                reach.resize(n_compact);
                tmp_mask.resize(n_compact);
                pending.resize(n_compact);
                affected_source.resize(n_compact);
                end_of_ball.resize(k+1);
                if (mode == Mode::Cone) {
                    memo.resize(k-3);
                    long long extra = 0;
                    if (size_t(n_compact) > parent.capacity()) extra += 8LL*n_compact;
                    for (const auto& r : memo)
                        if (size_t(n_compact) > r.capacity()) extra += 8LL*n_compact;
                    if (extra) check_mb_alloc(extra);
                    parent.resize(n_compact);
                    std::fill(reach.begin(), reach.end(), 0);
                    memo_valid.resize(n_compact);
                    for (auto& r : memo) r.resize(n_compact);
                }
            }
            _persistent_pruning_mask.clear();
            // Root subgraphs are often small and dense. Compute up to 64
            // columns at a time. Keep sparse BFS for large sparse domains.
            if (mode == Mode::Batch && use_blocks()) {
                init_blocks(on_block);
            } else {
                for (int root = 0; root < n_compact; ++root) {
                    if ((root & 255) == 0) { check_time(); check_mb(); }
                    recount(root);
                    if constexpr (!std::is_same_v<OnBlock,std::nullptr_t>) {
                        for (int h = 1; h < cached_end; ++h) {
                            int v = bfs_queue[h];
                            if (v < root) on_block(root, v, uint64_t(1));
                        }
                    }
                }
            }
            return;
        }
        map_offset.resize(n_compact);
        map_mask.resize(n_compact);
        heads.assign(slots, -1);

        global_map_ver++;
        if (global_map_ver > 2000000000) { 
            std::fill(map_ver.begin(), map_ver.end(), 0);
            global_map_ver = 1;
        }

         
        _persistent_pruning_mask.clear();

         
        check_time();
        check_mb();
        if (n_compact > 0) {
            build_internal();
        }
    }

private:
     
     
    std::vector<bool> run_internal_pruning(int n, int k_limit, const std::vector<std::vector<int>>& adj) {
        _persistent_pruning_mask.assign(n, false);
        std::vector<bool>& deleted = _persistent_pruning_mask;
        check_mb();
        
         
        struct ScopedInitPointers {
            SparseKDN* parent;
            ScopedInitPointers(SparseKDN* p, const std::vector<std::vector<int>>* adj_ptr, std::vector<bool>* del_ptr) 
                : parent(p) {
                parent->_init_adj = adj_ptr;
                parent->_init_deleted = del_ptr;
            }
            ~ScopedInitPointers() {
                parent->_init_adj = nullptr;
                parent->_init_deleted = nullptr;
            }
        };
        ScopedInitPointers scope(this, &adj, &deleted);

        std::vector<int> ub(n, 0);
        std::vector<int> dist_buf(n, -1);
        std::vector<int> nk_store;
        nk_store.reserve(n);
        
         
        auto get_k_neighbors_prune = [&](int start, int limit, std::vector<int>& res) {
            res.clear();
            std::queue<int> q;
            q.push(start);
            dist_buf[start] = 0;
            res.push_back(start);
            std::vector<int> touched; touched.push_back(start);
            
            while(!q.empty()){
                int u = q.front(); q.pop();
                if(dist_buf[u] >= limit) continue;
                for(int v : adj[u]){
                     
                    bool u_valid = (u == start) || (!deleted[u]);
                    if(u_valid && !deleted[v] && dist_buf[v] == -1){
                        dist_buf[v] = dist_buf[u] + 1;
                        res.push_back(v);
                        q.push(v);
                        touched.push_back(v);
                    }
                }
            }
             
            for(int x : touched) dist_buf[x] = -1;
        };

         
        int max_lb = 0;

        if (k_limit == 3) {
             
             
            std::vector<int> visited_token(n, 0);
            int token = 0;
            for (int u = 0; u < n; ++u) {
                if ((u & 255) == 0) { check_time(); check_mb(); }
                for (int v : adj[u]) {
                    if (v <= u) continue;  

                    token++; 
                    int current_union = 0;

                     
                    auto add_closed_neighbor = [&](int x) {
                        if (visited_token[x] != token) { visited_token[x] = token; current_union++; }
                        for(int w : adj[x]) {
                            if (visited_token[w] != token) { visited_token[w] = token; current_union++; }
                        }
                    };
                    
                    add_closed_neighbor(u);
                    add_closed_neighbor(v);
                    
                    if (current_union > max_lb) max_lb = current_union;
                }
            }
        } else {
             
            int search_depth = (k_limit == 1) ? 1 : k_limit / 2;
            for (int i = 0; i < n; ++i) {
                if ((i & 255) == 0) { check_time(); check_mb(); }
                get_k_neighbors_prune(i, search_depth, nk_store);
                if ((int)nk_store.size() > max_lb) max_lb = nk_store.size();
            }
        }
        
        if (max_lb == 0) max_lb = 1;
        
         
        this->initial_lb = max_lb;

         
        std::vector<std::pair<int,int>> sorted;
        sorted.reserve(n);
        for(int i=0; i<n; ++i) sorted.push_back({(int)adj[i].size(), i});
        std::sort(sorted.begin(), sorted.end());
        
        std::vector<int> rank(n);
        for(int i=0; i<n; ++i) rank[sorted[i].second] = i;

        std::queue<int> del_q;
        std::vector<bool> in_q(n, false);
        auto push_q = [&](int v){ if(!in_q[v]){ del_q.push(v); in_q[v]=true; } };

        for(int i=0; i<n; ++i){
            if ((i & 255) == 0) { check_time(); check_mb(); }
            int u = sorted[i].second;
            get_k_neighbors_prune(u, k_limit, nk_store);
            ub[u] = nk_store.size();
            
            if(ub[u] <= max_lb){
                deleted[u] = true;
                 
                for(int v : nk_store){
                    if(v!=u && !deleted[v] && rank[v] < i){
                        ub[v]--;
                        if(ub[v]<=max_lb) push_q(v);
                    }
                }
            }
        }

         
        int iter_cnt = 0;
        while(!del_q.empty()){
            if ((iter_cnt++ & 255) == 0) { check_time(); check_mb(); }
            int u = del_q.front(); del_q.pop(); in_q[u] = false;
            if(deleted[u]){
                get_k_neighbors_prune(u, k_limit, nk_store);
                for(int v : nk_store){
                    if(v!=u && !deleted[v]){
                        ub[v]--;
                        if(ub[v]<=max_lb){
                            deleted[v] = true;
                            push_q(v);
                        }
                    }
                }
            }
        }
        
         
        return _persistent_pruning_mask;
    }

     
    // Estimate adjacency visits for the k-hop BFS of a typical root.
    // Streaming all columns takes at most k passes per 64 sources.
    bool use_blocks() const {
        if (n_compact <= 1024) return true;
        double sweep = n_compact;
        for (const auto& row : compact_adj_storage) sweep += row.size();
        double visits = 0;
        constexpr int sample = 8;
        for (int i=0; i<sample; ++i) {
            scan_ball(int(size_t(i)*n_compact/sample));
            for (int p=0; p<cached_end && bfs_dist[bfs_queue[p]]<k; ++p)
                visits += compact_adj_storage[bfs_queue[p]].size()+1;
        }
        return visits*n_compact >= sample*sweep*k*((n_compact+63)/64);
    }

    template<class OnBlock>
    void init_blocks(OnBlock on_block) {
        std::fill_n(k_degree.begin(), n_compact, 0);
        for (int first = 0; first < n_compact; first += 64) {
            check_time();
            if (n_compact > 1024 && (first & 1023) == 0) check_mb();
            const int width = std::min(64,n_compact-first);
            const uint64_t all = ~uint64_t(0) >> (64-width);
            std::fill(reach.begin(),reach.end(),0);
            for (int b=0; b<width; ++b) reach[first+b] = uint64_t(1)<<b;
            for (int d=1; d<=k; ++d) {
                bool changed = false;
                for (int v=0; v<n_compact; ++v) {
                    uint64_t mask = reach[v];
                    if (mask != all)
                        for (int w : compact_adj_storage[v]) mask |= reach[w];
                    tmp_mask[v] = mask;
                    int increase = __builtin_popcountll(mask ^ reach[v]);
                    list_counts[size_t(v)*(k+1)+d] += increase;
                    k_degree[v] += increase;
                    changed |= increase != 0;
                }
                reach.swap(tmp_mask);
                if (!changed) break;
            }
            if constexpr (!std::is_same_v<OnBlock,std::nullptr_t>) {
                for (int v=first+1; v<n_compact; ++v) {
                    uint64_t below = v-first >= width ? all : (uint64_t(1)<<(v-first))-1;
                    if (reach[v] & below) on_block(v,first,reach[v] & below);
                }
            }
        }
    }

    // The last traversal is shared by neighborhood queries and deletion.
    void scan_ball(int root) const {
        if (cached_root == root) return;
        if (global_token == INT_MAX) {
            std::fill(bfs_token.begin(), bfs_token.end(), 0);
            global_token = 0;
        }
        ++global_token;
        bfs_token[root] = global_token;
        bfs_dist[root] = 0;
        bfs_queue[0] = root;
        cached_end = 1;
        for (int i = 0; i < cached_end; ++i) {
            int u = bfs_queue[i];
            if (bfs_dist[u] == k || cached_end == current_active_count + !active[root]) break;
            for (int v : compact_adj_storage[u]) {
                if (!active[v] || bfs_token[v] == global_token) continue;
                bfs_token[v] = global_token;
                bfs_dist[v] = bfs_dist[u] + 1;
                if (mode == Mode::Cone) parent[v] = u;
                bfs_queue[cached_end++] = v;
            }
        }
        cached_root = root;
    }

    void recount(int root) {
        scan_ball(root);
        int* counts = list_counts.data() + size_t(root) * (k + 1);
        std::fill_n(counts, k + 1, 0);
        for (int i = 1; i < cached_end; ++i) ++counts[bfs_dist[bfs_queue[i]]];
        k_degree[root] = cached_end - 1;
    }

    void delete_bfs(int u) {
        scan_ball(u);
        inner_roots.clear();
        for (int i = 1; i < cached_end; ++i) {
            int v = bfs_queue[i];
            // At distance k, no path of length <= k can continue past u.
            if (bfs_dist[v] == k) {
                --list_counts[size_t(v) * (k + 1) + k];
                --k_degree[v];
            } else {
                inner_roots.push_back(v);
            }
        }
        active[u] = 0;
        --current_active_count;
        cached_root = -1;
        for (int v : inner_roots) recount(v);
    }

    // Distances in bfs_queue/bfs_dist are from x BEFORE deletion. Every
    // prefix ends at the first vertex outside the corresponding closed ball.
    void delete_batch(int x) {
        check_time();
        if ((current_active_count & 255) == 0) check_mb();
        remove_center(x);
        propagate_pairs(x, nullptr);
    }

    void remove_center(int x) {
        scan_ball(x);
        cached_root = -1;
        active[x] = 0;
        --current_active_count;
        for (int p = 1; p < cached_end; ++p) {
            const int v = bfs_queue[p];
            --list_counts[size_t(v) * (k + 1) + bfs_dist[v]];
            --k_degree[v];
            affected_source[v] = 0;
        }
        // Maintain sorted live adjacency. This lets the inner mask loops
        // traverse edges without a per-edge active check.
        for (int v : compact_adj_storage[x]) {
            auto& a = compact_adj_storage[v];
            auto it = std::lower_bound(a.begin(), a.end(), x);
            assert(it != a.end() && *it == x);
            a.erase(it);
        }
    }

    // Called on G-x, with the queue and distances of x in G.
    // A search callback receives only final moves, once per unordered pair.
    template<class Move>
    void propagate_pairs(int x, Move move) {
        if (k < 2 || compact_adj_storage[x].size() < 2) return;
        end_of_ball[0] = 1;
        for (int d = 1; d <= k; ++d) {
            int p = end_of_ball[d - 1];
            while (p < cached_end && bfs_dist[bfs_queue[p]] == d) ++p;
            end_of_ball[d] = p;
        }

        // Only pairs in shells i <= j with i+j <= k can change. Handle
        // equal-shell pairs once, in queue order.
        for (int i = 1; i <= k / 2; ++i) {
            int stop = end_of_ball[i];
            if (i > 1) {
                // If d(a,b) increases on deleting x, so must d(a,y)
                // for the first neighbor y on a shortest x-to-b path.
                // Shell 1 has already identified all such a. Move them
                // to the front without changing any shell boundaries.
                int* q = bfs_queue.data();
                stop = std::partition(q + end_of_ball[i-1], q + stop,
                    [&](int a) { return affected_source[a]; }) - q;
            }
            for (int first = end_of_ball[i-1]; first < stop; ) {
                const int width = std::min(64, stop - first);
                if constexpr (std::is_same_v<Move, std::nullptr_t>) {
                    if (mode == Mode::Cone) update_cone(i, first, width);
                    else update_pairs(i, first, width, move);
                } else {
                    update_pairs(i, first, width, move);
                }
                first += width;
            }
        }
    }

    void adjust_pair(int a, int b, int d, int delta) {
        list_counts[size_t(a) * (k + 1) + d] += delta;
        list_counts[size_t(b) * (k + 1) + d] += delta;
        k_degree[a] += delta;
        k_degree[b] += delta;
    }

    // Reuse the two work arrays of the forward kernel for the first and
    // last rows. Intermediate rows exist only in cone mode (3 <= k <= 6).
    inline uint64_t& row(int t, int v) {
        if (t == 2) return tmp_mask[v];
        if (t == k) return pending[v];
        return memo[t-3][v];
    }

    // A top-level call may stop once all requested bits are present.
    // Recursive calls cache only complete masks for their threshold.
    template<int T, bool Top=false>
    inline uint64_t query(int v, uint64_t all, uint64_t need = 0) {
        constexpr unsigned flag = 1u << (T-2);
        if constexpr (!Top) {
            if ((memo_valid[v] & ~(epoch_step-1)) != batch_token) {
                if (bfs_token[v] != global_token) return 0;
                memo_valid[v] = batch_token;
            }
            if (memo_valid[v] & flag) return row(T,v);
            if (bfs_dist[v] > T + source_layer) return 0;
        }
        uint64_t bits = reach[v];
        if constexpr (Top) {
            if ((bits & need) == need) return bits;
        }
        for (int w : compact_adj_storage[v]) {
            if constexpr (T == 2) bits |= reach[w];
            else bits |= query<T-1>(w, all);
            if constexpr (Top) {
                if ((bits & need) == need) break;
            } else if (bits == all) break;
        }
        if constexpr (!Top) {
            memo_valid[v] |= flag;
            row(T,v) = bits;
        }
        return bits;
    }

    inline uint64_t within(int v, int t, uint64_t all, uint64_t need) {
        switch (t) {
            case 2: return query<2,true>(v, all, need);
            case 3: return query<3,true>(v, all, need);
            case 4: return query<4,true>(v, all, need);
            case 5: return query<5,true>(v, all, need);
            default: assert(t == 6); return query<6,true>(v, all, need);
        }
    }

    void update_cone(int i, int first, int width) {
        const int* q = bfs_queue.data();
        const uint64_t all = ~uint64_t(0) >> (64-width);
        source_layer = i;
        batch_token += epoch_step;
        if (batch_token == 0) {
            std::fill(memo_valid.begin(), memo_valid.end(), 0);
            batch_token = epoch_step;
        }
        for (int b = 0; b < width; ++b) {
            const int u = q[first+b];
            const uint64_t bit = uint64_t(1) << b;
            reach[u] |= bit;
            for (int v : compact_adj_storage[u]) reach[v] |= bit;
        }
        for (int j = i; j <= k-i; ++j) {
            bool any = false;
            const int d = i+j;
            for (int p = end_of_ball[j-1]; p < end_of_ball[j]; ++p) {
                const int v = q[p], par = parent[v];
                uint64_t missing = all;
                if (j > i) missing &= ~row(d-1,par);
                if (i > 1 && !affected_source[v]) missing = 0;
                if (!missing) {
                    row(d,v) = all;
                    continue;
                }
                // Charge each pair once. Both orientations are still
                // needed as certificates for later target layers.
                const uint64_t owned = j > i || p >= first+width ? all :
                    (p <= first ? 0 : (uint64_t(1) << (p-first))-1);
                if ((memo_valid[v] & ~(epoch_step-1)) != batch_token)
                    memo_valid[v] = batch_token;
                for (int t = d; t <= k; ++t) {
                    // R_(t-1)(par) subset R_t(v) subset R_(t+1)(par).
                    // No bound from the right at t=k (truncated distances).
                    uint64_t known = j > i ? row(t-1,par) & missing : 0;
                    uint64_t need = missing & ~known;
                    if (j > i && t < k) need &= row(t+1,par);
                    const uint64_t found = known | (need ? within(v,t,all,need) & need : 0);
                    missing &= ~found;
                    row(t,v) = all & ~missing;
                    if (t < k) memo_valid[v] |= 1u << (t-2);
                    if (t == d && missing) {
                        any = true;
                        if (i == 1) affected_source[v] = 1;
                    }
                    uint64_t change = owned & (t == d ? missing : found);
                    while (change) {
                        adjust_pair(q[first + __builtin_ctzll(change)], v, t, t == d ? -1 : 1);
                        change &= change-1;
                    }
                    // A fully covered base row skips every child. Later
                    // rows of this vertex will never be read as bounds.
                    if (!missing && t == d) break;
                    if (!missing) {
                        for (int h = t+1; h <= k; ++h) row(h,v) = all;
                        break;
                    }
                }
            }
            if (!any) break;
        }
        for (int b = 0; b < width; ++b) {
            const int u = q[first+b];
            reach[u] = 0;
            for (int v : compact_adj_storage[u]) reach[v] = 0;
        }
    }

    template<class Move>
    void update_pairs(int i, int first, int width, Move move) {
        const int* q = bfs_queue.data();
        const uint64_t all = ~uint64_t(0) >> (64 - width);
        for (int p = 1; p < cached_end; ++p) reach[q[p]] = 0;
        for (int b = 0; b < width; ++b) {
            const int u = q[first+b];
            const uint64_t bit = uint64_t(1) << b;
            reach[u] |= bit;
            for (int v : compact_adj_storage[u]) reach[v] |= bit;
        }

        // After t hops, bit b indicates reachability from source b in G-x.
        // Push up to the boundary of B_k(x), then pull into successively
        // smaller balls. A target in B_(k-i) needs at most k-t more hops.
        for (int t = 2; t <= k; ++t) {
            if (t <= k - i) {
                const int last = end_of_ball[i+t-1];
                for (int p = 1; p < last; ++p) tmp_mask[q[p]] = reach[q[p]];
                for (int p = 1; p < last; ++p) {
                    int u = q[p];
                    uint64_t bits = tmp_mask[u];
                    if (!bits) continue;
                    for (int v : compact_adj_storage[u]) reach[v] |= bits;
                }
            } else {
                const int last = end_of_ball[k-i+(k-t)];
                for (int p = 1; p < last; ++p) {
                    int u = q[p];
                    uint64_t bits = reach[u];
                    if (bits != all)
                        for (int v : compact_adj_storage[u]) bits |= reach[v];
                    tmp_mask[u] = bits;
                }
                for (int p = 1; p < last; ++p) reach[q[p]] = tmp_mask[q[p]];
            }

            // A replacement for every two-edge path a-x-y also
            // replaces any longer path starting with that segment.
            if (i == 1 && t == 2 && k > 2) {
                int p = 1;
                while (p < end_of_ball[1] && reach[q[p]] == all) ++p;
                if (p == end_of_ball[1]) return;
            }
            // old distance = min(new distance, i+j). If no replacement
            // exists by i+j, remove the old pair, then reinsert it only
            // at the first later layer in which it becomes reachable.
            if (t < 2*i) continue;
            for (int p = first+1; p < end_of_ball[t-i]; ++p) {
                int v = q[p];
                const bool due = bfs_dist[v] == t-i;
                uint64_t changed;
                if (due) {
                    uint64_t earlier = p-first >= width ? all : (uint64_t(1) << (p-first))-1;
                    changed = earlier & ~reach[v];
                    pending[v] = changed;
                    if (i == 1 && changed) affected_source[v] = 1;
                } else {
                    changed = pending[v] & reach[v];
                    pending[v] ^= changed;
                }
                if constexpr (std::is_same_v<Move, std::nullptr_t>) {
                    while (changed) {
                        int b = __builtin_ctzll(changed);
                        adjust_pair(q[first+b], v, t, due ? -1 : 1);
                        changed &= changed - 1;
                    }
                } else {
                    // A missing pair may still arrive at a later layer.
                    // Commit it only on first arrival, or after the last hop.
                    if (!due) while (changed) {
                        move(q[first + __builtin_ctzll(changed)], v, i+bfs_dist[v], t);
                        changed &= changed - 1;
                    }
                    if (t == k) {
                        uint64_t absent = pending[v];
                        while (absent) {
                            move(q[first + __builtin_ctzll(absent)], v, i+bfs_dist[v], k+1);
                            absent &= absent-1;
                        }
                    }
                }
            }
        }
    }

    void build_internal() {
         
        static std::vector<int> k_sizes; 
        if ((int)k_sizes.size() < n_compact) k_sizes.resize(n_compact);

        long long total_entries = 0;
        int* q_ptr = bfs_queue.data(); 
        int* dist_ptr = bfs_dist.data();
        int* token_ptr = bfs_token.data();

        for (int root = 0; root < n_compact; ++root) {
            if ((root & 255) == 0) { check_time(); check_mb(); }
            global_token++;
            if (global_token == 0) { 
                 std::fill(bfs_token.begin(), bfs_token.end(), 0); 
                 global_token = 1; 
            }

            int q_h = 0, q_t = 0;
            token_ptr[root] = global_token;
            dist_ptr[root] = 0;
            q_ptr[q_t++] = root;

            int count = 0;
            while(q_h < q_t) {
                int u = q_ptr[q_h++];
                int d = dist_ptr[u];
                if (d <= k) count++;
                if (d < k) {
                    for (int v : (*active_adj_ptr)[u]) {
                        if (token_ptr[v] != global_token) {
                            token_ptr[v] = global_token;
                            dist_ptr[v] = d + 1;
                            q_ptr[q_t++] = v;
                        }
                    }
                }
            }
            k_sizes[root] = count;
            total_entries += count;
        }

         
        check_time();
        long long est_pool = total_entries * sizeof(KDNode);
        check_mb_alloc(est_pool);
        if ((long long)pool.capacity() < total_entries) pool.reserve(total_entries + (total_entries >> 2));
        pool.resize(total_entries);
        pool_cursor = 0;

        std::size_t current_map_ptr = 0;
        for(int i=0; i<n_compact; ++i) {
            if ((i & 1023) == 0) { check_time(); check_mb(); }
            map_offset[i] = current_map_ptr;
            int sz = 4;
            int target = k_sizes[i] * 2;
            while(sz < target) sz <<= 1;
            map_mask[i] = sz - 1;
            current_map_ptr += sz;
        }

        if (map_keys.capacity() < current_map_ptr) {
            std::size_t new_cap = current_map_ptr + (current_map_ptr >> 2);
            long long est_map = (long long)new_cap * 12;  
            check_mb_alloc(est_map);
            map_keys.reserve(new_cap);
            map_vals.reserve(new_cap);
            map_ver.reserve(new_cap);
        }

        if (map_keys.size() < current_map_ptr) {
            map_keys.assign(current_map_ptr, EMPTY_KEY);
        } else {
            std::fill(map_keys.begin(), map_keys.begin() + current_map_ptr, EMPTY_KEY);
        }
        if (map_vals.size() < current_map_ptr) {
            map_vals.resize(current_map_ptr);
        }
        if (map_ver.size() < current_map_ptr) {
            map_ver.resize(current_map_ptr, 0);
        } else {
            std::fill(map_ver.begin(), map_ver.begin() + current_map_ptr, 0);
        }

         
        for (int root = 0; root < n_compact; ++root) {
            if ((root & 255) == 0) { check_time(); check_mb(); }
            global_token++;
            int q_h = 0, q_t = 0;
            token_ptr[root] = global_token;
            dist_ptr[root] = 0;
            q_ptr[q_t++] = root;

            std::size_t base = map_offset[root];
            int mask = map_mask[root];
            int* keys_base = map_keys.data() + base;
            int* vals_base = map_vals.data() + base;
            int* vers_base = map_ver.data() + base;
            int ver = global_map_ver;

            while(q_h < q_t) {
                int u = q_ptr[q_h++];
                int d = dist_ptr[u];

                int p_idx = pool_cursor++;
                KDNode& node = pool[p_idx];
                node.node_id = u;  
                node.dist = d;
                node.upper_degree = 0;
                node.prev = NULL_PTR;

                int x = u;
                x ^= x >> 16; x *= 0x85ebca6b; x ^= x >> 13; x *= 0xc2b2ae35; x ^= x >> 16;
                int pos = x & mask;

                while (vers_base[pos] == ver && keys_base[pos] != EMPTY_KEY) {
                      pos = (pos + 1) & mask;
                }
                keys_base[pos] = u;
                vals_base[pos] = p_idx;
                vers_base[pos] = ver; 

                if (d > 0 && d <= k) {
                    int head_idx = root * (k + 1) + d;
                    int old_head = heads[head_idx];
                    node.next = old_head;
                    if (old_head != NULL_PTR) pool[old_head].prev = p_idx;
                    heads[head_idx] = p_idx;
                    list_counts[head_idx]++;
                } else {
                    node.next = NULL_PTR;
                }

                if (d < k) {
                    for (int v : (*active_adj_ptr)[u]) {
                        if (token_ptr[v] != global_token) {
                            token_ptr[v] = global_token;
                            dist_ptr[v] = d + 1;
                            q_ptr[q_t++] = v;
                        }
                    }
                }
            }
        }

         
        for (int root = 0; root < n_compact; ++root) {
            if ((root & 255) == 0) { check_time(); check_mb(); }
            for (int d = 1; d <= k; ++d) {
                int curr = heads[root * (k + 1) + d];
                while (curr != NULL_PTR) {
                    KDNode& u_node = pool[curr];
                    int u = u_node.node_id;
                    int cnt = 0;
                    for (int parent : (*active_adj_ptr)[u]) {
                        int p_idx = get_pool_idx_internal(root, parent);
                        if (p_idx != NULL_PTR && pool[p_idx].dist == d - 1) {
                            cnt++;
                        }
                    }
                    u_node.upper_degree = cnt;
                    curr = u_node.next;
                }
            }
        }

         
        for (int root = 0; root < n_compact; ++root) {
            int deg = 0;
            int base = root * (k + 1);
            for (int d = 1; d <= k; ++d) deg += list_counts[base + d];
            k_degree[root] = deg;
        }
    }

    FORCE_INLINE int get_pool_idx_internal(int root, int u) const {
        const int mask = map_mask[root];
        const std::size_t base = map_offset[root];
        int x = u;
        x ^= x >> 16; x *= 0x85ebca6b; x ^= x >> 13; x *= 0xc2b2ae35; x ^= x >> 16;
        int pos = x & mask;
        const int ver = global_map_ver;
        const int* vers = map_ver.data() + base;
        const int* keys = map_keys.data() + base;
        const int* vals = map_vals.data() + base;
        while (true) {
            if (vers[pos] != ver) return NULL_PTR;
            if (keys[pos] == u) return vals[pos];
            pos = (pos + 1) & mask;
        }
    }

    FORCE_INLINE int get_head_idx(int root, int d) const { return root * (k + 1) + d; }

     
    void insert_to_list_internal(int viewer, int u, int d) {
        int p_idx = get_pool_idx_internal(viewer, u);
        int head_idx = get_head_idx(viewer, d);
        int old_head_ptr = heads[head_idx];

        pool[p_idx].dist = d;
        pool[p_idx].next = old_head_ptr;
        pool[p_idx].prev = NULL_PTR;

        if (old_head_ptr != NULL_PTR) pool[old_head_ptr].prev = p_idx;

        heads[head_idx] = p_idx;
        list_counts[head_idx]++;
        k_degree[viewer]++;
    }

    void remove_from_list_internal(int viewer, int u) {
        int p_idx = get_pool_idx_internal(viewer, u);
        int d = pool[p_idx].dist;
        int head_idx = get_head_idx(viewer, d);
        
        int prev_ptr = pool[p_idx].prev;
        int next_ptr = pool[p_idx].next;

        if (prev_ptr != NULL_PTR) {
            pool[prev_ptr].next = next_ptr;
        } else {
            if (heads[head_idx] == p_idx) heads[head_idx] = next_ptr;
        }

        if (next_ptr != NULL_PTR) {
            pool[next_ptr].prev = prev_ptr;
        }

        pool[p_idx].prev = NULL_PTR;
        pool[p_idx].next = NULL_PTR;

        if (list_counts[head_idx] > 0) list_counts[head_idx]--;
        k_degree[viewer]--;
    }

    int count_active_parents_internal(int root, int u, int h_minus_1) const {
        if (h_minus_1 < 0) return 0;
        if (h_minus_1 == 0) {
             for (int neighbor : (*active_adj_ptr)[u]) {
                 if (neighbor == root) return 1; 
             }
             return 0;
        }
        int cnt = 0;
        for (int v : (*active_adj_ptr)[u]) {
            if (!active[v]) continue;
            int v_ptr = get_pool_idx_internal(root, v);
            if (v_ptr != NULL_PTR && pool[v_ptr].dist == h_minus_1) cnt++;
        }
        return cnt;
    }

    void update_view_internal(int root, int src) {
        check_time();
        check_mb();
        int src_ptr = get_pool_idx_internal(root, src);
        if (src_ptr == NULL_PTR) return;
        int d = pool[src_ptr].dist;
        if (d == -1 || d > k) return;

        remove_from_list_internal(root, src);
        pool[src_ptr].dist = -1;
        pool[src_ptr].upper_degree = 0;

        if (d >= k) return;
        int h = d + 1;
        buf_U.clear(); buf_Uprime.clear();

        for (int v : (*active_adj_ptr)[src]) {
            if (!active[v]) continue;
            int v_ptr = get_pool_idx_internal(root, v);
            if (v_ptr != NULL_PTR && pool[v_ptr].dist == h) {
                pool[v_ptr].upper_degree--;
                if (pool[v_ptr].upper_degree == 0) buf_U.push_back(v);
            }
        }

        int iter_guard = 0;
        while (h <= k && (!buf_U.empty() || !buf_Uprime.empty())) {
            if ((iter_guard++ & 255) == 0) { check_time(); check_mb(); }
            for (int u : buf_U) {
                int u_ptr = get_pool_idx_internal(root, u);
                if (u_ptr != NULL_PTR && pool[u_ptr].dist == h) {
                    remove_from_list_internal(root, u);
                    pool[u_ptr].dist = -1;
                    pool[u_ptr].upper_degree = 0;
                }
            }
            buf_Keep.clear();
            for (int s : buf_Uprime) {
                int cnt = count_active_parents_internal(root, s, h - 1);
                if (cnt > 0) {
                    int s_ptr = get_pool_idx_internal(root, s);
                    pool[s_ptr].dist = h;
                    pool[s_ptr].upper_degree = cnt;
                    insert_to_list_internal(root, s, h);
                } else {
                    buf_Keep.push_back(s);
                }
            }
            buf_S.clear();
            if (h < k) {
                for (int u : buf_U) {
                      for (int v : (*active_adj_ptr)[u]) {
                          if (!active[v]) continue;
                          int v_ptr = get_pool_idx_internal(root, v);
                          if (v_ptr != NULL_PTR && pool[v_ptr].dist == h + 1) {
                              pool[v_ptr].upper_degree--;
                              if (pool[v_ptr].upper_degree == 0) buf_S.push_back(v);
                          }
                      }
                }
                for (int u : buf_Keep) {
                      for (int v : (*active_adj_ptr)[u]) {
                          if (!active[v]) continue;
                          int v_ptr = get_pool_idx_internal(root, v);
                          if (v_ptr != NULL_PTR && pool[v_ptr].dist == h + 1) {
                              pool[v_ptr].upper_degree--;
                              if (pool[v_ptr].upper_degree == 0) buf_S.push_back(v);
                          }
                      }
                }
            }
            buf_Uprime.clear();
            buf_Uprime.insert(buf_Uprime.end(), buf_U.begin(), buf_U.end());
            buf_Uprime.insert(buf_Uprime.end(), buf_Keep.begin(), buf_Keep.end());
            buf_U = buf_S;
            h++;
        }
    }

    void delete_vertex_internal(int src_compact) {
        if (!active[src_compact]) return;
        static std::vector<int> roots_buffer; 
        roots_buffer.clear();
        int limit = k;
        for (int d = 1; d <= limit; ++d) {
            int curr_ptr = heads[get_head_idx(src_compact, d)];
            while (curr_ptr != NULL_PTR) {
                roots_buffer.push_back(pool[curr_ptr].node_id);
                curr_ptr = pool[curr_ptr].next;
            }
        }
        active[src_compact] = 0;
        current_active_count--;
        for (int root : roots_buffer) {
            if (active[root]) update_view_internal(root, src_compact);
        }
    }

public:
     
     
    void delete_vertex(int raw_u) {
        int u = map_raw_to_compact[raw_u];
        if (u != -1 && active[u]) {
             if (mode == Mode::Batch || mode == Mode::Cone) delete_batch(u);
             else if (mode == Mode::Bfs) delete_bfs(u);
             else delete_vertex_internal(u);
        }
    }

     
    int get_k_degree(int raw_u) const {
        int u = map_raw_to_compact[raw_u];
        return (u != -1 && active[u]) ? k_degree[u] : 0;
    }

     
    int get_current_size_layer(int raw_root, int d) const {
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return 0;
        if (d < 1 || d > k) return 0; 
        return list_counts[root * (k + 1) + d];
    }

     
    int get_current_size(int raw_root) const {
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return 0;
        return 1 + k_degree[root];
    }

     
    int get_current_size_dis(int raw_root) const {
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return 0;
        int count = 1; 
        int base = root * (k + 1);
        for (int d = 1; d <= k; ++d) count += list_counts[base + d] * d;
        return count;
    }

     
    int get_current_size(int raw_root, int k_val) const {
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return 0;
        int count = 1; 
        int base = root * (k + 1);
        int limit = std::min(k_val, k);
        for (int d = 1; d <= limit; ++d) count += list_counts[base + d];
        return count;
    }
    std::vector<int> get_layer(int raw_root, int k_val) const {
        std::vector<int> ans(k + 1, INT_MAX);
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return ans;
        std::fill(ans.begin(), ans.end(), 0);
        int base = root * (k + 1);
        int limit = std::min(k_val, k);
        ans[0] = k_degree[root];
        for (int d = 1; d <= limit; ++d) ans[d] = (list_counts[base + d]);
        return ans;
    }
    bool is_active(int raw_u) const {
        int u = map_raw_to_compact[raw_u];
        return (u != -1 && active[u]);
    }

    std::vector<int> get_active_raw_vertices() const {
        std::vector<int> vertices;
        vertices.reserve(current_active_count);
        for (int raw = 0; raw < n_raw; ++raw) {
            const int compact = map_raw_to_compact[raw];
            if (compact != -1 && active[compact]) vertices.push_back(raw);
        }
        return vertices;
    }

    int get_n() const { return n_raw; }
    
    int get_total_active_count() const { 
        if (n_compact == 0 && _init_adj != nullptr && _init_deleted != nullptr) {
            int cnt = 0;
            int n = _init_adj->size();
            for(int i=0; i<n; ++i) {
                if (!(*_init_deleted)[i]) cnt++;
            }
            return cnt;
        }
        return current_active_count; 
    }

    long long get_active_edge_count() const {
        if (n_compact == 0 && _init_adj != nullptr && _init_deleted != nullptr) {
             long long m = 0;
             int n = _init_adj->size();
             const auto& adj = *_init_adj;
             const auto& del = *_init_deleted;
             for (int u = 0; u < n; ++u) {
                 if (!del[u]) {
                     for (int v : adj[u]) {
                         if (!del[v]) m++;
                     }
                 }
             }
             return m / 2;
        }

        long long m = 0;
        for (int u = 0; u < n_compact; ++u) {
            if (active[u]) {
                for (int v : compact_adj_storage[u]) {
                    if (active[v]) {
                        m++;
                    }
                }
            }
        }
        return m / 2;
    }

    int get_distance(int raw_i, int raw_j) const {
        if (raw_i == raw_j) return 0;
        int i = map_raw_to_compact[raw_i];
        int j = map_raw_to_compact[raw_j];
        
        if (i == -1 || j == -1 || !active[i] || !active[j]) return std::numeric_limits<int>::max();
        
        if (mode != Mode::Original) {
            scan_ball(i);
            return bfs_token[j] == global_token ? bfs_dist[j] : INT_MAX;
        }
        int p_idx = get_pool_idx_internal(i, j);
        if (p_idx == NULL_PTR) return std::numeric_limits<int>::max();
        int d = pool[p_idx].dist;
        return (d >= 0 && d <= k) ? d : std::numeric_limits<int>::max();
    }

    std::vector<int> get_k_neighbors(int raw_root, int k_val) const {
        std::vector<int> result;
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return result;

        int limit = std::min(k_val, k);
        if (mode != Mode::Original) {
            scan_ball(root);
            result.reserve(k_degree[root]);
            for (int i = 1; i < cached_end && bfs_dist[bfs_queue[i]] <= limit; ++i)
                result.push_back(map_compact_to_raw[bfs_queue[i]]);
            return result;
        }
        for (int d = 1; d <= limit; ++d) {
            int curr = heads[get_head_idx(root, d)];
            while (curr != NULL_PTR) {
                 
                result.push_back(map_compact_to_raw[pool[curr].node_id]);
                curr = pool[curr].next;
            }
        }
        return result;
    }

    template<typename Func>
    void visit_k_neighbors(int raw_root, int L, int R, Func func) const {
        int root = map_raw_to_compact[raw_root];
        if (root == -1 || !active[root]) return;
        if (mode != Mode::Original) {
            scan_ball(root);
            std::vector<int> selected;
            for (int i = 1; i < cached_end; ++i) {
                int v = bfs_queue[i];
                if (L <= bfs_dist[v] && bfs_dist[v] <= R)
                    selected.push_back(map_compact_to_raw[v]);
            }
            for (int v : selected) func(v);
            return;
        }
        for (int d = L; d <= R; ++d) {
            int curr = heads[get_head_idx(root, d)];
            while (curr != NULL_PTR) {
                 
                func(map_compact_to_raw[pool[curr].node_id]);
                curr = pool[curr].next;
            }
        }
    }
    
     
    void set_logging(bool enable) { (void)enable; }
    void clear_history() {}
    
    BatchScratch bound_scratch() {
        if (mode != Mode::Batch || n_raw != n_compact) return {};
        return {reach.data(), tmp_mask.data(), pending.data(), size_t(n_compact)};
    }

    int get_initial_lb() const { return initial_lb; }
};

using KDN = SparseKDN;
}
