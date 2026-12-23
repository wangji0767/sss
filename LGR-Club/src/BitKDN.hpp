  
#pragma once

 
#pragma GCC optimize("O3", "unroll-loops", "inline-functions", "no-strict-aliasing")
#pragma GCC target("avx2", "bmi2", "popcnt", "lzcnt", "tune=native")

#include <vector>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <immintrin.h>  
#include <stdexcept>
#include <memory>
#include <cstdlib>
#include <limits>
#include <climits>

extern void check_time();

 
#define CACHE_LINE_SIZE 64
#define PREFETCH_DISTANCE 4

 
#define LIKELY(x)   __builtin_expect(!!(x), 1)
#define UNLIKELY(x) __builtin_expect(!!(x), 0)

 
#define PREFETCH_READ(addr)  _mm_prefetch((const char*)(addr), _MM_HINT_T0)
#define PREFETCH_WRITE(addr) _mm_prefetch((const char*)(addr), _MM_HINT_T1)
#define PREFETCH_NTA(addr)   _mm_prefetch((const char*)(addr), _MM_HINT_NTA)

 
#ifndef FORCE_INLINE
    #if defined(__GNUC__) || defined(__clang__)
        #define FORCE_INLINE __attribute__((always_inline)) inline
    #else
        #define FORCE_INLINE inline
    #endif
#endif

#if defined(_MSC_VER)
    #include <intrin.h>
    #define CTZ(x) _tzcnt_u64(x)
    #define POPCNT(x) __popcnt64(x)
    #define BLSR(x) _blsr_u64(x)
#else
    #include <x86intrin.h>
    #define CTZ(x) __builtin_ctzll(x)
    #define POPCNT(x) __builtin_popcountll(x)
    #define BLSR(x) _blsr_u64(x)
#endif

namespace BitKDN {

 
template <typename T>
struct AlignedAllocator {
    using value_type = T;
    AlignedAllocator() noexcept = default;
    template <typename U> AlignedAllocator(const AlignedAllocator<U>&) noexcept {}
    T* allocate(std::size_t n) {
        if (n == 0) return nullptr;
        void* ptr = nullptr;
        if (posix_memalign(&ptr, 32, n * sizeof(T)) != 0) throw std::bad_alloc();
        return static_cast<T*>(ptr);
    }
    void deallocate(T* p, std::size_t) noexcept { free(p); }
};

 
class KDNDSatur;

 
class KDN {
    friend class KDNDSatur;

private:
    using AlignedVec = std::vector<uint64_t, AlignedAllocator<uint64_t>>;

     
    int n_cap = 0;
    int current_n = 0;
    int k_val = 0;
    int stride = 0;       
    int stride_256 = 0;   

     
    AlignedVec adj_pool; 
    AlignedVec layers_pool; 
    AlignedVec active_mask; 

     
    std::vector<uint8_t> dist_map;
    std::vector<uint16_t> upper_degrees;
    std::vector<int> current_sizes;

     
    AlignedVec buf_visited;
    AlignedVec buf_frontier;
    AlignedVec buf_next;
    AlignedVec buf_temp;

     
    struct LogU64 { uint64_t* ptr; uint64_t val; };
    struct LogU16 { uint16_t* ptr; uint16_t val; };
    struct LogU8  { uint8_t* ptr; uint8_t  val; };
    struct LogI32 { int* ptr; int val; };
    struct Checkpoint { int idx_u64, idx_u16, idx_u8, idx_i32; };

    std::vector<LogU64> hist_u64;
    std::vector<LogU16> hist_u16;
    std::vector<LogU8>  hist_u8;
    std::vector<LogI32> hist_i32;
    std::vector<Checkpoint> checkpoints;

     
    FORCE_INLINE void avx_zero(uint64_t* __restrict__ dst) {
        __m256i zero = _mm256_setzero_si256();
        __m256i* d = reinterpret_cast<__m256i*>(dst);
        
         
        int i = 0;
        for (; i + 3 < stride_256; i += 4) {
            _mm256_store_si256(d + i, zero);
            _mm256_store_si256(d + i + 1, zero);
            _mm256_store_si256(d + i + 2, zero);
            _mm256_store_si256(d + i + 3, zero);
        }
        for (; i < stride_256; ++i) {
            _mm256_store_si256(d + i, zero);
        }
    }

    FORCE_INLINE void avx_or_inplace(uint64_t* __restrict__ dst, const uint64_t* __restrict__ src) {
        __m256i* d = reinterpret_cast<__m256i*>(dst);
        const __m256i* s = reinterpret_cast<const __m256i*>(src);
        
         
        int i = 0;
        for (; i + 3 < stride_256; i += 4) {
            if (LIKELY(i + PREFETCH_DISTANCE < stride_256)) {
                PREFETCH_READ(&s[i + PREFETCH_DISTANCE]);
                PREFETCH_WRITE(&d[i + PREFETCH_DISTANCE]);
            }
            
            _mm256_store_si256(d+i, _mm256_or_si256(_mm256_load_si256(d+i), _mm256_load_si256(s+i)));
            _mm256_store_si256(d+i+1, _mm256_or_si256(_mm256_load_si256(d+i+1), _mm256_load_si256(s+i+1)));
            _mm256_store_si256(d+i+2, _mm256_or_si256(_mm256_load_si256(d+i+2), _mm256_load_si256(s+i+2)));
            _mm256_store_si256(d+i+3, _mm256_or_si256(_mm256_load_si256(d+i+3), _mm256_load_si256(s+i+3)));
        }
        for (; i < stride_256; ++i) {
            _mm256_store_si256(d+i, _mm256_or_si256(_mm256_load_si256(d+i), _mm256_load_si256(s+i)));
        }
    }

    FORCE_INLINE void avx_and_not_inplace(uint64_t* __restrict__ dst, const uint64_t* __restrict__ src) {
        __m256i* d = reinterpret_cast<__m256i*>(dst);
        const __m256i* s = reinterpret_cast<const __m256i*>(src);
        
         
        int i = 0;
        for (; i + 3 < stride_256; i += 4) {
            _mm256_store_si256(d+i, _mm256_andnot_si256(_mm256_load_si256(s+i), _mm256_load_si256(d+i)));
            _mm256_store_si256(d+i+1, _mm256_andnot_si256(_mm256_load_si256(s+i+1), _mm256_load_si256(d+i+1)));
            _mm256_store_si256(d+i+2, _mm256_andnot_si256(_mm256_load_si256(s+i+2), _mm256_load_si256(d+i+2)));
            _mm256_store_si256(d+i+3, _mm256_andnot_si256(_mm256_load_si256(s+i+3), _mm256_load_si256(d+i+3)));
        }
        for (; i < stride_256; ++i) {
            _mm256_store_si256(d+i, _mm256_andnot_si256(_mm256_load_si256(s+i), _mm256_load_si256(d+i)));
        }
    }
    
    FORCE_INLINE bool avx_is_empty(const uint64_t* __restrict__ src) const {
        const __m256i* s = reinterpret_cast<const __m256i*>(src);
        __m256i acc = _mm256_setzero_si256();
        
         
        int i = 0;
        for (; i + 3 < stride_256; i += 4) {
            __m256i v0 = _mm256_load_si256(s + i);
            __m256i v1 = _mm256_load_si256(s + i + 1);
            __m256i v2 = _mm256_load_si256(s + i + 2);
            __m256i v3 = _mm256_load_si256(s + i + 3);
            acc = _mm256_or_si256(acc, _mm256_or_si256(_mm256_or_si256(v0, v1), _mm256_or_si256(v2, v3)));
        }
        for (; i < stride_256; ++i) {
            acc = _mm256_or_si256(acc, _mm256_load_si256(s + i));
        }
        
        return _mm256_testz_si256(acc, acc);
    }

    FORCE_INLINE int avx_popcnt_and(const uint64_t* __restrict__ srcA, const uint64_t* __restrict__ srcB) const {
        const __m256i* a = reinterpret_cast<const __m256i*>(srcA);
        const __m256i* b = reinterpret_cast<const __m256i*>(srcB);
        
        int cnt = 0;
        int i = 0;
        
         
        for (; i + 3 < stride_256; i += 4) {
            __m256i v0 = _mm256_and_si256(_mm256_load_si256(a + i), _mm256_load_si256(b + i));
            __m256i v1 = _mm256_and_si256(_mm256_load_si256(a + i + 1), _mm256_load_si256(b + i + 1));
            __m256i v2 = _mm256_and_si256(_mm256_load_si256(a + i + 2), _mm256_load_si256(b + i + 2));
            __m256i v3 = _mm256_and_si256(_mm256_load_si256(a + i + 3), _mm256_load_si256(b + i + 3));
            
             
            cnt += POPCNT(_mm256_extract_epi64(v0, 0)) + POPCNT(_mm256_extract_epi64(v0, 1)) +
                   POPCNT(_mm256_extract_epi64(v0, 2)) + POPCNT(_mm256_extract_epi64(v0, 3));
            cnt += POPCNT(_mm256_extract_epi64(v1, 0)) + POPCNT(_mm256_extract_epi64(v1, 1)) +
                   POPCNT(_mm256_extract_epi64(v1, 2)) + POPCNT(_mm256_extract_epi64(v1, 3));
            cnt += POPCNT(_mm256_extract_epi64(v2, 0)) + POPCNT(_mm256_extract_epi64(v2, 1)) +
                   POPCNT(_mm256_extract_epi64(v2, 2)) + POPCNT(_mm256_extract_epi64(v2, 3));
            cnt += POPCNT(_mm256_extract_epi64(v3, 0)) + POPCNT(_mm256_extract_epi64(v3, 1)) +
                   POPCNT(_mm256_extract_epi64(v3, 2)) + POPCNT(_mm256_extract_epi64(v3, 3));
        }
        
         
        for (; i < stride_256; ++i) {
            __m256i v = _mm256_and_si256(_mm256_load_si256(a + i), _mm256_load_si256(b + i));
            cnt += POPCNT(_mm256_extract_epi64(v, 0)) + POPCNT(_mm256_extract_epi64(v, 1)) +
                   POPCNT(_mm256_extract_epi64(v, 2)) + POPCNT(_mm256_extract_epi64(v, 3));
        }
        
        return cnt;
    }

     
    FORCE_INLINE void record_u64(uint64_t* ptr) { hist_u64.push_back({ptr, *ptr}); }
    FORCE_INLINE void record_u16(uint16_t* ptr) { hist_u16.push_back({ptr, *ptr}); }
    FORCE_INLINE void record_u8(uint8_t* ptr) { hist_u8.push_back({ptr, *ptr}); }
    FORCE_INLINE void record_i32(int* ptr) { hist_i32.push_back({ptr, *ptr}); }
    FORCE_INLINE void dec_upper_degree(int idx) {
        record_u16(&upper_degrees[idx]);
        upper_degrees[idx]--;
    }

    FORCE_INLINE void apply_mask_and_log(uint64_t* layer, const uint64_t* mask_buf) {
        for (int i = 0; i < stride; ++i) {
            if (UNLIKELY(mask_buf[i])) {
                record_u64(&layer[i]);
                layer[i] &= ~mask_buf[i];
            }
        }
    }

     
    template<typename Func>
    FORCE_INLINE void iterate_bits(const uint64_t* __restrict__ bits, Func func) const {
        for (int i = 0; i < stride; ++i) {
             
            if (LIKELY(i + PREFETCH_DISTANCE < stride)) {
                PREFETCH_READ(&bits[i + PREFETCH_DISTANCE]);
            }
            
            uint64_t w = bits[i];
            while (w) {
                int bit = CTZ(w);
                func((i << 6) + bit);
                w = BLSR(w);
            }
        }
    }

public:
    KDN() = default;

    void ensure_capacity(int n) {
        if (n <= n_cap) return;
        int new_cap = std::max(n, (int)(n_cap * 1.5));
        
        int raw_u64 = (new_cap + 63) / 64;
        stride = (raw_u64 + 3) & ~3;
        stride_256 = stride / 4;
        n_cap = new_cap;

        adj_pool.resize((size_t)n_cap * stride);
        active_mask.resize(stride);
        
        buf_visited.resize(stride); 
        buf_frontier.resize(stride);
        buf_next.resize(stride);
        buf_temp.resize(stride);
        
        dist_map.resize((size_t)n_cap * n_cap);
        upper_degrees.resize((size_t)n_cap * n_cap);
        current_sizes.resize(n_cap);

        hist_u64.reserve(n_cap * 64);
        hist_u16.reserve(n_cap * 64);
        hist_u8.reserve(n_cap * 64);
        hist_i32.reserve(n_cap * 16);
        checkpoints.reserve(1024);
    }

    __attribute__((hot))
    void init(int n, int k, const std::vector<std::vector<int>>& graph) {
        ensure_capacity(n);
        current_n = n;
        k_val = k;
        
        std::memset(adj_pool.data(), 0, (size_t)n * stride * sizeof(uint64_t));
        uint64_t* adj = adj_pool.data();
        for (int u = 0; u < n; ++u) {
            for (int v : graph[u]) {
                adj[(size_t)u * stride + (v >> 6)] |= (1ULL << (v & 63));
            }
        }
        
        size_t layer_sz = (size_t)n * (k + 1) * stride;
        if (layers_pool.size() < layer_sz) layers_pool.resize(layer_sz);
        rebuild();
    }

    __attribute__((hot, optimize("O3")))
    void rebuild() {
        hist_u64.clear(); 
        hist_u16.clear(); 
        hist_u8.clear(); 
        hist_i32.clear();
        checkpoints.clear();
        
        std::memset(dist_map.data(), 255, dist_map.size());
        std::memset(upper_degrees.data(), 0, upper_degrees.size() * 2);
        std::memset(layers_pool.data(), 0, layers_pool.size() * 8);
        
         
        std::memset(active_mask.data(), 0, stride * 8);
        
         
        int full_words = current_n >> 6;   
        for (int i = 0; i < full_words; ++i) {
            active_mask[i] = ~0ULL;
        }
        
         
        int remaining_bits = current_n & 63;
        if (remaining_bits > 0) {
            active_mask[full_words] = (1ULL << remaining_bits) - 1;
        }

        uint64_t* layers = layers_pool.data();
        const uint64_t* adj = adj_pool.data();
        
         
        for (int root = 0; root < current_n; ++root) {
            if ((root & 15) == 0) check_time();
            
            avx_zero(buf_visited.data());
            avx_zero(buf_frontier.data());
            
            int r_idx = root >> 6;
            uint64_t r_bit = 1ULL << (root & 63);
            buf_frontier[r_idx] = r_bit;
            buf_visited[r_idx] = r_bit;
            dist_map[root * current_n + root] = 0;
            
             
            uint64_t* l_layer0 = layers + (size_t)(root * (k_val + 1) + 0) * stride;
            l_layer0[r_idx] = r_bit;

            for (int d = 0; d < k_val; ++d) {
                avx_zero(buf_next.data());
                
                 
                iterate_bits(buf_frontier.data(), [&](int u){
                    const uint64_t* adj_u = adj + (size_t)u * stride;
                    avx_or_inplace(buf_next.data(), adj_u);
                });
                
                avx_and_not_inplace(buf_next.data(), buf_visited.data());
                
                if (UNLIKELY(avx_is_empty(buf_next.data()))) break;

                uint64_t* l_target = layers + (size_t)(root * (k_val + 1) + (d + 1)) * stride;
                std::memcpy(l_target, buf_next.data(), stride * 8);
                
                iterate_bits(buf_next.data(), [&](int v){ 
                    dist_map[root*current_n + v] = d+1; 
                });
                
                avx_or_inplace(buf_visited.data(), buf_next.data());
                std::memcpy(buf_frontier.data(), buf_next.data(), stride * 8);
            }
        }

         
        for(int root=0; root<current_n; ++root) {
            if ((root & 15) == 0) check_time();
            for(int d=1; d<=k_val; ++d) {
                uint64_t* l_curr = layers + (size_t)(root*(k_val+1)+d)*stride;
                uint64_t* l_prev = layers + (size_t)(root*(k_val+1)+d-1)*stride;
                iterate_bits(l_curr, [&](int u){
                    upper_degrees[root*current_n + u] = avx_popcnt_and(adj + (size_t)u*stride, l_prev);
                });
            }
        }

        for (int root = 0; root < current_n; ++root) {
            int count = 1;
            const uint64_t* l_base = layers_pool.data() + (size_t)root * (k_val + 1) * stride;
            for (int d = 1; d <= k_val; ++d) {
                count += avx_popcnt_and(l_base + (size_t)d * stride, active_mask.data());
            }
            current_sizes[root] = count;
        }
    }

     
    void push_checkpoint() {
        checkpoints.push_back({(int)hist_u64.size(), (int)hist_u16.size(), (int)hist_u8.size(), (int)hist_i32.size()});
    }

    void pop_checkpoint() {
        if(UNLIKELY(checkpoints.empty())) return;
        Checkpoint cp = checkpoints.back(); 
        checkpoints.pop_back();
        while((int)hist_i32.size() > cp.idx_i32) { 
            *hist_i32.back().ptr = hist_i32.back().val; 
            hist_i32.pop_back(); 
        }
        while((int)hist_u8.size() > cp.idx_u8) { 
            *hist_u8.back().ptr = hist_u8.back().val; 
            hist_u8.pop_back(); 
        }
        while((int)hist_u16.size() > cp.idx_u16) { 
            *hist_u16.back().ptr = hist_u16.back().val; 
            hist_u16.pop_back(); 
        }
        while((int)hist_u64.size() > cp.idx_u64) { 
            *hist_u64.back().ptr = hist_u64.back().val; 
            hist_u64.pop_back(); 
        }
    }

    __attribute__((hot))
    void delete_vertex(int src, std::vector<std::pair<int, int>>* out_broken_edges = nullptr) {
         
        int word = src >> 6; 
        uint64_t bit = 1ULL << (src & 63);
        if(!(active_mask[word] & bit)) return;
        
        record_u64(&active_mask[word]); 
        active_mask[word] &= ~bit;
        record_i32(&current_sizes[src]);
        current_sizes[src] = 0;

        for(int root=0; root<current_n; ++root) {
            if ((root & 63) == 0) check_time();
            uint8_t d = dist_map[root*current_n + src];
            if(UNLIKELY(d == 255 || d > k_val)) continue;
            update_view(root, src, d, out_broken_edges);
        }
    }

    FORCE_INLINE bool is_active(int u) const {
         
         
        return (active_mask[u>>6] >> (u&63)) & 1; 
    }
    
    FORCE_INLINE int get_n() const { return current_n; }
    FORCE_INLINE int get_k() const { return k_val; }

    __attribute__((hot, pure))
    int get_current_size(int root) const {
        if (UNLIKELY(!is_active(root))) return 0;
        return current_sizes[root];
    }

    __attribute__((pure))
    bool validate_current_sizes(int max_roots = 64) const {
        int n = std::min(current_n, max_roots);
        for (int root = 0; root < n; ++root) {
            int expected = is_active(root) ? get_current_size_slow(root) : 0;
            if (current_sizes[root] != expected) return false;
        }
        return true;
    }
    std::vector<int> get_layer(int root) const {
        std::vector<int> ans(k_val + 1);
        if (UNLIKELY(!is_active(root))) return ans;
        const uint64_t* l_base = layers_pool.data() + (size_t)root * (k_val + 1) * stride;
        for (int d = 1; d <= k_val; ++d) {
            ans[d] = avx_popcnt_and(l_base + (size_t)d * stride, active_mask.data());
            ans[0] += ans[d];
             
        }
        return ans;
    }
    int get_current_dis(int root) const {
        if (UNLIKELY(!is_active(root))) return 0;
        int count = 1; 
        const uint64_t* l_base = layers_pool.data() + (size_t)root * (k_val + 1) * stride;
        for (int d = 1; d <= k_val; ++d) {
            count += avx_popcnt_and(l_base + (size_t)d * stride, active_mask.data()) * d;
        }
        return count;
    }

    __attribute__((pure))
    FORCE_INLINE int get_distance(int u, int v) const {
         
         
        if (u == v) return 0;
        if (!is_active(u) || !is_active(v)) return 255;
        int d = dist_map[u * current_n + v];
        return (d == 255) ? (k_val + 1) : d;
    }

     
    int get_min_k_degree_vertex() const {
        int min_u = -1;
        int min_size = INT_MAX;
        
        for (int u = 0; u < current_n; ++u) {
            if (is_active(u)) {
                int sz = get_current_size(u);
                if (sz < min_size) {
                    min_size = sz;
                    min_u = u;
                }
            }
        }
        return min_u;
    }
    
     
    int get_total_active_count() const {
        int count = 0;
        for (int i = 0; i < stride; ++i) {
            count += POPCNT(active_mask[i]);
        }
        return count;
    }

    std::vector<int> get_k_neighbors(int u, int k) const {
        std::vector<int> nbrs;
        if (UNLIKELY(!is_active(u))) return nbrs;
        
        const uint64_t* l_base = layers_pool.data() + (size_t)u * (k_val + 1) * stride;
        int limit = std::min(k, k_val);
        
        for (int d = 1; d <= limit; ++d) {
            const uint64_t* layer = l_base + (size_t)d * stride;
            iterate_bits(layer, [&](int v){
                if (LIKELY(is_active(v))) nbrs.push_back(v);
            });
        }
        return nbrs;
    }

private:
    __attribute__((pure))
    int get_current_size_slow(int root) const {
        if (UNLIKELY(!is_active(root))) return 0;
        int count = 1;
        const uint64_t* l_base = layers_pool.data() + (size_t)root * (k_val + 1) * stride;
        for (int d = 1; d <= k_val; ++d) {
            count += avx_popcnt_and(l_base + (size_t)d * stride, active_mask.data());
        }
        return count;
    }

    __attribute__((hot, optimize("O3")))
    void update_view(int root, int src, int d_src, std::vector<std::pair<int, int>>* out_broken_edges) {
        uint64_t* layers_base = layers_pool.data() + (size_t)root * (k_val + 1) * stride;
        bool update_size = is_active(root) && root != src;
        
         
        {
            int w = src >> 6;
            uint64_t b = 1ULL << (src & 63);
            uint64_t* l_ptr = layers_base + (size_t)d_src * stride;
            
            if (UNLIKELY(!(l_ptr[w] & b))) return;
            
            record_u64(&l_ptr[w]); 
            l_ptr[w] &= ~b;
            
            int idx = root * current_n + src;
            if (LIKELY(upper_degrees[idx] != 0)) {
                 record_u16(&upper_degrees[idx]); 
                 upper_degrees[idx] = 0;
            }
            if (LIKELY(dist_map[idx] != 255)) {
                 record_u8(&dist_map[idx]); 
                 dist_map[idx] = 255;
            }
        }
        if (LIKELY(update_size && d_src != 0)) {
            record_i32(&current_sizes[root]);
            current_sizes[root]--;
        }

         
        avx_zero(buf_temp.data());
        int w = src >> 6;
        buf_temp[w] |= (1ULL << (src & 63));
        
        for (int h = d_src; h < k_val; ++h) {
            uint64_t* mask_removed = buf_temp.data();
            
            if (UNLIKELY(avx_is_empty(mask_removed))) break;

             
            avx_zero(buf_frontier.data());
            
            const uint64_t* l_next = layers_base + (size_t)(h + 1) * stride;
            const uint64_t* adj_base = adj_pool.data();
            
            iterate_bits(mask_removed, [&](int u) {
                const uint64_t* adj_u = adj_base + (size_t)u * stride;
                
                 
                for (int i = 0; i < stride; ++i) {
                    uint64_t children = adj_u[i] & l_next[i];
                    while (children) {
                        int child = (i << 6) + CTZ(children);
                        int deg_idx = root * current_n + child;
                        
                        if (LIKELY(upper_degrees[deg_idx] > 0)) {
                            dec_upper_degree(deg_idx);
                            if (UNLIKELY(upper_degrees[deg_idx] == 0)) {
                                buf_frontier[i] |= (1ULL << (child & 63));
                            }
                        }
                        children = BLSR(children);
                    }
                }
            });

             
            if (!avx_is_empty(buf_frontier.data())) {
                uint64_t* l_next_mut = layers_base + (size_t)(h + 1) * stride;
                apply_mask_and_log(l_next_mut, buf_frontier.data());
                if (LIKELY(update_size)) {
                    int delta = avx_popcnt_and(buf_frontier.data(), active_mask.data());
                    if (LIKELY(delta)) {
                        record_i32(&current_sizes[root]);
                        current_sizes[root] -= delta;
                    }
                }
                
                iterate_bits(buf_frontier.data(), [&](int v) {
                    int idx = root * current_n + v;
                    if (LIKELY(dist_map[idx] != 255)) {
                        record_u8(&dist_map[idx]); 
                        dist_map[idx] = 255;
                    }
                });
            }

             
            uint64_t* mask_falling_further = buf_frontier.data();
            
            if (h > d_src) {
                const uint64_t* l_current = layers_base + (size_t)h * stride;
                uint64_t* l_next_mut = layers_base + (size_t)(h + 1) * stride;
                
                iterate_bits(mask_removed, [&](int u) {
                    const uint64_t* adj_u = adj_base + (size_t)u * stride;
                    int new_parents = avx_popcnt_and(adj_u, l_current);
                    
                    if (LIKELY(new_parents > 0)) {
                        int idx = root * current_n + u;
                        record_u8(&dist_map[idx]); 
                        dist_map[idx] = h + 1;
                        record_u16(&upper_degrees[idx]); 
                        upper_degrees[idx] = new_parents;
                        if (LIKELY(update_size)) {
                            record_i32(&current_sizes[root]);
                            current_sizes[root]++;
                        }
                        
                        int word = u >> 6;
                        uint64_t bit = 1ULL << (u & 63);
                        if (!(l_next_mut[word] & bit)) {
                             record_u64(&l_next_mut[word]); 
                             l_next_mut[word] |= bit;
                        }
                    } else {
                        int word = u >> 6;
                        mask_falling_further[word] |= (1ULL << (u & 63));
                    }
                });
            }

            std::memcpy(buf_temp.data(), buf_frontier.data(), stride * sizeof(uint64_t));
        }

        if (UNLIKELY(out_broken_edges != nullptr && d_src < k_val)) {
            iterate_bits(buf_temp.data(), [&](int v) {
                out_broken_edges->push_back({root, v});
            });
        }
    }
};

 
class KDNDSatur {
private:
    using AlignedVec = std::vector<uint64_t, AlignedAllocator<uint64_t>>;

    const KDN* kdn_ptr = nullptr;

     
    AlignedVec color_pool;
    AlignedVec neighbor_colors_pool;
    
    std::vector<int> colors;
    std::vector<int> saturation;
    std::vector<int> degrees;
    std::vector<uint8_t> is_colored;

     
    std::vector<int> bucket_head;
    std::vector<int> prev_node;
    std::vector<int> next_node;
    int max_sat_ptr;

    int n_cap = 0;
    int stride = 0;
    int stride_256 = 0;

    void ensure_capacity(int n, int s) {
        if (n <= n_cap && s == stride) return;
        n_cap = n; 
        stride = s; 
        stride_256 = s / 4;
        
        size_t mat_sz = (size_t)n * stride;
        color_pool.resize(mat_sz);
        neighbor_colors_pool.resize(mat_sz);
        colors.resize(n);
        saturation.resize(n);
        degrees.resize(n);
        is_colored.resize(n);
        bucket_head.resize(n);
        prev_node.resize(n);
        next_node.resize(n);
    }

    FORCE_INLINE void bucket_remove(int u, int s) {
        int p = prev_node[u], n = next_node[u];
        if (LIKELY(p != -1)) next_node[p] = n; 
        else bucket_head[s] = n;
        if (LIKELY(n != -1)) prev_node[n] = p;
    }

    FORCE_INLINE void bucket_insert(int u, int s) {
        int head = bucket_head[s]; 
        bucket_head[s] = u;
        prev_node[u] = -1; 
        next_node[u] = head;
        if (LIKELY(head != -1)) prev_node[head] = u;
        if (UNLIKELY(s > max_sat_ptr)) max_sat_ptr = s;
    }

     
    __attribute__((hot, pure))
    FORCE_INLINE bool has_conflict_fused(int u, const uint64_t* __restrict__ c_mask_row) const {
        const int k = kdn_ptr->k_val;
        const uint64_t* l_base = kdn_ptr->layers_pool.data() + (size_t)u * (k + 1) * stride;

         
        PREFETCH_READ(l_base + stride);
        
        for (int d = 1; d <= k; ++d) {
            const uint64_t* layer = l_base + (size_t)d * stride;
            
             
            if (LIKELY(d < k)) {
                PREFETCH_READ(layer + stride);
            }
            
            const __m256i* v_layer = reinterpret_cast<const __m256i*>(layer);
            const __m256i* v_color = reinterpret_cast<const __m256i*>(c_mask_row);
            
             
            int i = 0;
            for (; i + 3 < stride_256; i += 4) {
                __m256i r0 = _mm256_and_si256(_mm256_load_si256(v_layer + i), _mm256_load_si256(v_color + i));
                __m256i r1 = _mm256_and_si256(_mm256_load_si256(v_layer + i + 1), _mm256_load_si256(v_color + i + 1));
                __m256i r2 = _mm256_and_si256(_mm256_load_si256(v_layer + i + 2), _mm256_load_si256(v_color + i + 2));
                __m256i r3 = _mm256_and_si256(_mm256_load_si256(v_layer + i + 3), _mm256_load_si256(v_color + i + 3));
                
                __m256i combined = _mm256_or_si256(_mm256_or_si256(r0, r1), _mm256_or_si256(r2, r3));
                if (UNLIKELY(!_mm256_testz_si256(combined, combined))) return true;
            }
            
             
            for (; i < stride_256; ++i) {
                if (UNLIKELY(!_mm256_testz_si256(_mm256_load_si256(v_layer + i), _mm256_load_si256(v_color + i)))) {
                    return true;
                }
            }
        }
        return false;
    }

public:
    KDNDSatur() = default;

    __attribute__((hot, optimize("O3")))
    const std::vector<int>& solve(const KDN& kdn, int& out_max_c, int limit = std::numeric_limits<int>::max()) {
        kdn_ptr = &kdn;
        int n = kdn.current_n;
        ensure_capacity(n, kdn.stride);

         
        size_t mat_bytes = (size_t)n * stride * 8;
        std::memset(color_pool.data(), 0, mat_bytes);
        std::memset(neighbor_colors_pool.data(), 0, mat_bytes);
        std::fill(colors.begin(), colors.begin() + n, -1);
        std::memset(saturation.data(), 0, n * sizeof(int));
        std::memset(is_colored.data(), 0, n * sizeof(uint8_t));
        std::fill(bucket_head.begin(), bucket_head.begin() + n, -1);
        max_sat_ptr = 0;

         
        int active_cnt = 0;
        for (int i = 0; i < n; ++i) {
            if (UNLIKELY(!kdn.is_active(i))) { 
                degrees[i] = -1; 
                continue; 
            }
            degrees[i] = kdn.get_current_size(i) - 1;
            bucket_insert(i, 0);
            active_cnt++;
        }

        if (UNLIKELY(active_cnt == 0)) { 
            out_max_c = 0; 
            return colors; 
        }

        int colored_cnt = 0;
        int used_colors = 0;
        const int k_val = kdn.k_val;

         
        while (colored_cnt < active_cnt) {
             
            while (max_sat_ptr >= 0 && bucket_head[max_sat_ptr] == -1) max_sat_ptr--;
            
            int best_node = -1;
            int max_deg = -1;
            int curr = bucket_head[max_sat_ptr];
            
             
            while (curr != -1) {
                if (degrees[curr] > max_deg) { 
                    max_deg = degrees[curr]; 
                    best_node = curr; 
                }
                curr = next_node[curr];
            }
            bucket_remove(best_node, max_sat_ptr);

             
            int c = 0;
            for (; c < used_colors; ++c) {
                if (!has_conflict_fused(best_node, color_pool.data() + (size_t)c * stride)) break;
            }
            if (c == used_colors) {
                used_colors++;
                 
                if (UNLIKELY(used_colors > limit)) {
                    out_max_c = active_cnt;   
                    return colors;
                }
            }

             
            colors[best_node] = c;
            is_colored[best_node] = 1;
            color_pool[(size_t)c * stride + (best_node >> 6)] |= (1ULL << (best_node & 63));
            colored_cnt++;

             
            const uint64_t* l_base = kdn.layers_pool.data() + (size_t)best_node * (k_val + 1) * stride;
            const uint64_t* active_ptr = kdn.active_mask.data();
            
            size_t c_word_idx = c >> 6;
            uint64_t c_bit_mask = (1ULL << (c & 63));

             
            for (int w = 0; w < stride; ++w) {
                 
                if (LIKELY(w + PREFETCH_DISTANCE < stride)) {
                    PREFETCH_READ(&active_ptr[w + PREFETCH_DISTANCE]);
                    for (int d = 1; d <= k_val; ++d) {
                        PREFETCH_READ(&l_base[(size_t)d * stride + w + PREFETCH_DISTANCE]);
                    }
                }
                
                 
                uint64_t merged = 0;
                
                 
                if (k_val >= 1) merged |= l_base[stride + w];
                if (k_val >= 2) merged |= l_base[2 * stride + w];
                if (k_val >= 3) merged |= l_base[3 * stride + w];
                if (k_val >= 4) merged |= l_base[4 * stride + w];
                
                 
                for (int d = 5; d <= k_val; ++d) {
                    merged |= l_base[(size_t)d * stride + w];
                }

                merged &= active_ptr[w];
                
                if (UNLIKELY(merged == 0)) continue;
                
                 
                do {
                    int bit = CTZ(merged);
                    int v = (w << 6) + bit;

                    if (LIKELY(!is_colored[v])) {
                        uint64_t* v_nb_row = neighbor_colors_pool.data() + (size_t)v * stride;
                        
                        if (LIKELY(!(v_nb_row[c_word_idx] & c_bit_mask))) {
                            v_nb_row[c_word_idx] |= c_bit_mask;
                            
                             
                            int s = saturation[v];
                            int p = prev_node[v];
                            int n = next_node[v];
                            
                             
                            if (LIKELY(p != -1)) next_node[p] = n; 
                            else bucket_head[s] = n;
                            if (LIKELY(n != -1)) prev_node[n] = p;
                            
                             
                            s++; 
                            saturation[v] = s;
                            int h = bucket_head[s]; 
                            bucket_head[s] = v;
                            prev_node[v] = -1; 
                            next_node[v] = h;
                            if (LIKELY(h != -1)) prev_node[h] = v;
                            if (UNLIKELY(s > max_sat_ptr)) max_sat_ptr = s;
                        }
                    }
                    merged = BLSR(merged);
                } while (merged);
            }
        }
        
        out_max_c = used_colors;
        return colors;
    }

     
    __attribute__((hot))
    int refine_upper_bound(int current_max_c, int limit) {
        if (UNLIKELY(current_max_c <= limit)) return current_max_c;

        int ub = current_max_c;
        const int k_val = kdn_ptr->k_val;
        const uint64_t* active_ptr = kdn_ptr->active_mask.data();

        int units_buffer[256]; 
        int units_color[256];
        int units_count = 0;

         
        for (int c = 0; c < current_max_c; ++c) {
            const uint64_t* c_row = color_pool.data() + (size_t)c * stride;
            
            int pop = 0;
            int last_node = -1;

            for (int w = 0; w < stride; ++w) {
                uint64_t word = c_row[w];
                if (UNLIKELY(word)) {
                    pop += POPCNT(word);
                    if (UNLIKELY(pop > 1)) break;
                    last_node = (w << 6) + CTZ(word);
                }
            }

            if (UNLIKELY(pop == 1)) {
                if (LIKELY(units_count < 256)) {
                    units_buffer[units_count] = last_node;
                    units_color[units_count] = c;
                    units_count++;
                }
            }
        }

        if (UNLIKELY(units_count == 0)) return ub;

         
        std::vector<uint8_t> class_consumed(current_max_c, 0);

        for (int i = 0; i < units_count; ++i) {
            int u = units_buffer[i];
            int c_u = units_color[i];

            const uint64_t* l_base = kdn_ptr->layers_pool.data() + (size_t)u * (k_val + 1) * stride;
            
            for (int c_target = 0; c_target < current_max_c; ++c_target) {
                if (UNLIKELY(c_target == c_u)) continue;
                if (UNLIKELY(class_consumed[c_target])) continue;

                const uint64_t* c_target_ptr = color_pool.data() + (size_t)c_target * stride;
                
                bool compatible = false;

                 
                for (int w = 0; w < stride; ++w) {
                    uint64_t u_neighbors = 0;
                    
                     
                    if (k_val >= 1) u_neighbors |= l_base[stride + w];
                    if (k_val >= 2) u_neighbors |= l_base[2 * stride + w];
                    if (k_val >= 3) u_neighbors |= l_base[3 * stride + w];
                    if (k_val >= 4) u_neighbors |= l_base[4 * stride + w];
                    
                    for (int d = 5; d <= k_val; ++d) {
                        u_neighbors |= l_base[(size_t)d * stride + w];
                    }
                    
                    u_neighbors &= active_ptr[w];

                    if (UNLIKELY(u_neighbors & c_target_ptr[w])) {
                        compatible = true;
                        break;
                    }
                }

                if (UNLIKELY(!compatible)) {
                    class_consumed[c_target] = 1;
                    ub--;
                    if (UNLIKELY(ub <= limit)) return ub;
                    break;
                }
            }
        }

        return ub;
    }
};

}  
