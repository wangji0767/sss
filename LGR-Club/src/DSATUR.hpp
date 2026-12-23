#ifndef PURE_GK_DSATUR_H
#define PURE_GK_DSATUR_H

#include <vector>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <limits>
#include <immintrin.h>  
#include <cstdlib>     
#include <stdexcept>
#include <cmath>       
#include <type_traits>
#include <utility>      

 
#ifndef FORCE_INLINE
    #if defined(__GNUC__) || defined(__clang__)
        #define FORCE_INLINE __attribute__((always_inline)) inline
    #else
        #define FORCE_INLINE inline
    #endif
#endif

#ifndef LIKELY
    #if defined(__GNUC__) || defined(__clang__)
        #define LIKELY(x)   __builtin_expect(!!(x), 1)
        #define UNLIKELY(x) __builtin_expect(!!(x), 0)
    #else
        #define LIKELY(x)   (x)
        #define UNLIKELY(x) (x)
    #endif
#endif

 
extern void check_time(); 

namespace DSATUR {

 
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

class Solver {
private:
    using AlignedVec = std::vector<uint64_t, AlignedAllocator<uint64_t>>;

     
    AlignedVec adj_pool;              
    AlignedVec temp_pool;             
    AlignedVec neighbor_colors_pool;  

    std::vector<int> colors;         
    std::vector<int> saturation;     
    std::vector<int> degrees;         
    std::vector<uint8_t> is_colored; 

     
    std::vector<int> bucket_head;
    std::vector<int> prev_node;
    std::vector<int> next_node;
    int max_sat_ptr;

     
    std::vector<int> csr_row_ptr;
    std::vector<int> csr_col_idx;

     
    int N_cap = 0;
    int stride = 0;      
    int color_stride = 0;
    int stride_256 = 0;  
    int current_n = 0;   

    void ensure_capacity(int n, long long estimated_edges) {
        if (csr_row_ptr.size() < (size_t)(n + 1)) csr_row_ptr.resize(n + 1);
        long long vec_edges = std::max((long long)n * 2, estimated_edges * 2);
        if (csr_col_idx.size() < (size_t)vec_edges) csr_col_idx.resize(vec_edges);

        if (n <= N_cap) return;
        
         
        int new_cap = std::max(n, (int)(N_cap * 1.5));
        
         
        int raw_stride = (new_cap + 63) / 64;
        if (raw_stride % 4 != 0) raw_stride += (4 - (raw_stride % 4));
        
        stride = raw_stride;
        stride_256 = stride / 4;
        

        colors.resize(new_cap);
        saturation.resize(new_cap);
        degrees.resize(new_cap);
        is_colored.resize(new_cap);

        bucket_head.resize(new_cap);
        prev_node.resize(new_cap);
        next_node.resize(new_cap);

        N_cap = new_cap;
    }

     
    FORCE_INLINE void bucket_remove(int u, int s) {
        int p = prev_node[u];
        int n = next_node[u];
        if (p != -1) next_node[p] = n;
        else bucket_head[s] = n;
        if (n != -1) prev_node[n] = p;
    }

    FORCE_INLINE void bucket_insert(int u, int s) {
        int head = bucket_head[s];
        bucket_head[s] = u;
        prev_node[u] = -1;
        next_node[u] = head;
        if (head != -1) prev_node[head] = u;
        if (s > max_sat_ptr) max_sat_ptr = s;
    }

    FORCE_INLINE void bucket_update_sat(int u, int old_s) {
        bucket_remove(u, old_s);
        bucket_insert(u, old_s + 1);
    }

    FORCE_INLINE bool expand_row_avx(uint64_t* __restrict__ row_out,
                                     const uint64_t* __restrict__ row_in,
                                     const int* __restrict__ neighbors,
                                     int deg,
                                     const uint64_t* __restrict__ matrix_base) {
        bool changed = false;
        __m256i* v_out = reinterpret_cast<__m256i*>(row_out);
        const __m256i* v_in = reinterpret_cast<const __m256i*>(row_in);

         
        for (int k = 0; k < stride_256; ++k) {
            __m256i acc = _mm256_load_si256(v_in + k); 
            __m256i original = acc;

            for (int i = 0; i < deg; ++i) {
                int v = neighbors[i];
                
                 
                if (LIKELY(i + 1 < deg)) {
                     int next_v = neighbors[i + 1];
                      
                      
                     const uint64_t* addr = matrix_base + (size_t)next_v * stride + (k * 4);
                     _mm_prefetch((const char*)addr, _MM_HINT_T0);
                }
                
                const uint64_t* row_v = matrix_base + (size_t)v * stride;
                __m256i nb_chunk = _mm256_load_si256(reinterpret_cast<const __m256i*>(row_v) + k);
                acc = _mm256_or_si256(acc, nb_chunk);
            }
            _mm256_store_si256(v_out + k, acc);
            
             
            if (!changed) {
                __m256i diff = _mm256_xor_si256(original, acc);
                if (!_mm256_testz_si256(diff, diff)) changed = true;
            }
        }
        return changed;
    }

public:
    const std::vector<int>& solve(int n, 
                                  const std::vector<std::pair<int,int>>& edges, 
                                  int K,
                                  int& out_max_color,
                                  long long& out_edge_count,
                                  int limit = std::numeric_limits<int>::max()) { 
        
        ensure_capacity(n, edges.size());
        current_n = n;
        
         
        size_t mat_bytes = (size_t)n * (size_t)stride * sizeof(uint64_t);
        adj_pool.resize((size_t)n * stride);
        if (K > 1) temp_pool.resize((size_t)n * stride);
        std::memset(adj_pool.data(), 0, mat_bytes);
        color_stride = stride;
        neighbor_colors_pool.assign(size_t(n)*color_stride,0);
        
        std::fill(colors.begin(), colors.begin() + n, -1);
        std::fill(bucket_head.begin(), bucket_head.begin() + n, -1);
        std::memset(saturation.data(), 0, n * sizeof(int));
        std::memset(is_colored.data(), 0, n * sizeof(uint8_t));

         
        std::fill(degrees.begin(), degrees.begin() + n, 0);

        for (const auto& e : edges) {
            if (e.first < n && e.second < n && e.first != e.second) {
                degrees[e.first]++;
                degrees[e.second]++;
            }
        }

        csr_row_ptr[0] = 0;
        for (int i = 0; i < n; ++i) csr_row_ptr[i+1] = csr_row_ptr[i] + degrees[i];

         
        std::fill(saturation.begin(), saturation.begin() + n, 0);

        uint64_t* ptr_A = adj_pool.data();
        for (const auto& e : edges) {
            int u = e.first; int v = e.second;
            if (u >= n || v >= n || u == v) continue;
            
            csr_col_idx[csr_row_ptr[u] + saturation[u]++] = v;
            csr_col_idx[csr_row_ptr[v] + saturation[v]++] = u;

             
            ptr_A[(size_t)u * stride + (v >> 6)] |= (1ULL << (v & 63));
            ptr_A[(size_t)v * stride + (u >> 6)] |= (1ULL << (u & 63));
        }
         
        std::memset(saturation.data(), 0, n * sizeof(int));

         
        uint64_t* read_mat = adj_pool.data();
        uint64_t* write_mat = temp_pool.data();

        if (K > 1) {
            for (int k = 2; k <= K; ++k) {
                bool global_changed = false;
                for (int u = 0; u < n; ++u) {
                    bool changed = expand_row_avx(
                        write_mat + (size_t)u * stride, 
                        read_mat + (size_t)u * stride,  
                        csr_col_idx.data() + csr_row_ptr[u],
                        csr_row_ptr[u+1] - csr_row_ptr[u],
                        read_mat                        
                    );
                    if (changed) global_changed = true;
                }
                 
                std::swap(read_mat, write_mat);
                
                 
                if (!global_changed) break;
            }
        }

         
        if (read_mat != adj_pool.data()) {
            std::memcpy(adj_pool.data(), read_mat, mat_bytes);
        }

         
        out_edge_count = 0;
        long long total_e = 0;
        
         
        for (int u = 0; u < n; ++u) {
            uint64_t* row = adj_pool.data() + (size_t)u * stride;
            row[u >> 6] &= ~(1ULL << (u & 63));  
            
            int d = 0;
             
            for (int k = 0; k < stride; ++k) {
                if (row[k]) d += _mm_popcnt_u64(row[k]);
            }
            
            degrees[u] = d; 
            total_e += d;
        }
        out_edge_count = total_e / 2;

         
        double s = (1.0 + std::sqrt(1.0 + 8.0 * (double)out_edge_count)) * 0.5;
        if(s <= limit && limit != std::numeric_limits<int>::max()) {
              
             return colors;
        }

         
        return run_dsatur_core(n, out_max_color, limit);
    }

    // On a reduced search node every candidate is compatible with all
    // selected vertices. Its degree in the candidate graph is therefore
    // its closed ball size minus the selected count and itself.
    template<class Candidates, class Index>
    void solve_candidates(const Candidates& u, const Index& idx, int selected,
                          int& out_max, int limit) {
        const int n = u.size();
        if (!n) { out_max = -1; return; }
        ensure_capacity(n,0);
        std::fill_n(colors.begin(),n,-1);
        std::fill_n(saturation.begin(),n,0);
        std::fill_n(is_colored.begin(),n,0);
        std::fill_n(bucket_head.begin(),n,-1);

        long long sum = 0;
        for (int i=0; i<n; ++i) {
            degrees[i] = idx.get_current_size(u[i])-selected-1;
            sum += degrees[i];
        }
        if (limit >= 1 && sum <= 1LL*limit*(limit-1)) {
            out_max = limit-1;
            return;
        }
        // At most limit colors can be committed. Reserve one additional
        // bit for detecting the first color above a multiple-of-64 limit.
        color_stride = 1 + std::clamp(limit,0,n-1)/64;
        neighbor_colors_pool.assign(size_t(n)*color_stride,0);
        color(n,out_max,limit,[&](int a, int b) {
            return idx.compatible(u[a],u[b]);
        });
    }

private:
    const std::vector<int>& run_dsatur_core(int n, int& out_max_c, int limit) {
        return color(n,out_max_c,limit,nullptr);
    }

    template<class Adjacent>
    const std::vector<int>& color(int n, int& out_max_c, int limit, Adjacent adjacent) {
        uint64_t* __restrict__ nb_cols = neighbor_colors_pool.data();
        
        int* __restrict__ sat = saturation.data();
        const int* __restrict__ deg = degrees.data();  
        int* __restrict__ res_col = colors.data();
        uint8_t* __restrict__ colored_flags = is_colored.data();

         
        max_sat_ptr = 0;
        for (int i = 0; i < n; ++i) {
            bucket_insert(i, 0);
        }

        int colored_cnt = 0;
        int used_colors = 0;

        while (colored_cnt < n) {
            if ((colored_cnt & 255) == 0) check_time();
             
            while (max_sat_ptr >= 0 && bucket_head[max_sat_ptr] == -1) {
                max_sat_ptr--;
            }
            if (UNLIKELY(max_sat_ptr < 0)) break;

            int best_node = -1;
            int max_deg_in_bucket = -1;
            
            int curr = bucket_head[max_sat_ptr];
            while (curr != -1) {
                if (deg[curr] > max_deg_in_bucket) {
                    max_deg_in_bucket = deg[curr];
                    best_node = curr;
                }
                curr = next_node[curr];
            }

            bucket_remove(best_node, max_sat_ptr);
            
            // The saturation mask already records every forbidden color.
            const uint64_t* forbidden = nb_cols + size_t(best_node)*color_stride;
            int word = 0;
            while (forbidden[word] == UINT64_MAX) ++word;
            int c = 64*word + __builtin_ctzll(~forbidden[word]);

            if (c == used_colors) {
                used_colors++;
                if (used_colors > limit) {
                    out_max_c = n - 1;
                    return colors;
                }
            }

            res_col[best_node] = c;
            colored_flags[best_node] = 1;
            colored_cnt++;
            const uint64_t bit = uint64_t(1) << (c & 63);
            auto update = [&](int v) {
                uint64_t& flags = nb_cols[size_t(v)*color_stride + (c>>6)];
                if (!(flags & bit)) {
                    flags |= bit;
                    bucket_update_sat(v,sat[v]);
                    ++sat[v];
                }
            };
            if constexpr (std::is_same_v<Adjacent,std::nullptr_t>) {
                const uint64_t* row = adj_pool.data() + size_t(best_node)*stride;
                for (int k=0; k<stride; ++k) {
                    for (uint64_t w=row[k]; w; w &= w-1) {
                        int v = 64*k + __builtin_ctzll(w);
                        if (!colored_flags[v]) update(v);
                    }
                }
            } else {
                for (int v=0; v<n; ++v)
                    if (!colored_flags[v] && adjacent(best_node,v)) update(v);
            }
        }

        out_max_c = used_colors - 1;
        return colors;
    }
};

}  

#endif