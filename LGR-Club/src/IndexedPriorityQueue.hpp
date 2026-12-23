#ifndef FAST_DUAL_PRIORITY_QUEUE_H

#define FAST_DUAL_PRIORITY_QUEUE_H


#include <vector>

#include <algorithm>

#include <cstdint>

#include <cstring>

#include <cassert>

#include <utility>  


#if defined(__GNUC__) || defined(__clang__)

    #define IPQ_LIKELY(x)   __builtin_expect(!!(x), 1)

    #define IPQ_UNLIKELY(x) __builtin_expect(!!(x), 0)

    #define FORCE_INLINE inline __attribute__((always_inline))

#elif defined(_MSC_VER)

    #define IPQ_LIKELY(x)   (x)

    #define IPQ_UNLIKELY(x) (x)

    #define FORCE_INLINE __forceinline

#else

    #define IPQ_LIKELY(x)   (x)

    #define IPQ_UNLIKELY(x) (x)

    #define FORCE_INLINE inline

#endif


namespace HEAP {


    template<typename T1, typename T2, bool IsMinHeap = true>

    class FastIndexedPQDual {

    private:

        std::vector<int> heap;

        std::vector<int> pos;  

         
        std::vector<T1> keys1;  

        std::vector<T2> keys2;  

       
        std::vector<uint32_t> version;

        uint32_t global_version;      

        int sz;


    public:

        FastIndexedPQDual() : global_version(1), sz(0) {}


        void init(int n) {

            if (n >= (int)pos.size()) {

                heap.resize(n);

                pos.resize(n);

                keys1.resize(n);

                keys2.resize(n);

                version.assign(n, 0);

                global_version = 1;

            } else {

                global_version++;

                if (IPQ_UNLIKELY(global_version == 0)) {

                    std::fill(version.begin(), version.end(), 0);

                    global_version = 1;

                }

            }

            sz = 0;

        }


        FORCE_INLINE bool empty() const { return sz == 0; }

        FORCE_INLINE int size() const { return sz; }

       
        FORCE_INLINE bool contains(int id) const {

            return version[id] == global_version;

        }


        FORCE_INLINE int top() const {

            return heap[0];

        }


        FORCE_INLINE std::pair<T1, T2> top_value() const {

            int id = heap[0];

            return {keys1[id], keys2[id]};

        }

       
        FORCE_INLINE std::pair<T1, T2> get_priority(int id) const {

            return {keys1[id], keys2[id]};

        }


        void push_or_update(int id, T1 v1, T2 v2) {

            if (!contains(id)) {

                 
                int i = sz++;

                pos[id] = i;

                version[id] = global_version;

                heap[i] = id;

                keys1[id] = v1;

                keys2[id] = v2;

                sift_up(i);

            } else {

                 
                T1 old_v1 = keys1[id];

                T2 old_v2 = keys2[id];

               
                keys1[id] = v1;

                keys2[id] = v2;

                int i = pos[id];

               
                bool is_better = is_higher_priority(v1, v2, old_v1, old_v2);

               
                if (is_better) sift_up(i);

                else sift_down(i);

            }

        }


        int pop() {

            int res = heap[0];

            version[res] = 0;

           
            int last = heap[--sz];

            if (sz > 0) {

                heap[0] = last;

                pos[last] = 0;

                sift_down(0);

            }

            return res;

        }


        void remove(int id) {

            if (IPQ_UNLIKELY(!contains(id))) return;


            int i = pos[id];

            version[id] = 0;


            int last = heap[--sz];

            if (i != sz) {

                heap[i] = last;

                pos[last] = i;

                sift_up(i);

                sift_down(i);

            }

        }


    private:

         
        FORCE_INLINE bool is_higher_priority(T1 a1, T2 a2, T1 b1, T2 b2) const {

            if constexpr (IsMinHeap) {

                return (a1 < b1) || (a1 == b1 && a2 < b2);

            } else {

                return (a1 > b1) || (a1 == b1 && a2 > b2);

            }

        }

        void sift_up(int i) {

            int* __restrict__ h = heap.data();

            int* __restrict__ p = pos.data();

            const T1* __restrict__ k1 = keys1.data();

            const T2* __restrict__ k2 = keys2.data();


            int curr = i;

            int node = h[curr];

            T1 v1 = k1[node];

            T2 v2 = k2[node];


            while (curr > 0) {

                int parent_idx = (curr - 1) >> 1;

                int parent_node = h[parent_idx];

               
                if (is_higher_priority(v1, v2, k1[parent_node], k2[parent_node])) {

                    h[curr] = parent_node;

                    p[parent_node] = curr;

                    curr = parent_idx;

                } else {

                    break;

                }

            }

            h[curr] = node;

            p[node] = curr;

        }


        void sift_down(int i) {

            int* __restrict__ h = heap.data();

            int* __restrict__ p = pos.data();

            const T1* __restrict__ k1 = keys1.data();

            const T2* __restrict__ k2 = keys2.data();


            int curr = i;

            int node = h[curr];

            T1 v1 = k1[node];

            T2 v2 = k2[node];

            int half = sz >> 1;


            while (curr < half) {

                int child_idx = (curr << 1) + 1;

                int child_node = h[child_idx];

                int right_idx = child_idx + 1;


                if (right_idx < sz) {

                    int right_node = h[right_idx];

                    if (is_higher_priority(k1[right_node], k2[right_node], k1[child_node], k2[child_node])) {

                        child_idx = right_idx;

                        child_node = right_node;

                    }

                }


                if (is_higher_priority(k1[child_node], k2[child_node], v1, v2)) {

                    h[curr] = child_node;

                    p[child_node] = curr;

                    curr = child_idx;

                } else {

                    break;

                }

            }

            h[curr] = node;

            p[node] = curr;

        }

    };

     
    template<typename KeyType, bool IsMinHeap = true>
    class FastIndexedPQ {
    private:
        std::vector<int> heap;
        std::vector<int> pos;  
        std::vector<KeyType> keys;  
       
        std::vector<uint32_t> version;
        uint32_t global_version;      
        int sz;

    public:
        FastIndexedPQ() : global_version(1), sz(0) {}

        void init(int n) {
            if (n >= (int)pos.size()) {
                heap.resize(n);
                pos.resize(n);
                keys.resize(n);
                version.assign(n, 0);
                global_version = 1;
            } else {
                global_version++;
                if (IPQ_UNLIKELY(global_version == 0)) {
                    std::fill(version.begin(), version.end(), 0);
                    global_version = 1;
                }
            }
            sz = 0;
        }

        FORCE_INLINE bool empty() const { return sz == 0; }
        FORCE_INLINE int size() const { return sz; }
       
        FORCE_INLINE bool contains(int id) const {
            return version[id] == global_version;
        }

        FORCE_INLINE int top() const {
            return heap[0];
        }

        FORCE_INLINE const KeyType& top_value() const {
            int id = heap[0];
            return keys[id];
        }
       
        FORCE_INLINE const KeyType& get_priority(int id) const {
            return keys[id];
        }

        void push_or_update(int id, const KeyType& v) {
            if (!contains(id)) {
                 
                int i = sz++;
                pos[id] = i;
                version[id] = global_version;
                heap[i] = id;
                keys[id] = v;
                sift_up(i);
            } else {
                 
                KeyType old_v = keys[id];
                keys[id] = v;
                int i = pos[id];
               
                bool is_better = is_higher_priority(v, old_v);
               
                if (is_better) sift_up(i);
                else sift_down(i);
            }
        }

        int pop() {
            int res = heap[0];
            version[res] = 0;
           
            int last = heap[--sz];
            if (sz > 0) {
                heap[0] = last;
                pos[last] = 0;
                sift_down(0);
            }
            return res;
        }

        void remove(int id) {
            if (IPQ_UNLIKELY(!contains(id))) return;

            int i = pos[id];
            version[id] = 0;

            int last = heap[--sz];
            if (i != sz) {
                heap[i] = last;
                pos[last] = i;
                sift_up(i);
                sift_down(i);
            }
        }

    private:
        FORCE_INLINE bool is_higher_priority(const KeyType& a, const KeyType& b) const {
            if constexpr (IsMinHeap) {
                return a < b;
            } else {
                return a > b;
            }
        }

        void sift_up(int i) {
            int* __restrict__ h = heap.data();
            int* __restrict__ p = pos.data();
            KeyType* __restrict__ k = keys.data();

            int curr = i;
            int node = h[curr];
             
             
            while (curr > 0) {
                int parent_idx = (curr - 1) >> 1;
                int parent_node = h[parent_idx];
               
                if (is_higher_priority(k[node], k[parent_node])) {
                    h[curr] = parent_node;
                    p[parent_node] = curr;
                    curr = parent_idx;
                } else {
                    break;
                }
            }
            h[curr] = node;
            p[node] = curr;
        }

        void sift_down(int i) {
            int* __restrict__ h = heap.data();
            int* __restrict__ p = pos.data();
            KeyType* __restrict__ k = keys.data();

            int curr = i;
            int node = h[curr];
            int half = sz >> 1;

            while (curr < half) {
                int child_idx = (curr << 1) + 1;
                int child_node = h[child_idx];
                int right_idx = child_idx + 1;

                if (right_idx < sz) {
                    int right_node = h[right_idx];
                    if (is_higher_priority(k[right_node], k[child_node])) {
                        child_idx = right_idx;
                        child_node = right_node;
                    }
                }

                if (is_higher_priority(k[child_node], k[node])) {
                    h[curr] = child_node;
                    p[child_node] = curr;
                    curr = child_idx;
                } else {
                    break;
                }
            }
            h[curr] = node;
            p[node] = curr;
        }
    };


}  


#endif  