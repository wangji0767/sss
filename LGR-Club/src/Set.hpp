#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>  
#include <cstring>    

 
#if defined(_MSC_VER)
    #define FORCE_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE inline __attribute__((always_inline))
#else
    #define FORCE_INLINE inline
#endif

class Set {
private:
    int n;           
    int count;       

     
    std::vector<int> list;  
    std::vector<int> pos;   

     
    struct HistoryEntry {
        int v;           
        int index;       
        int moved_val;   
        bool is_add;     
    };
    std::vector<HistoryEntry> history;

public:
     
     
    explicit Set(int capacity) 
        : n(capacity), count(0), list(capacity), pos(capacity, -1) {
        history.reserve(capacity * 2); 
    }

     
    void init(int capacity) {
         
        if (capacity > (int)pos.size()) {
            int old_size = (int)pos.size();
            
            list.resize(capacity);
            pos.resize(capacity, -1);  
            
             
            if (old_size > 0) {
                std::fill(pos.begin(), pos.begin() + old_size, -1);
            }
            history.reserve(capacity * 2);
        } else {
             
             
            std::fill(pos.begin(), pos.begin() + capacity, -1);
        }

        n = capacity;
        count = 0;
        history.clear();
    }

    FORCE_INLINE int size() const { return count; }
    FORCE_INLINE bool empty() const { return count == 0; }
    FORCE_INLINE int capacity() const { return n; }

     
    FORCE_INLINE bool contains(int v) const {
         
        assert(v >= 0 && v < n && "Index out of bounds! Must be 0 <= v < n");
        return pos[v] != -1;
    }

     
    FORCE_INLINE int operator[](int i) const {
        assert(i >= 0 && i < count);
        return list[i];
    }

     
    void add(int v) {
         
        if (contains(v)) return; 

         
        history.push_back({v, count, -1, true});

        list[count] = v;
        pos[v] = count;
        count++;
    }

     
    void remove(int v) {
        if (!contains(v)) return;

        int idx = pos[v];
        int last_idx = count - 1;
        int last_val = list[last_idx];

        if (idx == last_idx) {
             
            history.push_back({v, idx, -1, false});
        } else {
             
            history.push_back({v, idx, last_val, false});
            
            list[idx] = last_val;
            pos[last_val] = idx;
        }
        
        pos[v] = -1;
        count--;
    }

     
    int checkpoint() const {
        return (int)history.size();
    }

    void rewind(int state) {
        while ((int)history.size() > state) {
            const auto& log = history.back();

            if (log.is_add) {
                 
                pos[log.v] = -1;
                count--;
            } else {
                 
                int v = log.v;
                int idx = log.index;
                int moved = log.moved_val;

                if (moved != -1) {
                     
                    list[count] = moved;
                    pos[moved] = count;

                     
                    list[idx] = v;
                    pos[v] = idx;
                } else {
                     
                    list[idx] = v;
                    pos[v] = idx;
                }
                count++;
            }
            history.pop_back();
        }
    }
    
     
    void print() const {
        std::cout << "Set (Size=" << count << "): { ";
        for (int i = 0; i < count; ++i) std::cout << list[i] << " ";
        std::cout << "}" << std::endl;
    }
};