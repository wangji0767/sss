#pragma once

#include <algorithm>
#include <utility>
#include <vector>

namespace pivot {

// Before committing to v, find disjoint conflicts inside its closed ball.
// The caller has already propagated distances to all mandatory vertices.
// Only parent distances are queried: any conflict survives domain restriction.
class Matching {
protected:
    std::vector<int> single;
    std::vector<std::pair<int,int>> pairs;
    int gap = 0; // |B(v)| - |pairs| - incumbent
    int augmentations = 0;

    void remove_single(int i) {
        single[i] = single.back();
        single.pop_back();
    }

    template<class Index>
    bool split_pairs(const Index& idx) {
        // Replace (a,b) with (a,x),(b,y) using distinct unmatched x,y.
        // Only visit the original pairs. Missing an improvement is safe.
        int original = pairs.size();
        for (int i = 0; i < original && int(single.size()) / 2 >= gap; ++i) {
            auto [a,b] = pairs[i];
            int p = -1, q = -1;
            for (int j = 0; j < int(single.size()); ++j) {
                if ((p < 0 || p == q) && !idx.compatible(a,single[j])) p = j;
                if ((q < 0 || p == q) && !idx.compatible(b,single[j])) q = j;
                if (p >= 0 && q >= 0 && p != q) break;
            }
            if (p < 0 || q < 0 || p == q) continue;
            ++augmentations;
            if (--gap == 0) return true;
            pairs[i] = {a,single[p]};
            pairs.emplace_back(b,single[q]);
            remove_single(std::max(p,q));
            remove_single(std::min(p,q));
        }
        return false;
    }

    template<class Index, class Set>
    bool match(const Index& idx, int v, const Set& fixed, const Set& candidates,
               int lower, bool augment) {
        single.clear();
        pairs.clear();
        augmentations = 0;
        const int size = idx.get_current_size(v);
        gap = size - lower;
        if (gap <= 0) return true;
        // Neither v nor any mandatory vertex can participate in a pair.
        if ((size - fixed.size() - 1) / 2 < gap) return false;
        for (int i = 0; i < candidates.size(); ++i) {
            int x = candidates[i];
            if (x != v && idx.compatible(v,x)) single.push_back(x);
        }
        for (int i = 0; i < int(single.size()); ) {
            int j = int(single.size()) - 1;
            while (j > i && idx.compatible(single[i],single[j])) --j;
            if (j == i) {
                ++i;
                continue;
            }
            if (--gap == 0) return true;
            pairs.emplace_back(single[i],single[j]);
            remove_single(j);
            remove_single(i);
        }
        return augment && split_pairs(idx);
    }

public:
    template<class Index, class Set>
    bool reject(const Index& idx, int v, const Set& fixed, const Set& candidates, int lower) {
        return match(idx,v,fixed,candidates,lower,true);
    }
};
} // namespace pivot
