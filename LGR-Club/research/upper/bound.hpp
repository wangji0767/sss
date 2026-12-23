#pragma once
#include <algorithm>
#include <bitset>
#include <cstdint>
#include <vector>

namespace upper {
struct Stats {
    long long calls = 0, cases = 0, full = 0, cuts = 0, deep = 0;
};

// Each label has capacity one. Distinct vertex labels give the color-free bound.
// Vertices keep their root-local indices. No mutable solver state is needed.
template<int N>
struct Bound {
    using Bits = std::bitset<N>;
    int k, n, q;
    Bits fixed, candidates;
    Bits adj[N], ball[N];
    int label[N];
    Bits left[N], right[N];

    Bits labels(Bits vertices) const {
        Bits out;
        for (int v=vertices._Find_first(); v<n; v=vertices._Find_next(v))
            out.set(label[v]);
        return out;
    }

    // All closed-ball label sets in the single induced graph G[D].
    Bits *propagate(Bits D) {
        Bits *p=left, *next=right;
        for (int y=D._Find_first(); y<n; y=D._Find_next(y)) {
            p[y].reset();
            p[y].set(label[y]);
        }
        for (int i=0; i<k; ++i) {
            for (int y=D._Find_first(); y<n; y=D._Find_next(y)) {
                Bits r=p[y], ng=adj[y]&D;
                for (int z=ng._Find_first(); z<n; z=ng._Find_next(z)) r |= p[z];
                next[y]=r;
            }
            std::swap(p,next);
        }
        return p;
    }

    // The maximum h such that >= h labels each have capacity at least h.
    int score(Bits D, int v, int ceiling) {
        Bits must=fixed;
        must.set(v);
        Bits required=labels(must);
        Bits *reach=propagate(D);
        Bits common=reach[v];
        for (int f=fixed._Find_first(); f<n; f=fixed._Find_next(f)) {
            // v is the sole representative of its label in D.
            if (!reach[f][label[v]]) return 0;
            common &= reach[f];
        }
        if ((required & ~common).any()) return 0;
        int cap[N]={}, hist[N+1]={};
        for (int y=D._Find_first(); y<n; y=D._Find_next(y)) {
            if (!common[label[y]] || (required & ~reach[y]).any()) continue;
            int a=(reach[y]&common).count();
            cap[label[y]]=std::max(cap[label[y]],a);
        }
        for (int c=common._Find_first(); c<N; c=common._Find_next(c)) ++hist[cap[c]];
        int total=0;
        for (int h=ceiling; h>0; --h) {
            total+=hist[h];
            if (total>=h) return h;
        }
        return 0;
    }

    // Numeric bound on the full club, including fixed vertices. The disjoint
    // cases cover every completion, with F alone covered by the initial value.
    // If cutoff is finite we may stop with a certified, looser bound.
    int compute(int cutoff, Stats &stats, bool cheap_only=false) {
        ++stats.calls;
        stats.deep += fixed.count()>1;
        int order[N], count=0;
        for (int v=candidates._Find_first(); v<n; v=candidates._Find_next(v))
            order[count++]=v;
        std::sort(order,order+count,[&](int x,int y) {
            return ball[x].count()<ball[y].count() ||
                  (ball[x].count()==ball[y].count() && x<y);
        });
        int result=fixed.count();
        Bits suffix=candidates;
        for (int i=0; i<count; ++i) {
            int v=order[i];
            if (int(suffix.count()+fixed.count())<=result) break;
            Bits D=fixed | (suffix & ball[v]);
            suffix.reset(v);
            ++stats.cases;
            if (int(D.count())<=result) continue;
            int ceiling = int(labels(D).count());
            if (ceiling<=result) continue;
            if (!cheap_only && (cutoff<0 || ceiling>cutoff)) {
                ++stats.full;
                ceiling=score(D,v,ceiling);
            }
            result=std::max(result,ceiling);
            if (result>cutoff && cutoff>=0) return q;
        }
        return result;
    }
};
} // namespace upper
