#pragma once
#include <algorithm>
#include <bitset>
#include <vector>
#include <type_traits>

// A color is a resource of capacity one. Fixed vertices have their own colors.
namespace loss {
template <int N, bool Project=false> struct Test {
    using Bits = std::bitset<N>;
    Bits edge[N], fixed, must;
    bool subdivide=false;
    long long calls=0, rounds=0;
    int col[N], n, k, target;
    Bits a[N], b[N];
    // Within a layer the blocks are disjoint; different layers may overlap.
    struct Block { Bits colors; int capacity; };
    using Layers = std::vector<std::vector<Block>>;
    struct NoLayers {};
    std::conditional_t<Project,Layers,NoLayers> layers;
    bool too_small(Bits colors) const {
        const int size=int(colors.count());
        if(size<target) return true;
        if constexpr(Project) {
            for(const auto &layer:layers) {
                int upper=size;
                for(const auto &block:layer) {
                    upper-=std::max(0,int((colors & block.colors).count())-block.capacity);
                    if(upper<target) return true;
                }
            }
        }
        return false;
    }
    Bits indices() const { return Bits().set() >> (N-n); }

    // Compute the colors present in each closed k-ball in the current domain.
    Bits* reach(Bits d) {
        Bits *p=a,*r=b;
        for(int i=0;i<n;++i) if(d[i]) p[i]=Bits().set(col[i]);
        for(int h=0;h<k;++h) {
            for(int i=0;i<n;++i) if(d[i]) {
                Bits mask=edge[i]&d, x=p[i];
                for(int u=mask._Find_first();u<N;u=mask._Find_next(u)) x|=p[u];
                r[i]=x;
            }
            std::swap(p,r);
        }
        return p;
    }
    // Missing colors are counted once per domain, never summed across vertices.
    bool fails(Bits d, Bits required, int depth) {
        ++calls;
        Bits *p;
        for(;;) {
            if(int(d.count())<target || (fixed&~d).any()) return true;
            ++rounds;
            p=reach(d);
            Bits shared;
            shared.set();
            for(int i=0;i<n;++i) if(fixed[i]) shared &= p[i];
            if(too_small(shared)) return true;
            Bits keep=d;
            for(int i=0;i<n;++i) if(d[i]) {
                if(too_small(shared&p[i]) || (required&~p[i]).any()) keep.reset(i);
            }
            if(keep==d) break;
            d=keep;
        }
        if(!depth) return false;
        // Split on the least widely reachable optional color. Both branches
        // must fail. Removing a color also removes its vertices as relays.
        int count[N]={};
        Bits present;
        for(int i=0;i<n;++i) if(d[i]) {
            present.set(col[i]);
            Bits miss=~p[i];
            for(int j=miss._Find_first();j<N;j=miss._Find_next(j)) ++count[j];
        }
        int c=-1;
        for(int j=0;j<n;++j)
            if(present[j] && !required[j] && count[j] && (c<0 || count[j]>count[c])) c=j;
        if(c<0) {
            if(!subdivide) return false;
            // All surviving vertices see every remaining color. Split a color
            // domain, without assuming it must be used. At most one of its
            // two halves can contribute to a feasible solution.
            int freq[N]={}, pick=-1;
            for(int i=0;i<n;++i) if(d[i]) ++freq[col[i]];
            for(int j=0;j<n;++j)
                if(freq[j]>1 && (pick<0 || freq[j]<freq[pick])) pick=j;
            if(pick<0) return false;
            Bits left=d,right=d;
            int half=freq[pick]/2;
            for(int i=0;i<n;++i) if(d[i] && col[i]==pick)
                (half-- > 0 ? left : right).reset(i);
            return fails(left,required,depth-1) && fails(right,required,depth-1);
        }
        Bits with=d, without=d;
        for(int i=0;i<n;++i) if(d[i]) {
            if(!p[i][c]) with.reset(i);
            if(col[i]==c) without.reset(i);
        }
        return fails(with,required|Bits().set(c),depth-1) && fails(without,required,depth-1);
    }
    bool reject(int total,int depth) {
        target=total;
        return fails(indices(),must,depth);
    }
};
}
