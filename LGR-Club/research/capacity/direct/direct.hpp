#pragma once
#include <algorithm>
#include <bitset>
#include <vector>
#include <stdexcept>
namespace direct {
constexpr int N=256;
using Bits=std::bitset<N>;
using Rows=std::vector<Bits>;
#define BIT_EACH(i, mask) for(int i=int((mask)._Find_first());i<N;i=int((mask)._Find_next(i)))
inline int size(Bits x){return int(x.count());}
inline Bits single(int u){return Bits().set(u);}
inline Bits expand(const Rows &adj,Bits x,Bits allowed,int k){
    Bits frontier=x&allowed, seen=frontier;
    for(int h=0;h<k && frontier.any();++h){
        Bits next;
        BIT_EACH(v,frontier) next|=adj[v];
        frontier=(next&allowed)&~seen;
        seen|=frontier;
    }
    return seen;
}
struct Block { Bits T; int cap;
    int saving() const {return size(T)-cap;}
};
struct Root {
    const Rows &adj;
    int f,k;
    Bits A,U;
    Rows B;
    Root(const Rows &g,int r,int radius):adj(g),f(r),k(radius),B(g.size()){
        A=expand(adj,single(f),Bits().set(),k);
        U=A;U.reset(f);
        BIT_EACH(x,A) B[x]=expand(adj,single(x),A,k);
    }
    // Terminals reached on a path where every vertex misses < d terminals.
    Bits bad(Bits T,int d) const {
        Bits allowed;
        BIT_EACH(x,A) if(size(T&~B[x])<d) allowed.set(x);
        return expand(adj,single(f),allowed,k)&T;
    }
    // Largest certified subset for a prescribed saving.
    Bits largest(Bits P,int d) const {
        while(P.any()){
            Bits drop=bad(P,d);
            if(drop.none()) break;
            P &= ~drop; // Never delete a vertex from A.
        }
        return P;
    }
    // All attainable positive savings, with their largest terminal sets.
    std::vector<Block> chain(Bits P) const {
        std::vector<Block> ret;
        for(int d=1;size(P)>d;d++){
            P=largest(P,d);
            if(P.none()) break;
            ret.push_back({P,size(P)-d});
        }
        return ret;
    }
    // If x were chosen together with at least b terminals of T, all these
    // terminals and all intermediate vertices would survive each iteration.
    // Vertices outside T, including those in other blocks, are allowed.
    bool liftable(Bits T,int b,int x) const {
        return !domain(B[x],T,b,x).any();
    }
    Bits domain(Bits D,Bits T,int b,int x) const {
        D&=B[x];
        while(true){
            if(size(D&T)<b || !D[f] || !D[x]) return {};
            Bits prev=D;
            D &= expand(adj,single(f),D,k);
            D &= expand(adj,single(x),D,k);
            if(size(D&T)<b || !D[f]) return {};
            BIT_EACH(y,D) {
                // If an early witness set already contains b terminals we
                // need not complete the BFS.
                if(size(B[y]&D&T)<b || !enough(y,D,T,b)) D.reset(y);
            }
            if(prev==D) return D;
        }
    }
    bool enough(int y,Bits D,Bits T,int b) const {
        Bits front=single(y),seen=front;
        for(int h=0;h<k && front.any();++h){
            Bits next;
            BIT_EACH(v,front){
                next|=adj[v];
                if(size((next|seen)&D&T)>=b) return true;
            }
            front=next&D&~seen;
            seen|=front;
        }
        return size(seen&T)>=b;
    }
    // Reverse construction: discharge the case x is present, then delete
    // x from the domain for all remaining cases. External relays are retained
    // until their own inclusion is disproved.
    bool certifies(Bits T,int b) const {
        Bits D=domain(A,T,b+1,f);
        while(D.any()){
            Bits prev=D;
            BIT_EACH(x,D) if(x!=f){
                if(domain(D,T,b+1,x).none()) {
                    D.reset(x);
                    if(size(D&T)<=b) return true;
                }
            }
            if(prev==D) return false;
            D=domain(D,T,b+1,f);
        }
        return true;
    }
    int reverse(Bits T) const {
        int lo=T.any()?1:0, hi=size(T);
        while(lo<hi){
            int mid=(lo+hi)/2;
            if(certifies(T,mid)) hi=mid;
            else lo=mid+1;
        }
        return lo;
    }
    // Requested capacity, with an optional initial certified block.
    Block grow(Bits pool,int b,Bits seed={},bool maximal=false) const {
        if(b<1 || (seed&~pool).any() || (pool&~U).any() ||
           (size(seed)>b && capacity(seed)>b)) throw std::invalid_argument("bad seed");
        std::vector<int> order;
        Bits left=pool&~seed;
        BIT_EACH(v,left) order.push_back(v);
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){
            return size(B[i]&pool)<size(B[j]&pool);
        });
        for(int v:order) {
            if(size(seed)<b || liftable(seed,b,v) ||
               (maximal && certifies(seed|single(v),b))) seed.set(v);
        }
        return {seed,std::min(b,size(seed))};
    }
    // Smallest capacity supported by this certificate for a supplied set.
    int capacity(Bits T) const {
        if(!T.any()) return 0;
        int lo=1,hi=size(T);
        while(lo<hi){
            int mid=(lo+hi)/2;
            if(bad(T,size(T)-mid).none()) hi=mid;
            else lo=mid+1;
        }
        return lo;
    }
};
}
#undef BIT_EACH
