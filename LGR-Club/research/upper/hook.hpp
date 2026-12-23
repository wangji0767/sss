#include "bound.hpp"
namespace upper {
long long nodes=0;
Stats stats;
const int mode=std::getenv("CLUB_UB") ? std::atoi(std::getenv("CLUB_UB")) : 0;
const int gap=mode==2 ? 1 : mode==3 ? 3 : 256;
void report(double search_time) {
    fprintf(stderr,"UB %lld %lld %lld %lld %lld %lld %.9f\n",
            nodes,stats.calls,stats.cases,stats.full,stats.cuts,stats.deep,search_time);
}

template<int N>
int evaluate(const Set &F,const Set &U,const BitKDN::KDN &dist,
             const vector<int> &colors,int q,int cutoff) {
    using Bits=typename Bound<N>::Bits;
    Bound<N> b;
    b.n=dist.get_n();
    b.k=dist.get_k();
    b.q=F.size()+q;
    for (int i=0;i<F.size();++i) {
        b.fixed.set(F[i]);
        b.label[F[i]]=q+i;
    }
    for (int i=0;i<U.size();++i) {
        b.candidates.set(U[i]);
        b.label[U[i]]=mode==1 ? i : colors[i];
        assert(0<=b.label[U[i]] && b.label[U[i]]<q);
    }
    Bits A=b.fixed|b.candidates;
    for (int v=A._Find_first();v<b.n;v=A._Find_next(v)) {
        for (int w=0;w<N/64;++w) {
            auto a=dist.active_layer_word(v,1,w), r=a;
            for(int j=2;j<=b.k;++j) r |= dist.active_layer_word(v,j,w);
            b.adj[v]|=Bits(a)<<(w*64);
            b.ball[v]|=Bits(r)<<(w*64);
        }
        b.ball[v].set(v);
    }
    int bound=b.compute(cutoff,stats,mode==5);
#ifdef CLUB_TRACE
    if (mode!=1 && bound<=cutoff) {
        Stats audit;
        const int full=b.compute(-1,audit);
        assert(full<=bound && bound<=b.q);
        fprintf(stderr,"CUT,%lld,%d,%d,%d,%d,%d,%d,%d\n",nodes,F.size(),U.size(),
                q,b.q,cutoff,bound,full);
    }
#endif
    if (bound<=cutoff) ++stats.cuts;
    return bound;
}
int node_bound(const Set &F,const Set &U,const BitKDN::KDN &dist,
               const vector<int> &colors,int q,int cutoff) {
    if(mode==1) q=U.size();
    if(dist.get_n()<=64) return evaluate<64>(F,U,dist,colors,q,cutoff);
    if(dist.get_n()<=128) return evaluate<128>(F,U,dist,colors,q,cutoff);
    return evaluate<256>(F,U,dist,colors,q,cutoff);
}
} // namespace upper
