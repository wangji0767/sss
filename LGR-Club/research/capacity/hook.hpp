#include "loss.hpp"
long long nodes=0,attempts=0,cuts=0,evals=0,passes=0;
const bool domain_mode = getenv("LOSS_DOMAIN") && atoi(getenv("LOSS_DOMAIN"));
const int extra=clamp(atoi(getenv("LOSS_GAP")?getenv("LOSS_GAP"):"0"),0,256);
const int split_depth=clamp(atoi(getenv("LOSS_DEPTH")?getenv("LOSS_DEPTH"):"0"),0,6);
template<int N>
bool test_size(Set &F,Set &U,const vector<int> &colors,int q) {
    loss::Test<N> t;
    t.n=F.size()+U.size();
    t.k=Params.k;
    int id[N];
    for(int i=0;i<t.n;++i) {
        if(i<F.size()) {
            id[i]=F[i];
            t.col[i]=q+i;
            t.fixed.set(i);
            t.must.set(q+i);
        } else {
            id[i]=U[i-F.size()];
            t.col[i]=colors[i-F.size()];
            if(t.col[i]<0) return false;
        }
        for(int j=0;j<i;++j) if(ctx.bitkdn.get_distance(id[i],id[j])==1) {
            t.edge[i].set(j);
            t.edge[j].set(i);
        }
    }
    t.subdivide=domain_mode;
    bool fail=t.reject(best_sz+1,split_depth);
    evals+=t.calls;
    passes+=t.rounds;
    return fail;
}
bool test_node(Set &F,Set &U,const vector<int> &colors,int q) {
    ++attempts;
    int n=F.size()+U.size();
    bool result=n<=64 ? test_size<64>(F,U,colors,q) :
        n<=128 ? test_size<128>(F,U,colors,q) : test_size<256>(F,U,colors,q);
    cuts+=result;
    return result;
}
