// Differential tests for checkpoint nesting, forced replay and pair moves.
#include "../src/SearchKDN.hpp"
#include "../src/BitKDN.hpp"
#include "../src/Graph.hpp"
#include "../src/DSATUR.hpp"
#include <random>
#include <numeric>
#include <iostream>
#include <chrono>

void check_time() {}
void check_mb() {}
void check_mb_alloc(long long) {}
using GraphRows = std::vector<std::vector<int>>;
using Pairs = std::vector<std::pair<int,int>>;

static std::vector<int> oracle(int root, const GraphRows& g,
                              const std::vector<int>& live, int k) {
    std::vector<int> d(g.size(),k+1),q{root};
    d[root]=0;
    for(size_t p=0;p<q.size();++p) {
        int u=q[p];
        if (d[u]==k) break;
        for(int w:g[u]) if(live[w] && d[w]>k) {
            d[w]=d[u]+1;
            q.push_back(w);
        }
    }
    return d;
}

static void verify(const KDN::SearchIndex& idx,const GraphRows& g,
                   const std::vector<int>& live, int k) {
    const int n=g.size();
    assert(idx.get_total_active_count()==std::accumulate(live.begin(),live.end(),0));
    for(int v=0;v<n;++v) {
        assert(idx.is_active(v)==bool(live[v]));
        if(!live[v]) { assert(idx.get_current_size(v)==0); continue; }
        const auto d=oracle(v,g,live,k);
        std::vector<int> profile(k+1);
        for(int w=0;w<n;++w) if(live[w]) {
            assert(idx.compatible(v,w)==(d[w]<=k));
            assert(idx.get_distance(v,w)==d[w]);
            if(v!=w && d[w]<=k) {
                ++profile[0];
                ++profile[d[w]];
            }
        }
        assert(profile==idx.get_layer(v));
        assert(profile[0]+1==idx.get_current_size(v));
    }
}

static void walk(KDN::SearchIndex& idx,const GraphRows& g,std::vector<int>& live,
                 int k,int depth,std::mt19937& gen,size_t budget) {
    const auto prior=live;
    idx.push_checkpoint();
    for(int r=0;r<3 && idx.get_total_active_count();++r) {
        int x=gen()%live.size();
        while(!live[x]) x=(x+1)%live.size();
        Pairs expected,actual;
        live[x]=0;
        for(int v=0;v<int(live.size());++v) if(live[v]) {
            auto d=oracle(v,g,live,k);
            for(int w=0;w<v;++w)
                if(live[w] && idx.compatible(v,w) && d[w]>k) expected.emplace_back(v,w);
        }
        if (r%2) idx.get_k_neighbors(x,k);
        idx.delete_vertex(x,&actual);
        idx.delete_vertex(x,&actual);
        for(auto& [a,b]:actual) if(a<b) std::swap(a,b);
        std::sort(actual.begin(),actual.end());
        assert(actual==expected);
        assert(idx.logged_changes()<=budget);
        verify(idx,g,live,k);
    }
    if(depth && idx.get_total_active_count()) {
        walk(idx,g,live,k,depth-1,gen,budget);
        walk(idx,g,live,k,depth-1,gen,budget);
    }
    idx.pop_checkpoint();
    live=prior;
    verify(idx,g,live,k);
}

template<class Index>
void replay(Index& idx, const Graph& g,int k,int multiple=-1) {
    using Clock = std::chrono::steady_clock;
    std::vector<int> order(g.V);
    std::iota(order.begin(),order.end(),0);
    std::mt19937 gen(91);
    std::shuffle(order.begin(),order.end(),gen);
    auto start=Clock::now();
    if constexpr (std::is_same_v<Index,KDN::SearchIndex>)
        idx.init(g.V,k,g.adj,multiple<0 ? SIZE_MAX : size_t(multiple)*g.V);
    else idx.init(g.V,k,g.adj);
    auto ready=Clock::now();
    uint64_t hash=0;
    for(int u:order) {
        idx.push_checkpoint();
        hash=hash*1000003+idx.get_current_size(u);
        auto neighbors=idx.get_k_neighbors(u,k);
        idx.delete_vertex(u);
        for(int v:neighbors) hash+=idx.get_current_size(v);
    }
    auto bottom=Clock::now();
    if constexpr (std::is_same_v<Index,KDN::SearchIndex>)
        if(multiple>=0) std::cerr<<idx.logged_changes()<<',';
    for(auto it=order.rbegin();it!=order.rend();++it) {
        idx.pop_checkpoint();
        hash=hash*1000003+idx.get_current_size(*it);
    }
    auto finish=Clock::now();
    if constexpr (std::is_same_v<Index,KDN::SearchIndex>)
        if(multiple>=0) std::cerr<<idx.replay_count()<<'\n';
    auto seconds=[](auto a,auto b) {return std::chrono::duration<double>(b-a).count();};
    std::cout<<hash<<','<<seconds(start,ready)<<','<<seconds(ready,bottom)<<','<<seconds(bottom,finish)<<'\n';
}

// A complete candidate graph except for one missing edge needs n-1 colors.
// Two additional selected vertices are universal and absent from u.
static void color_boundaries() {
    DSATUR::Solver solver;
    KDN::SearchIndex idx;
    for (int n : {65,66,67,129,130,131}) {
        GraphRows g(n+2);
        for(int a=0;a<n+2;++a) for(int b=0;b<a;++b) if(a!=1 || b!=0) {
            g[a].push_back(b);
            g[b].push_back(a);
        }
        idx.init(n+2,1,g);
        std::vector<int> u(n);
        std::iota(u.begin(),u.end(),0);
        for(int limit : {0,1,63,64,65,127,128,129,n-2,n-1,n}) {
            int highest=-1;
            solver.solve_candidates(u,idx,2,highest,limit);
            assert((highest+1<=limit)==(n-1<=limit));
        }
    }
}

int main(int argc,char**argv) {
    KDN::SearchIndex idx;
    if(argc==4 || argc==5) {
        Graph g(argv[1]);
        int k=std::stoi(argv[2]);
        if(std::string(argv[3])=="legacy") {
            BitKDN::KDN legacy;
            replay(legacy,g,k);
        } else replay(idx,g,k,argc==5 ? std::stoi(argv[4]) : -1);
        return 0;
    }
    color_boundaries();
    std::mt19937 gen(991);
    size_t replays=0;
    for(int trial=0;trial<84;++trial) {
        int n=trial<78 ? 6+gen()%28 : 63+trial-78;
        int k=2+trial%5;
        int pct=5+gen()%65;
        GraphRows g(n);
        for(int u=0;u<n;++u) for(int v=0;v<u;++v) if(int(gen()%100)<pct) {
            g[u].push_back(v);
            g[v].push_back(u);
        }
        for(size_t budget:{size_t(0),size_t(2),size_t(4*n)}) {
            idx.init(n,k,g,budget);
            std::vector<int> live(n,1);
            verify(idx,g,live,k);
            walk(idx,g,live,k,2,gen,budget);
            replays+=idx.replay_count();
        }
    }
    assert(replays);
    for(int n:{129,257,1024,1025}) {
        GraphRows path(n);
        for(int v=1;v<n;++v) { path[v].push_back(v-1); path[v-1].push_back(v); }
        idx.init(n,4,path,0);
        idx.push_checkpoint();
        idx.delete_vertex(n/2);
        assert(idx.validate_current_sizes(n));
        idx.pop_checkpoint();
        assert(idx.validate_current_sizes(n));
    }
    std::cout<<"Nested rollback passed, replayed "<<replays<<" deletions\n";
}
