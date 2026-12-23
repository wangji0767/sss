// Independent tiny-graph oracle. Only the verifier enumerates subdomains.
#include "../../src/AnchorBound.hpp"
#include <iostream>
#include <random>
#include <numeric>
using namespace std;
void check_time() {}

using Rows = vector<vector<int>>;
int pop(int x) { return __builtin_popcount(unsigned(x)); }
vector<int> ids(int mask) {
    vector<int> out;
    for (;mask;mask&=mask-1) out.push_back(__builtin_ctz(mask));
    return out;
}
struct Counts {
    long long states=0, probes=0, orders=0, exclusions=0, strict=0;
};

Counts verify(const Rows &g, int k) {
    Counts stats;
    const int n=g.size(), N=1<<n, ranks=(n+1)/2+1;
    vector<int> adj(n),universal(N),degree(N);
    for(int v=0;v<n;++v) for(int u:g[v]) adj[v]|=1<<u;
    for(int e=1;e<N;++e) {
        degree[e]=pop(e);
        for(int v:ids(e)) {
            int reach=1<<v;
            for(int j=0;j<k;++j) {
                int next=reach;
                for(int x=reach;x;x&=x-1) next|=adj[__builtin_ctz(x)]&e;
                reach=next;
            }
            degree[e]=min(degree[e],pop(reach));
            if(reach==e) universal[e]|=1<<v;
        }
    }
    // Independent max over subsets for H, true optimum, and ordinary distance core.
    vector<int> opt(N*N),core(N*N);
    vector<vector<int>> u(ranks,vector<int>(N*N));
    for(int d=0;d<N;++d) for(int e=d;;e=(e-1)&d) {
        for(int m=universal[e];;m=(m-1)&universal[e]) {
            int key=d*N+m;
            u[0][key]=max(u[0][key],pop(e));
            core[key]=max(core[key],degree[e]);
            if(universal[e]==e) opt[key]=max(opt[key],pop(e));
            if(!m)break;
        }
        if(!e)break;
    }
    for(int r=1;r<ranks;++r) for(int d=0;d<N;++d) for(int m=d;;m=(m-1)&d) {
        const int key=d*N+m, single=universal[m]==m?pop(m):0;
        // Max-min formula, including the no-extension alternative.
        int best=single;
        for(int c=d^m;c;c=(c-1)&(d^m)) {
            int score=n;
            for(int b=c;b;b&=b-1)
                score=min(score,u[r-1][(m|c)*N+(m|(b&-b))]);
            best=max(best,score);
        }
        u[r][key]=best;
        assert(opt[key]<=best && best<=u[r-1][key]);
        if(r==1) assert(best<=core[key] && core[key]<=u[0][key]);
        if(r>1 && best<u[r-1][key]) ++stats.strict;
        if(n<=5) {
            auto order=ids(d^m);
            int minimax=n;
            do {
                int value=single, rem=d;
                for(int x:order) {
                    value=max(value,u[r-1][rem*N+(m|(1<<x))]);
                    rem^=1<<x;
                }
                minimax=min(minimax,value);
                ++stats.orders;
            } while(next_permutation(order.begin(),order.end()));
            assert(minimax==best);
        }
        if(!m)break;
    }
    for(int d=0;d<N;++d) for(int m=d;;m=(m-1)&d) {
        const int key=d*N+m;
        // Protected paths through m persist in every smaller domain.
        // Compute the exact matching number independently on tiny states.
        auto matching=[&](auto&& self,int pool)->int {
            if(!pool) return 0;
            int x=pool&-pool,rest=pool^x;
            int ans=self(self,rest);
            for(int z=rest;z;z&=z-1){
                int y=z&-z;
                // Test just x -> y, not universality in m+{x,y}.
                int reach=x;
                for(int d=0;d<k;++d){
                    int next=reach;
                    for(int b=reach;b;b&=b-1)next|=adj[__builtin_ctz(b)]&(m|x|y);
                    reach=next;
                }
                if(!(reach&y))ans=max(ans,1+self(self,rest^y));
            }
            return ans;
        };
        int nu=matching(matching,d^m);
        ++stats.states;
        for(int t=1;t<=pop(d)+1;++t) {
            AnchorBound engine(g,k,ids(m),ids(d^m),t);
            for(int r=0;r<ranks;++r) {
                const bool expected=u[r][key]<t;
                if(r>=min(nu,pop(d)-t+1))
                    assert(expected==(opt[key]<t));
                vector<int> gone;
                bool cut=engine.prune(r,&gone);
                assert(cut==expected);
                ++stats.probes;
                for(int x:gone) {
                    assert(((d^m)>>x&1) && opt[d*N+(m|(1<<x))]<t);
                    ++stats.exclusions;
                }
            }
        }
        if(!m)break;
    }
    return stats;
}

int main() {
    long long probes=0,states=0,orders=0,exclusions=0,strict=0,graphs=0;
    // All labelled graphs up to 5 vertices plus fixed random samples.
    for(int n=1;n<=8;++n) {
        const int cases=n<=5?1<<(n*(n-1)/2):n==6?300:n==7?120:40;
        graphs+=cases;
        #pragma omp parallel for schedule(dynamic) reduction(+:states,probes,orders,exclusions,strict)
        for(int b=0;b<cases;++b) {
            Rows g(n);
            mt19937 rng(n*12345+b);
            int index=0;
            for(int i=0;i<n;++i) for(int j=0;j<i;++j) {
                if(n<=5 ? ((b>>index++)&1) : int(rng()%100)<10+(b%9)*10) {
                    g[i].push_back(j);
                    g[j].push_back(i);
                }
            }
            for(int k:{2,3,4}) {
                auto x=verify(g,k);
                states+=x.states;probes+=x.probes;orders+=x.orders;
                exclusions+=x.exclusions;strict+=x.strict;
            }
        }
    }
    cout<<"graphs="<<graphs<<" states="<<states<<" thresholds="<<probes
        <<" orders="<<orders<<" exclusions="<<exclusions<<" strict_steps_after_U1="<<strict<<'\n';
}
