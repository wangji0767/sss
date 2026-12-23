#include "bound.hpp"
#include "../../src/StreamingBound.hpp"
void check_time() {}
StreamingBound streaming;
long long root_checks=0, streamed=0, pruned=0, batch_pruned=0, excluded=0;
#include <cassert>
#include <iostream>
#include <random>
using namespace std;

using Mask=unsigned;
int size_of(Mask x) {return __builtin_popcount(x);}
Mask visit(const vector<Mask> &adj, int k, int u, Mask domain) {
    Mask reached=1u<<u;
    for(int d=0;d<k;++d) {
        Mask prev=reached;
        for(int i=0;i<int(adj.size());++i)
            if(prev>>i&1) reached|=adj[i]&domain;
    }
    return reached;
}

long long states=0, checks=0, strict=0;
upper::Stats stats;
void test(const vector<Mask> &adj, mt19937 &gen, bool exhaustive) {
    int n=adj.size(), all=(1<<n)-1;
    vector<vector<int>> graph(n);
    vector<uint64_t> a(n,~0ULL), bmask(n,~0ULL), missed(n,~0ULL);
    KDN::BatchScratch work{a.data(),bmask.data(),missed.data(),size_t(n)};
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        if(adj[i]>>j&1) graph[i].push_back(j);
    for (int k:{2,3,4}) {
        upper::Bound<64> b;
        b.n=n;
        b.k=k;
        for(int i=0;i<n;++i) {
            b.adj[i]=adj[i];
            b.ball[i]=visit(adj,k,i,all);
        }
        // Compute all exact conditional optima by enumerating induced subsets.
        vector<int> opt(all+1);
        for(int s=all;s>0;--s) {
            bool feasible=true;
            for(int i=0;i<n;++i) if(s>>i&1)
                if(int(visit(adj,k,i,s))!=s) {feasible=false;break;}
            if(feasible) opt[s]=size_of(s);
            for(int i=0;i<n;++i) if(!(s>>i&1)) opt[s]=max(opt[s],opt[s|(1<<i)]);
        }
        for(int j=1;j<=(exhaustive?all:10);++j) {
            int f=exhaustive ? j : int(1+gen()%all);
            b.fixed=f;
            b.candidates=all^f;
            ++states;
            vector<int> fixed, order;
            for(int v=0;v<n;++v) (f>>v&1 ? fixed : order).push_back(v);
            for(int L=size_of(f);L<=n;++L) {
                bool cut=streaming.prune(graph,k,fixed,order,L,
                                         [&](int v){return int(b.ball[v].count());});
                assert(!cut || opt[f]<=L);
                // Exercise the batched kernel even on the smallest graphs.
                // Every rejected prefix vertex must also be safe individually.
                bool batch=streaming.prune<1>(graph,k,fixed,order,L,
                    [&](int v){return int(b.ball[v].count());},work,[&](int v){
                        assert(opt[f|(1<<v)]<=L);
                        ++excluded;
                    });
                assert(!batch || opt[f]<=L);
                if (fixed.size()==1) {
                    const int root=fixed.front();
                    vector<int> neighbors;
                    for(int x:order) if(b.ball[root][x]) neighbors.push_back(x);
                    bool remove=streaming.prune_root<1>(graph,k,root,neighbors,L,
                        [&](int v){return int(b.ball[v].count());},work);
                    assert(!remove || opt[f]<=L);
                    ++root_checks;
                }
                batch_pruned+=batch;
                ++streamed;
                pruned+=cut;
            }
            for(bool color:{false,true}) {
                int q=0;
                for(int v=0;v<n;++v) if(f>>v&1) b.label[v]=q++;
                for(int v=0;v<n;++v) if(!(f>>v&1)) {
                    Mask used=0;
                    for(int u=0;u<v;++u)
                        if(!(f>>u&1) && b.ball[v][u]) used|=1u<<b.label[u];
                    int c=size_of(f);
                    while(used>>c&1) ++c;
                    b.label[v]=color ? c : q;
                    q=max(q,b.label[v]+1);
                }
                b.q=q;
                int exact_bound=b.compute(-1,stats);
                int simple=b.compute(-1,stats,true);
                assert(opt[f]<=exact_bound && exact_bound<=simple && simple<=q);
                strict+=color && exact_bound<q;
                for(int L=size_of(f);L<=n;++L) {
                    int ub=b.compute(L,stats);
                    assert(exact_bound<=ub && ub<=q);
                    assert((ub<=L)==(exact_bound<=L));
                    ++checks;
                }
            }
        }
    }
}

template<int N>
void family(int groups,int m) {
    upper::Bound<N> b;
    const int n=1+groups*(1+m);
    assert(n<=N && m>=groups-1 && groups>=3);
    b.n=b.q=n; b.k=2;
    b.fixed.set(0);
    for(int i=0;i<n;++i) {
        b.label[i]=i;
        if(i) b.candidates.set(i);
    }
    auto edge=[&](int i,int j){b.adj[i].set(j);b.adj[j].set(i);};
    for(int i=0;i<groups;++i) {
        edge(0,i+1);
        for(int j=0;j<groups;++j) if(i!=j)
            for(int t=0;t<m;++t) edge(i+1,1+groups+j*m+t);
    }
    for(int v=0;v<n;++v) {
        b.ball[v]=b.adj[v];
        b.ball[v].set(v);
        for(int u=0;u<n;++u) if(b.adj[v][u]) b.ball[v]|=b.adj[u];
    }
    const int chi=1+groups*m, optimum=2+(groups-1)*m;
    int plain=b.compute(-1,stats);
    assert(plain==optimum);
    // Pair each intermediate with a terminal from its missing group.
    for(int i=0;i<groups;++i) b.label[i+1]=1+i*m;
    for(int i=groups+1;i<n;++i) b.label[i]=i-groups;
    b.q=chi;
    int combined=b.compute(-1,stats);
    assert(combined==optimum);
    cout<<"n="<<n<<" chi="<<chi<<" direct="<<plain<<" combined="<<combined<<'\n';
}

// Replace each vertex of an eight-vertex graph by a clique of true twins.
// Adding all twins of a chosen vertex preserves feasibility. Thus the exact
// conditional optimum comes from enumerating only 255 weighted subsets.
void test_blocks() {
    mt19937 rng(783);
    int checks=0;
    for(int n:{63,64,65,127,128,129,257}) for(int trial=0;trial<12;++trial) {
        vector<Mask> adj(8);
        for(int i=0;i<8;++i) for(int j=0;j<i;++j)
            if(int(rng()%100)<18+trial*3) { adj[i]|=1u<<j; adj[j]|=1u<<i; }
        vector<int> id(n),weight(8);
        for(int i=0;i<n;++i) { id[i]=i<8?i:rng()%8; ++weight[id[i]]; }
        shuffle(id.begin(),id.end(),rng);
        vector<vector<int>> graph(n);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            if(i!=j && (id[i]==id[j] || (adj[id[i]]>>id[j]&1))) graph[i].push_back(j);
        vector<uint64_t> a(n,~0ULL),b(n,~0ULL),c(n,~0ULL);
        KDN::BatchScratch work{a.data(),b.data(),c.data(),size_t(n)};
        for(int k:{2,3,4}) {
            int opt[256]={};
            for(int s=255;s;--s) {
                int value=0;
                for(int i=0;i<8;++i) if(s>>i&1) {
                    if(int(visit(adj,k,i,s))!=s) { value=0; break; }
                    value+=weight[i];
                }
                opt[s]=value;
                for(int i=0;i<8;++i) opt[s]=max(opt[s],opt[s|(1<<i)]);
            }
            int root=int(rng()%n), f=1<<id[root];
            vector<int> order;
            const Mask reached=visit(adj,k,id[root],255);
            for(int i=0;i<n;++i) if(i!=root && (reached>>id[i]&1)) order.push_back(i);
            auto size=[&](int){ return n; }; // conservative, stresses tie handling
            for(int L:{opt[f]-1,opt[f],max(0,int(order.size())-2)}) {
                bool remove=streaming.prune_root(graph,k,root,order,L,size,work);
                assert(!remove || opt[f]<=L);
                bool prune=streaming.prune(graph,k,{root},order,L,size,work,[&](int x){
                    assert(opt[f|(1<<id[x])]<=L);
                });
                assert(!prune || opt[f]<=L);
                ++checks;
            }
            // Multiple fixed vertices, possibly in different source blocks.
            // The optimum conditioned on twin classes is still exact.
            const int other=(root+n/2)%n;
            f |= 1<<id[other];
            order.clear();
            for(int i=0;i<n;++i) if(i!=root && i!=other) order.push_back(i);
            for(int L:{max(2,opt[f]-1),max(2,opt[f]),n/2,n-2}) {
                bool cut=streaming.prune(graph,k,{root,other},order,L,size,work,[&](int x){
                    assert(opt[f|(1<<id[x])]<=L);
                });
                assert(!cut || opt[f]<=L);
                ++checks;
            }
        }
    }
    cout<<checks<<" multiword root/search comparisons passed\n";
}

// Six-cycle with a mandatory center adjacent to its even vertices.
// Each antipodal pair is incompatible. The three even vertices and center
// attain four, but the previous per-vertex capacity test could not certify it.
void pair_witness() {
    vector<vector<int>> graph(7);
    auto add=[&](int u,int v){graph[u].push_back(v); graph[v].push_back(u);};
    for(int i=0;i<6;++i) {
        add(i,(i+1)%6);
        if(!(i%2)) add(6,i);
    }
    vector<uint64_t> a(7),b(7),c(7);
    KDN::BatchScratch work{a.data(),b.data(),c.data(),7};
    vector<int> order{0,1,2,3,4,5};
    auto ball=[](int x){return x==6?7:6;};
    assert((!streaming.prune<1,false>(graph,2,{6},order,4,ball,work)));
    assert(streaming.prune(graph,2,{6},order,4,ball,work));
    assert(streaming.prune_root(graph,2,6,order,4,ball,work));
    assert(!streaming.prune(graph,2,{6},order,3,ball,work));
}

// Both fixed vertices see the entire graph. Every candidate has more
// than six vertices in its ball. The joint test still proves the cutoff.
void fixed_witness() {
    vector<Mask> adj{400,1536,104,1284,609,1172,532,289,649,338,42};
    const int n=adj.size(), all=(1<<n)-1, fixed=(1<<5)|(1<<8);
    vector<vector<int>> graph(n);
    vector<int> order;
    auto size=[&](int v){return size_of(visit(adj,2,v,all));};
    for(int i=0;i<n;++i) {
        for(int j=0;j<n;++j) if(adj[i]>>j&1) graph[i].push_back(j);
        if (fixed>>i&1) assert(size(i)==n);
        else { assert(size(i)>6); order.push_back(i); }
    }
    int optimum=0;
    for(int s=all;s;--s) if((s&fixed)==fixed) {
        bool ok=true;
        for(int i=0;i<n;++i)
            if((s>>i&1) && int(visit(adj,2,i,s))!=s) ok=false;
        if(ok) optimum=max(optimum,size_of(s));
    }
    assert(optimum==6);
    vector<uint64_t> a(n),b(n),c(n);
    KDN::BatchScratch work{a.data(),b.data(),c.data(),size_t(n)};
    assert((!streaming.prune<1,true,false>(graph,2,{5,8},order,6,size,work)));
    assert(streaming.prune(graph,2,{5,8},order,6,size,work));
    assert(!streaming.prune(graph,2,{5,8},order,5,size,work));
}

// F={f,h}. A completion must use z, so no padding vertex can
// occur. A terminal and its corresponding relay force one another.
void relay_family() {
    for(int g : {3,5,15,30,31,32,62,63,126,256}) {
        const int n = 3*g+3, f=0, h=1, z=2;
        vector<vector<int>> graph(n);
        auto add=[&](int x,int y){graph[x].push_back(y);graph[y].push_back(x);};
        add(f,z);add(h,z);
        for(int i=0;i<g;++i) {
            int r=3+i,t=3+g+i;
            add(f,r);add(r,t);add(t,h);
            const int p=3+2*g+i;
            add(p,r);add(p,t);
            for(int j=0;j<i;++j) add(p,p-i+j);
        }
        vector<int> order;
        for(int i=2;i<n;++i) order.push_back(i);
        vector<uint64_t> a(n,~0ULL),b(n,~0ULL),c(n,~0ULL);
        KDN::BatchScratch work{a.data(),b.data(),c.data(),size_t(n)};
        auto ball=[&](int x){
            if(x==z) return n-g;
            if(x==f || x==h) return n;
            return x>=n-g ? n-1 : n-g+1;
        };
        for(int x=0;x<n;++x){
            vector<bool> seen(n); seen[x]=true;
            for(int y:graph[x]){
                seen[y]=true;
                for(int w:graph[y]) seen[w]=true;
            }
            assert(count(seen.begin(),seen.end(),true)==ball(x));
        }
        assert((!streaming.prune<1,true,true,false>(graph,2,{f,h},order,g+2,ball,work)));
        assert(streaming.prune(graph,2,{f,h},order,g+2,ball,work));
        assert(streaming.prune(graph,2,{f,h},order,5,ball,work));
        assert(!streaming.prune(graph,2,{f,h},order,4,ball,work));
    }
    cout<<"Conditional relay family passed through 256 groups\n";
}

int main() {
    relay_family();
    fixed_witness();
    pair_witness();
    test_blocks();
    mt19937 gen(13279);
    for(int n=1;n<=5;++n) for(int s=0;s<1<<(n*(n-1)/2);++s) {
        vector<Mask> a(n);
        int p=0;
        for(int i=0;i<n;++i) for(int j=0;j<i;++j) if(s>>p++&1) {
            a[i]|=1u<<j; a[j]|=1u<<i;
        }
        test(a,gen,true);
    }
    for(int z=0;z<300;++z) {
        int n=6+z%7;
        vector<Mask> a(n);
        for(int i=0;i<n;++i) for(int j=0;j<i;++j) if(int(gen()%100)<10+z%80) {
            a[i]|=1u<<j; a[j]|=1u<<i;
        }
        test(a,gen,false);
    }
    // A universal center gives a known feasible solution at word boundaries.
    for(int n:{32,63,64,65,127,128,129,257}) {
        vector<vector<int>> g(n);
        vector<int> order;
        for(int i=1;i<n;++i) {
            g[i].push_back(0);
            g[0].push_back(i);
            if(i<n-1) order.push_back(i);
        }
        vector<uint64_t> a(n,~0ULL),b(n,~0ULL),c(n,~0ULL);
        KDN::BatchScratch work{a.data(),b.data(),c.data(),size_t(n)};
        for(int k:{2,3,4,5,6}) {
            assert(!streaming.prune(g,k,{0,n-1},order,n-1,[&](int){return n;},work));
            // Excluding the only relay disconnects every remaining pair.
            assert(streaming.prune(g,k,{n-1},order,n-2,[&](int){return n;},work));
        }
    }
    cout<<root_checks<<" root reductions checked\n";
    cout<<batch_pruned<<" batched cuts, "<<excluded<<" prefix exclusions checked\n";
    cout<<streamed<<" streaming thresholds, "<<pruned<<" pruned\n";
    cout<<states<<" states, "<<checks<<" cutoff checks, "<<strict<<" improvements over greedy coloring\n";
    family<64>(3,10);
    family<128>(3,30);
    family<256>(4,50);
}
