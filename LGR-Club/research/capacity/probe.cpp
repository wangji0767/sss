// Independent study of bounds on a rooted k-ball. No changes to mkcb.
#include <algorithm>
#include <bitset>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <vector>
#include "../../src/DSATUR.hpp"
void check_time() {} // DSATUR callback. This standalone experiment has no deadline.
using namespace std;
constexpr int MAX_N = 256;
using Mask = bitset<MAX_N>;
using Rows = vector<Mask>;
using Ids = vector<int>;
struct Graph {
    Rows adj;
    explicit Graph(int n) : adj(n) {
        if (n > MAX_N) throw runtime_error("experiment limited to 256 vertices");
    }
    void edge(int a,int b) {
        if (a != b) { adj.at(a).set(b); adj.at(b).set(a); }
    }
};
// libstdc++ bitset operations
#define FORBIT(i, m) for(int i = int((m)._Find_first()); i < MAX_N; i = int((m)._Find_next(i)))
Mask ball(const Rows &adj, Mask start, Mask allowed, int k) {
    Mask seen = start & allowed, layer = seen;
    while (k-- > 0 && layer.any()) {
        Mask next;
        FORBIT(v,layer) next |= adj[v];
        layer = (next & allowed) & ~seen;
        seen |= layer;
    }
    return seen;
}
struct Probe {
    const Rows &adj;
    int root, k;
    Mask all;
    Rows H, near, colors;
    Probe(const Graph &g,int r,int radius): adj(g.adj),root(r),k(radius),
          H(adj.size()),near(adj.size()) {
        all = ball(adj,Mask().set(root),Mask().set(),k);
        Ids U;
        vector<pair<int,int>> edges;
        FORBIT(v,all) {
            H[v] = ball(adj, Mask().set(v), all, k);
            near[v] = ball(adj, Mask().set(v), all, k-1);
            if (v == root) continue;
            for (int j=0; j<int(U.size()); ++j)
                if (H[v][U[j]]) edges.emplace_back(j,U.size());
            U.push_back(v);
        }
        if (U.empty()) return;
        DSATUR::Solver ds;
        int maxcolor=-1;
        long long count=0;
        auto &c = ds.solve(U.size(), edges, 1, maxcolor, count); // no early exit
        colors.resize(maxcolor+1);
        for (int j=0; j<int(U.size()); ++j) colors.at(c[j]).set(U[j]);
    }
    // Does every pairwise-compatible transversal fail the first-hop test?
    // 0: some survives; 1: no H-triangle; 2: at least one H-triangle, all fail.
    int triple(int i,int j,int l) const {
        bool triangle=false;
        auto fails = [&](int u,int v,int z) {
            return !adj[u][v] && ((adj[u] & near[v] & H[z]).none() ||
                                    (adj[v] & near[u] & H[z]).none());
        };
        FORBIT(u,colors[i]) {
            Mask b = colors[j] & H[u];
            FORBIT(v,b) {
                Mask c = colors[l] & H[u] & H[v];
                FORBIT(z,c) {
                    triangle=true;
                    if (!fails(u,v,z) && !fails(u,z,v) && !fails(v,z,u)) return 0;
                }
            }
        }
        return triangle ? 2 : 1;
    }
    // Require a genuine support failure to seed a block, then enlarge while
    // all triples are certified. The graph H and the original colors stay fixed.
    int cap2(vector<Ids>* proof=nullptr) const {
        int q=colors.size(), saved=0;
        Mask freeColors;
        for (int i=0;i<q;++i) freeColors.set(i);
        for (int i=0;i<q;++i) if (freeColors[i]) {
            Ids block;
            for (int j=i+1;j<q && block.empty();++j) if (freeColors[j])
                for (int l=j+1;l<q;++l) if (freeColors[l] && triple(i,j,l)==2) {
                    block={i,j,l}; break;
                }
            if (block.empty()) continue;
            for (int v:block) freeColors.reset(v);
            FORBIT(v,freeColors) {
                bool ok=true;
                for (int a=0;ok && a<int(block.size());++a)
                    for (int b=0;b<a;++b)
                        if (!triple(block[a],block[b],v)) { ok=false; break; }
                if (ok) { block.push_back(v); freeColors.reset(v); }
            }
            if(proof) proof->push_back(block);
            saved += int(block.size())-2;
        }
        return q-saved;
    }
    // Assume each color in J contributes a vertex. Keep all outside vertices
    // available for paths, including ones from previously packed cores.
    bool impossible(const Ids &J,bool induced) const {
        Mask D=all, before;
        do {
            before=D;
            for (int i:J) {
                Mask src=colors[i]&D, reachable;
                if (src.none()) return true;
                if (induced) reachable=ball(adj,src,D,k);
                else { FORBIT(v,src) reachable |= H[v]; }
                D &= reachable;
                if (!D[root]) return true;
            }
            if (induced) D=ball(adj,Mask().set(root),D,k);
        } while (D!=before);
        for (int i:J) if ((colors[i]&D).none()) return true;
        return false;
    }
    // Divide-and-conquer minimal conflict extraction. base + extra is impossible.
    Ids explain(const Ids &base, const Ids &extra, bool induced) const {
        if (impossible(base,induced)) return {};
        if (extra.empty()) throw logic_error("missing conflict");
        if (extra.size()==1) return {extra.front()};
        auto mid=extra.begin()+extra.size()/2;
        Ids left(extra.begin(),mid), right(mid,extra.end()), tmp=base;
        tmp.insert(tmp.end(),left.begin(),left.end());
        Ids b=explain(tmp,right,induced);
        tmp=base;
        tmp.insert(tmp.end(),b.begin(),b.end());
        Ids a=explain(tmp,left,induced);
        a.insert(a.end(),b.begin(),b.end());
        return a;
    }
    int pack(bool induced, vector<Ids>* proof=nullptr) const {
        Ids rest(colors.size());
        iota(rest.begin(),rest.end(),0);
        stable_sort(rest.begin(),rest.end(),[&](int a,int b){
            return colors[a].count()<colors[b].count();
        });
        int q=colors.size();
        while (!rest.empty() && impossible(rest,induced)) {
            Ids core=explain({},rest,induced);
            if (core.empty() || !impossible(core,induced)) throw logic_error("invalid core");
            Mask used;
            for (int i:core) used.set(i);
            rest.erase(remove_if(rest.begin(),rest.end(),[&](int i){return used[i];}),rest.end());
            if(proof) proof->push_back(core);
            --q;
        }
        return q;
    }
    struct Results { int ds, cap, fixed, path, best; };
    Results run() const {
        const int q=colors.size();
        if (q+1 == int(all.count())) return {q+1,q+1,q+1,q+1,q+1};
        int b=cap2(), h=pack(false), p=pack(true);
        return {q+1,b+1,h+1,p+1,1+min({b,h,p})};
    }
};
// Independent verification via all subsets and Floyd-Warshall.
Ids exact(const Graph &g,int k) {
    int n=g.adj.size();
    Ids best(n,1);
    for (int bits=1;bits<(1<<n);++bits) {
        Ids vs;
        for (int i=0;i<n;++i) if ((bits>>i)&1) vs.push_back(i);
        int d[12][12];
        for(int u:vs) for(int v:vs) d[u][v]=u==v ? 0 : (g.adj[u][v] ? 1 : 100);
        for(int z:vs) for(int u:vs) for(int v:vs) d[u][v]=min(d[u][v],d[u][z]+d[z][v]);
        int diam=0;
        for(int u:vs) for(int v:vs) diam=max(diam,d[u][v]);
        if(diam<=k) for(int u:vs) best[u]=max(best[u],int(vs.size()));
    }
    return best;
}
void check(const Graph &g, int &tested) {
    for(int k:{2,3,4}) {
        auto opt=exact(g,k);
        for(int i=0;i<int(g.adj.size());++i) {
            auto b=Probe(g,i,k).run();
            if(b.best<opt[i] || max({b.cap,b.fixed,b.path})>b.ds)
                throw logic_error("incorrect bound");
            ++tested;
        }
    }
}
// Subdivide the edges of K_t; attach a root via private spokes.
Graph example(int k,int t,int m) {
    int p=k/2, next=1+t*m;
    Graph g(next+(k+p-2)*t*(t-1)/2);
    for(int i=0;i<t;++i) for(int j=0;j<i;++j) {
        int start=next;
        next+=k-1;
        for(int h=0;h<m;++h) {
            g.edge(1+i*m+h,start); g.edge(1+j*m+h,start+k-2);
        }
        for(int h=1;h<k-1;++h) g.edge(start+h-1,start+h);
        int v=start+p-1;
        for(int h=1;h<p;++h) {g.edge(v,next);v=next++;}
        g.edge(0,v);
    }
    return g;
}
void tests() {
    int tested=0;
    for(int n=1;n<=5;++n) for(int b=0;b<(1<<(n*(n-1)/2));++b) {
        Graph g(n);
        int e=0;
        for(int i=0;i<n;++i) for(int j=0;j<i;++j,++e) if((b>>e)&1) g.edge(i,j);
        check(g,tested);
    }
    mt19937 gen(20261218);
    for(int z=0;z<200;++z) {
        Graph g(6+z%5);
        for(int i=0;i<int(g.adj.size());++i) for(int j=0;j<i;++j)
            if(int(gen()%100)<10+10*((z/5)%9)) g.edge(i,j);
        check(g,tested);
    }
    cout<<"oracle checks: "<<tested<<" passed\n";
    cout<<"k,t,m,n,ds,cap2,fixed,path,best\n";
    for(int k=2;k<=6;++k) for(int t:{3,5}) {
        int m=30;
        Graph g=example(k,t,m);
        Probe P(g,0,k);
        auto b=P.run();
        if(P.all.count()!=g.adj.size() || b.cap>=t*m+1 || b.fixed<t*m+1 ||
            (k==2 && t==3 && b.best!=2*m+2)) throw logic_error("family mismatch");
        cout<<k<<','<<t<<','<<m<<','<<g.adj.size()<<','<<b.ds<<','<<b.cap<<','
            <<b.fixed<<','<<b.path<<','<<b.best<<'\n';
    }
    // Odd conflict paths in rooted bipartite instances.
    for(int t:{7,9,15}) for(int m:{1,3}) {
        Graph g(2*t*m);
        for(int i=0;i<t*m;++i) for(int j=0;j<t*m;++j)
            if(j/m!=i/m && j/m!=(i/m+1)%t) g.edge(i,t*m+j);
        auto b=Probe(g,0,2).run();
        if(b.best<(t-1)*m || b.fixed<t*m) throw logic_error("cycle mismatch");
        cout<<"cycle t="<<t<<" m="<<m<<" ds="<<b.ds<<" cap2="<<b.cap
            <<" fixed="<<b.fixed<<" path="<<b.path<<" opt="<<(t-1)*m<<'\n';
    }
}
Graph read(const string &file) {
    ifstream in(file);
    int n,m;
    if(!(in>>n>>m) || n<1 || m<0) throw runtime_error("expected n m header");
    Graph g(n);
    for(int e=0;e<m;++e) {
        int u,v;
        if(!(in>>u>>v) || min(u,v)<1 || max(u,v)>n) throw runtime_error("expected 1-based edges");
        g.edge(u-1,v-1);
    }
    return g;
}
int main(int argc,char **argv) {
    if(argc==1) { tests(); return 0; }
    cout<<"graph,k,root,n,ds,cap2,fixed,path,best\n";
    for(int i=1;i<argc;++i) {
        string file=argv[i];
        Graph g=read(file);
        for(int k:{2,3,4}) for(int r=0;r<int(g.adj.size());++r) {
            Probe p(g,r,k);
            auto b=p.run();
            cout<<file.substr(file.find_last_of('/')+1)<<','<<k<<','<<r+1<<','<<p.all.count()
                <<','<<b.ds<<','<<b.cap<<','<<b.fixed<<','<<b.path<<','<<b.best<<'\n';
        }
    }
    return 0;
}
