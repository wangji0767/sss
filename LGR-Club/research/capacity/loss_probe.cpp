// Reuse the same induced balls and color order as the first study.
#define main first_study
#include "probe.cpp"
#undef main
#include "loss.hpp"

template<int N, bool Project=false>
loss::Test<N,Project> setup(const Probe &p) {
    loss::Test<N,Project> t;
    t.k=p.k;
    Ids id;
    FORBIT(v,p.all) id.push_back(v);
    t.n=id.size();
    if(t.n>N) throw logic_error("too large");
    for(int i=0;i<t.n;++i) {
        if(id[i]==p.root) {
            t.fixed.set(i);
            t.col[i]=p.colors.size();
            t.must.set(t.col[i]);
        } else {
            t.col[i]=-1;
            for(int j=0;j<int(p.colors.size());++j)
                if(p.colors[j][id[i]]) t.col[i]=j;
            if(t.col[i]<0) throw logic_error("not colored");
        }
        for(int j=0;j<t.n;++j) if(p.adj[id[i]][id[j]]) t.edge[i].set(j);
    }
    return t;
}
template<int N,bool Project>
int bound(loss::Test<N,Project> &t,int ub,int depth) {
    while(ub>1 && t.reject(ub,depth)) --ub;
    return ub;
}
template<int N>
int add_proofs(const Probe &p,loss::Test<N,true> &t) {
    int old=p.colors.size();
    for(int mode=0;mode<3;++mode) {
        vector<Ids> blocks;
        int b=mode==0 ? p.cap2(&blocks) : p.pack(mode==2,&blocks);
        old=min(old,b);
        typename loss::Test<N,true>::Bits used;
        t.layers.emplace_back();
        for(const auto &ids:blocks) {
            typename loss::Test<N,true>::Block blk;
            blk.capacity=mode==0 ? 2 : int(ids.size())-1;
            for(int id:ids) {
                if(used[id]) throw logic_error("block overlap within partition");
                used.set(id);
                blk.colors.set(id);
            }
            t.layers.back().push_back(blk);
        }
    }
    return old+1;
}
void check_graph(const Graph &g,int &tests,int &cuts) {
    for(int k:{2,3,4}) {
        auto opt=exact(g,k);
        for(int i=0;i<int(g.adj.size());++i) {
            Probe p(g,i,k);
            auto t=setup<64,true>(p);
            add_proofs(p,t);
            int q=p.colors.size()+1;
            for(int depth:{0,1,2,4,2*t.n+1}) {
                t.subdivide=(depth==2*t.n+1);
                int b=bound(t,q,depth);
                if(b<opt[i] || (t.subdivide && b!=opt[i])) throw logic_error("incorrect bound");
                cuts+=b<q;
                ++tests;
            }
        }
    }
}
void structured() {
    for(int k=2;k<=6;++k) for(int groups:{3,5}) {
        int m=30;
        Graph g=example(k,groups,m);
        Probe p(g,0,k);
        auto t=setup<256>(p);
        t.subdivide=true;
        // Pick two endpoint groups and the private chain with its root spoke.
        // Other vertices are optional, so this is a lower bound with many fixed sets.
        for(int j=0;j<groups;++j) for(int i=0;i<j;++i) {
            auto f=t;
            int v=i*m+1, w=j*m+1;
            int last=int(p.colors.size());
            for(int u:{v,w}) {
                int same=0;
                for(int l=0;l<t.n;++l) if(t.col[l]==t.col[u]) ++same;
                if(same>1) f.col[u]=++last;
                f.must.set(f.col[u]);
                f.fixed.set(u);
            }
            if(f.reject(1+2*m+k+k/2-2,4)) throw logic_error("lost a certified club");
        }
    }
    Graph g(12);
    for(auto [u,v]: vector<pair<int,int>>{{0,4},{0,6},{0,7},{0,10},{1,5},{1,6},{1,9},
        {2,5},{2,7},{3,8},{3,10},{3,11},{4,8},{4,10},{4,11},{5,10},{6,8},{7,8},{7,9},
        {8,10},{8,11},{9,10},{9,11},{10,11}}) g.edge(u,v);
    Probe p(g,0,2);
    auto t=setup<64>(p);
    if(p.colors.size()!=9 || p.pack(true)!=8 || exact(g,2)[0]!=8 ||
       bound(t,10,0)!=9 || bound(t,10,1)!=8) throw logic_error("overlap certificate mismatch");
    cout<<"overlap and 65 multi-fixed checks passed\n";
}
void self_test() {
    structured();
    int tests=0,cuts=0;
    for(int n=1;n<=5;++n) for(int b=0;b<(1<<(n*(n-1)/2));++b) {
        Graph g(n); int e=0;
        for(int i=0;i<n;++i) for(int j=0;j<i;++j,++e) if((b>>e)&1) g.edge(i,j);
        check_graph(g,tests,cuts);
    }
    mt19937 gen(20261218);
    for(int z=0;z<600;++z) {
        Graph g(6+z%5);
        for(int i=0;i<int(g.adj.size());++i) for(int j=0;j<i;++j)
            if(int(gen()%100)<10+10*((z/5)%9)) g.edge(i,j);
        check_graph(g,tests,cuts);
    }
    cout<<"oracle checks "<<tests<<", strict improvements "<<cuts<<"\n";
}
int main(int argc,char **argv) {
    if(argc==1) {self_test();return 0;}
    cout<<"graph,k,root,ds,peel,split1,split2,split4,domain4,previous,project0,project4\n";
    for(int i=1;i<argc;++i) {
        string file=argv[i];
        Graph g=read(file);
        for(int k:{2,3,4}) for(int r=0;r<int(g.adj.size());++r) {
            Probe p(g,r,k);
            auto t=setup<256>(p);
            int q=p.colors.size()+1;
            cout<<file.substr(file.find_last_of('/')+1)<<','<<k<<','<<r+1<<','<<q;
            for(int d:{0,1,2,4}) {
                q=bound(t,q,d);
                cout<<','<<q;
            }
            t.subdivide=true;
            int domain=bound(t,q,4);
            auto z=setup<256,true>(p);
            int old=add_proofs(p,z);
            int proj=bound(z,p.colors.size()+1,0);
            z.subdivide=true;
            int res=bound(z,proj,4);
            if(proj>old) throw logic_error("projection weakened baseline");
            cout<<','<<domain<<','<<old<<','<<proj<<','<<res<<'\n';
        }
    }
}
