#include "../../src/AnchorBound.hpp"
#include "../../src/StreamingBound.hpp"
#include <iostream>
#include <numeric>
#include <random>
using namespace std;
void check_time() {}
using Rows=vector<vector<int>>;
using List=vector<int>;
void edge(Rows& g,int x,int y){g[x].push_back(y);g[y].push_back(x);}
int vertex(Rows& g){g.emplace_back();return int(g.size())-1;}

// Optional types have IDs below p*b. All other vertices form the backbone.
Rows family(int p,int b,int k){
    int types=p*b,s=k/2;
    Rows g(types);
    auto arm=[&](int x,int z){
        for(int i=1;i<s;++i){int t=vertex(g);edge(g,z,t);z=t;}
        edge(g,z,x);
    };
    if(k%2){
        int center=vertex(g);
        List hubs;
        for(int x=0;x<types;++x){
            int h=vertex(g);
            edge(g,center,h);
            for(int y=0;y<x;++y) if(x/b!=y/b)edge(g,h,hubs[y]);
            hubs.push_back(h);
            arm(x,h);
        }
    }else{
        List hubs;
        for(int x=0;x<types;++x) for(int y=0;y<(p==1?1:x);++y){
            if(p>1 && x/b==y/b)continue;
            int h=vertex(g);
            for(int t:hubs) edge(g,t,h);
            hubs.push_back(h);
            arm(x,h);
            if(p>1)arm(y,h);
        }
    }
    return g;
}

Rows expand(const Rows& g,const List& weight,List& start){
    start.assign(g.size()+1,0);
    partial_sum(weight.begin(),weight.end(),start.begin()+1);
    Rows h(start.back());
    for(int i=0;i<int(g.size());++i) for(int x=start[i];x<start[i+1];++x){
        for(int y=start[i];y<x;++y)edge(h,x,y);
        for(int j:g[i]) if(j<i)
            for(int y=start[j];y<start[j+1];++y)edge(h,x,y);
    }
    return h;
}

int twins(){
    mt19937 gen(651);
    int count=0;
    for(int trial=0;trial<120;++trial){
        const int n=3+trial%5;
        Rows g(n);
        List w(n),start,f,c,ff,cc;
        for(int i=0;i<n;++i){
            w[i]=1+gen()%3;
            for(int j=0;j<i;++j)if(int(gen()%100)<10+trial%83)edge(g,i,j);
        }
        Rows h=expand(g,w,start);
        for(int i=0;i<n;++i){
            const bool choose=gen()%3==0;
            (choose?f:c).push_back(i);
            for(int j=start[i];j<start[i+1];++j)
                (choose && j==start[i]?ff:cc).push_back(j);
        }
        for(int k:{2,3,4}) for(int t=1;t<=int(h.size())+1;++t){
            AnchorBound a(g,k,f,c,t,w),b(h,k,ff,cc,t);
            for(int r=0;r<=3;++r){
                assert(a.prune(r)==b.prune(r));++count;
            }
        }
    }
    return count;
}

void check(int p,int b,int k,int m,bool compare=false){
    Rows g=family(p,b,k);
    int q=int(g.size())-p*b;
    List f,c,w(g.size(),1);
    for(int x=0;x<int(g.size());++x) {
        (x<p*b?c:f).push_back(x);
        if(x<p*b)w[x]=m;
    }
    for(int r=0;r<=p;++r){
        int expected=q+m*(r+(p-r)*b);
        assert(!AnchorBound(g,k,f,c,expected,w).prune(r));
        assert(AnchorBound(g,k,f,c,expected+1,w).prune(r));
        cout<<k<<','<<p<<','<<b<<','<<m<<','<<q<<','<<r<<','<<expected<<'\n';
    }
    if(!compare)return;
    List starts;
    auto h=expand(g,w,starts);
    int n=h.size();
    f.clear();c.clear();
    for(int x=0;x<n;++x)(x<p*b*m?c:f).push_back(x);
    vector<uint64_t> a(n),d(n),e(n);
    KDN::BatchScratch scratch{a.data(),d.data(),e.data(),size_t(n)};
    StreamingBound relay;
    auto size=[&](int x){return x<p*b*m?n-(b-1)*m:n;};
    bool cut=relay.prune(h,k,f,c,q+p*m,size,scratch);
    assert(!cut);
    cerr<<"StreamingBound passed at L="<<q+p*m<<" on n="<<n<<", compressed U3="<<q+p*m<<'\n';
}

// K_{N,N} plus one low-degree vertex z. For k=2 realize every type
// edge by a distinct mandatory connector, all connectors adjacent.
void order_gap(int b,int m) {
    const int N=2*b+1,z=2*N;
    Rows g(z+1);
    List f,c;
    auto add=[&](int i,int j){
        int a=vertex(g);
        for(int v:f)edge(g,a,v);
        f.push_back(a);
        edge(g,i,a);edge(g,j,a);
    };
    for(int i=0;i<N;++i){
        for(int j=N;j<2*N;++j)add(i,j);
        if(i<b){add(i,z);add(i+N,z);}
    }
    List w(g.size(),1);
    for(int i=0;i<=z;++i){w[i]=m;c.push_back(i);}
    const int q=f.size(), lifted=q+3*m, first=q+(b+2)*m;
    assert(AnchorBound(g,2,f,c,lifted+1,w).prune(2));
    assert(!AnchorBound(g,2,f,c,lifted,w).prune(2));
    f.push_back(z);c.pop_back();
    assert(AnchorBound(g,2,f,c,first+1,w).prune(1));
    assert(!AnchorBound(g,2,f,c,first,w).prune(1));
    cerr<<"b="<<b<<" m="<<m<<" smallest-ball="<<first<<" U2="<<lifted<<'\n';
}

// All terminal pairs occur in actual clubs, yet rank 2 is exact.
void pair_gap(int b) {
    const int q=b*(b-1)/2,m=b*b*b;
    Rows g(b+1);  // 0 is the root. Each terminal represents m true twins.
    for(int i=1;i<=b;++i)for(int j=1;j<i;++j){
        int z=vertex(g);
        edge(g,0,z);edge(g,i,z);edge(g,j,z);
    }
    List c,w(g.size(),1);
    for(int x=1;x<int(g.size());++x){
        c.push_back(x);
        if(x<=b)w[x]=m;
    }
    const int exact=2*m+2,one=1+q+2*m;
    assert(!AnchorBound(g,2,{0},c,one,w).prune(1));
    assert(AnchorBound(g,2,{0},c,one+1,w).prune(1));
    assert(!AnchorBound(g,2,{0},c,exact,w).prune(2));
    assert(AnchorBound(g,2,{0},c,exact+1,w).prune(2));
    cerr<<"groups="<<b<<" pair lower="<<1+b*m<<" U1="<<one<<" U2="<<exact<<'\n';
}

int main(){
    for(int b:{3,5,10,20})pair_gap(b);
    for(int b:{2,3,5,8}) order_gap(b,b*b*b);
    cerr<<twins()<<" weighted vs true-twin comparisons passed\n";
    cout<<"k,parts,types_per_part,multiplicity,backbone,rank,upper\n";
    for(int k:{2,3,4,5}) for(int p:{1,2,3}) for(int b:{2,3}) for(int m:{1,23}) check(p,b,k,m);
    check(4,2,2,1);
    check(3,6,2,60,true);
}
