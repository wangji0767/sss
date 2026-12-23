#define main sparse_main
#include "sparse.cpp"
#undef main
#include <random>
#include <cassert>
#include <cstdio>
using namespace std;
CSR make(const vector<int>& edges){
    CSR g{};g.n=edges.size();
    for(int mask:edges){
        g.pos.push_back(g.to.size());
        for(int j=0;j<g.n;++j)if((1<<j)&mask)g.to.push_back(j);
    }
    g.pos.push_back(g.to.size());
    return g;
}
int opt(const CSR&g,int k){
    int best=0;
    for(int mask=1;mask<(1<<g.n);++mask){
        if(__builtin_popcount(mask)<=best)continue;
        int ok=1;
        for(int u=0;u<g.n && ok;++u)if((mask>>u)&1){
            int reach=1<<u;
            for(int h=0;h<k;++h){
                int tmp=reach;
                for(int i=0;i<g.n;++i)if((tmp>>i)&1){
                    NEIGH(v,i)reach|=(1<<v)&mask;
                }
            }
            if(reach!=mask)ok=0;
        }
        if(ok)best=__builtin_popcount(mask);
    }
    return best;
}
U64 paths(const CSR&g,const Marks&T,int u,int prev,int depth){
    U64 result=T[u];
    if(depth){
        NEIGH(v,u) if(v!=prev)result+=paths(g,T,v,u,depth-1);
    }
    return result;
}
// Independent reference. Enumerate all walks of length at most k from
// each root to Q and compare independent maxima and the best same-path sum.
Marks reference(const CSR &g,int k,int lb,bool dual,bool coupled=false){
    Marks T(g.n),outside(g.n),source(g.n),keep(g.n);
    int h=g.hub(),block=g.deg(h)+1;
    T[h]=1;
    NEIGH(v,h)T[v]=1;
    for(int i=0;i<g.n;++i)outside[i]=!T[i];
    vector<int> a(g.n),o(g.n);
    for(int i=0;i<g.n;++i){
        int in=paths(g,T,i,-1,k),out=paths(g,outside,i,-1,k);
        source[i]=outside[i] && in+out>lb;
        a[i]=min(block,in);
        o[i]=min(g.n-block,out);
    }
    for(int root=0;root<g.n;++root){
        int A=0,O=0,total=0;
        auto visit=[&](auto &&self,int u,int depth,int in,int out)->void{
            in=min(in,a[u]); out=min(out,o[u]);
            if(source[u]){A=max(A,in);O=max(O,out);total=max(total,in+out);return;}
            if(depth) { NEIGH(v,u)self(self,v,depth-1,in,out); }
        };
        visit(visit,root,k,block,g.n-block);
        keep[root]=(coupled?total:A+(dual?O:o[root]))>lb;
    }
    return keep;
}
int checked=0,caps=0,local=0,thresholds=0;
void check(const vector<int>&edges,mt19937 &rng){
    auto original=make(edges);
    Marks T(original.n);
    for(auto &x:T)x=rng()%2;
    for(int k:{2,3,4}){
        auto counts=walks(original,k,&T);
        for(int u=0;u<original.n;++u)assert(counts[u]==paths(original,T,u,-1,k));
        int expected=opt(original,k);
        int lb=lower(original,k);
        assert(lb<=expected);
        const auto &g=original;
        const int h=g.hub();
        Marks block(g.n);
        block[h]=1;
        NEIGH(v,h)block[v]=1;
        for(int L=g.deg(h)+1;L<=g.n;++L){
            auto all=walks(g,k),in=walks(g,k,&block);
            Marks keep(g.n);
            coupled_capacity(g,h,k,L,block,all,in,keep);
            assert(keep==reference(g,k,L,true,true));
            ++thresholds;
        }
        for(int variant=0;variant<4;++variant){
            auto g=original;
            // Directly exercise each filter, including budget exhaustion.
            if(variant==0){
                auto expected_graph=g;
                auto keep=reference(g,k,lb,true,true),old=reference(g,k,lb,true);
                auto baseline=g,expected_dual=g;
                expected_dual.filter(old);
                peel(baseline,k,lb,true,true,false);
                assert(baseline.pos==expected_dual.pos && baseline.to==expected_dual.to);
                for(int i=0;i<g.n;++i)assert(!keep[i] || old[i]);
                expected_graph.filter(keep);
                caps+=peel(g,k,lb,true);
                assert(g.pos==expected_graph.pos && g.to==expected_graph.to);
            }
            if(variant==1)local+=sparse_pass(g,k,lb,10000000,true);
            if(variant==2)sparse_pass(g,k,lb,rng()%90,rng()%2);
            if(variant==3){
                for(int i=0;i<24 && g.n>lb;++i){
                    if(!peel(g,k,lb,false)&&!peel(g,k,lb,true)) break;
                }
                sparse_pass(g,k,lb,1000000,false);
                sparse_pass(g,k,lb,1000000,true);
            }
            assert(max(lb,opt(g,k))==expected);
            ++checked;
        }
    }
}
void dual_witness(){
    vector<int> e(13);
    auto edge=[&](int x,int y){e[x]|=1<<y;e[y]|=1<<x;};
    for(int x=1;x<=6;++x)edge(0,x);
    for(int x=2;x<=5;++x){edge(1,x);edge(6,x);edge(x,x+5);}
    edge(6,11);
    for(int x=7;x<=11;++x)edge(12,x);
    auto g=make(e);
    assert(g.hub()==0 && opt(g,2)==7);
    assert(peel(g,2,7,false)==0);
    // At vertex 1, A2=4 and o=4, but O2=3.
    assert(reference(g,2,7,false)==Marks(13,1));
    auto dual=g;
    assert(peel(dual,2,7,true,true,false)==1);
    assert(peel(g,2,7,true)==1);
    auto expected=make(e);
    Marks keep(13,1);keep[1]=0;expected.filter(keep);
    assert(g.pos==expected.pos && g.to==expected.to);
}
void coupled_witness(){
    // From 1, paths via 4 have bottlenecks (2,3) and the path via
    // 5 has (3,2). The independent sum 6 is unattainable on one path.
    auto g=make({144,312,144,258,7,322,160,69,42});
    assert(g.hub()==1 && lower(g,2)==5 && opt(g,2)==5);
    assert(peel(g,2,5,false)==0);
    auto dual=reference(g,2,5,true),joint=reference(g,2,5,true,true);
    assert(dual[1] && !joint[1]);
    dual[1]=0;
    assert(dual==joint);
    auto expected=g;
    expected.filter(joint);
    assert(peel(g,2,5,true)==4);
    assert(g.pos==expected.pos && g.to==expected.to);
}
int main(){
    coupled_witness();
    dual_witness();
    mt19937 rng(5817);
    for(int n=1;n<=5;n++) for(int b=0;b<(1<<(n*(n-1)/2));b++){
        vector<int> e(n);
        int idx=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++) if((b>>idx++)&1){
            e[i]|=1<<j;e[j]|=1<<i;
        }
        check(e,rng);
    }
    for(int z=0;z<240;z++){
        int n=6+z%6;
        vector<int> e(n);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++) if(int(rng()%100)<10+(z/6)%8*10){
            e[i]|=1<<j;e[j]|=1<<i;
        }
        check(e,rng);
    }
    cout<<thresholds<<" coupled thresholds checked against path enumeration\n";
    cout<<checked<<" oracle comparisons; "<<caps<<" capacity and "<<local<<" conditional deletions\n";
}
