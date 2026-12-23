// Sparse, exact-safe global preprocessing for unweighted maximum k-club.
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>
using namespace std;
using U64 = uint64_t;
using Marks = vector<unsigned char>;
using Clock=chrono::steady_clock;
double elapsed(Clock::time_point t) {return chrono::duration<double>(Clock::now()-t).count();}
struct CSR {
    int n;
    vector<int> pos,to;
    int deg(int u) const {return pos[u+1]-pos[u];}
    int m() const {return int(to.size()/2);}
    int hub() const {
        int h=0;
        for(int i=1;i<n;++i) if(deg(i)>deg(h)) h=i;
        return h;
    }
    void filter(const Marks &keep){
        vector<int> id(n,-1);
        int cnt=0;
        for(int i=0;i<n;++i)if(keep[i]) id[i]=cnt++;
        int p=0;
        for(int i=0;i<n;++i) if(keep[i]){
            int start=pos[i],end=pos[i+1];
            pos[id[i]]=p;
            for(int j=start;j<end;++j) if(keep[to[j]]) to[p++]=id[to[j]];
        }
        n=cnt;
        pos[n]=p; pos.resize(n+1); to.resize(p);
        if(to.size()<to.capacity()/3) to.shrink_to_fit();
        if(pos.size()<pos.capacity()/3) pos.shrink_to_fit();
    }
    void write(const string &path) const {
        ofstream out(path);
        out<<"p edge "<<n<<" "<<m()<<'\n';
        for(int u=0;u<n;u++)for(int i=pos[u];i<pos[u+1];i++) if(to[i]>u)
            out<<"e "<<u+1<<" "<<to[i]+1<<'\n';
        out.close();
        if(!out) throw runtime_error("cannot write residual");
    }
};
#define NEIGH(v,u) for(int j_##v=g.pos[u],v=0; j_##v<g.pos[(u)+1] && ((v=g.to[j_##v]),true); ++j_##v)
void require(bool ok,const char *msg){ if(!ok)throw runtime_error(msg); }
struct Line {
    const char *p,*end;
    void ws(){while(p!=end && (*p==' '||*p=='\t'||*p=='\r'))++p;}
    int number(){
        ws();int result;
        auto z=from_chars(p,end,result);
        require(z.ec==errc()&&result>=0,"expected nonnegative integer");
        p=z.ptr;
        return result;
    }
    void finish(){ws();require(p==end,"unexpected field");}
};
CSR read_graph(const string &file){
    CSR g{};
    ifstream in(file);
    require(bool(in),"cannot open graph");
    string row;
    int records=-1;
    bool dimacs=false,zero=false;
    while(getline(in,row)){
        Line l{row.data(),row.data()+row.size()}; l.ws();
        if(l.p==l.end||*l.p=='c')continue;
        if(*l.p=='p'){
            dimacs=true;++l.p;l.ws();
            require(l.end-l.p>=4 && !memcmp(l.p,"edge",4),"expected p edge");
            l.p+=4;
        }
        g.n=l.number();records=l.number();l.finish();break;
    }
    require(g.n>0 && g.n<1000000000 && records>=0 && records<=1000000000,"bad graph header");
    auto start=in.tellg();
    g.pos.assign(g.n+2,0);
    for(int pass=0;pass<2;++pass){
        int seen=0;
        if(pass){
            in.clear(); in.seekg(start);
            partial_sum(g.pos.begin(),g.pos.end(),g.pos.begin());
            g.to.resize(g.pos.back());
        }
        while(getline(in,row)){
            Line l{row.data(),row.data()+row.size()};l.ws();
            if(l.p==l.end||*l.p=='c') continue;
            if(dimacs){require(*l.p=='e',"expected e");++l.p;}
            int a=l.number(),b=l.number(); l.finish();
            require(++seen<=records && max(a,b)<=g.n && (!dimacs||min(a,b)>0),"invalid edge");
            if(min(a,b)==0)zero=true;
            if(!pass){
                if(a!=b){++g.pos[a+1];++g.pos[b+1];}
            }else{
                if(!zero){--a;--b;}
                require(min(a,b)>=0 && max(a,b)<g.n,"invalid vertex");
                if(a==b)continue;
                int shift=zero?0:1;
                g.to[g.pos[a+shift]++]=b;
                g.to[g.pos[b+shift]++]=a;
            }
        }
        require(seen==records,"edge count mismatch");
        if(pass==0 && zero)require(g.pos.back()==0,"mixed ID ranges");
    }
    if(zero) for(int i=g.n;i>0;--i)g.pos[i]=g.pos[i-1];
    g.pos[0]=0;g.pos.resize(g.n+1);
    int p=0;
    for(int i=0;i<g.n;++i){
        int begin=g.pos[i],end=g.pos[i+1];g.pos[i]=p;
        if(!is_sorted(g.to.begin()+begin,g.to.begin()+end))sort(g.to.begin()+begin,g.to.begin()+end);
        for(int j=begin;j<end;++j)
            if(j==begin || g.to[j]!=g.to[j-1])g.to[p++]=g.to[j];
    }
    g.pos[g.n]=p;g.to.resize(p);
    return g;
}
int lower(const CSR &g,int k){
    int h=g.hub(),lb=g.deg(h)+1;
    if(k==2)return lb;
    Marks seen(g.n);seen[h]=1;
    NEIGH(v,h) seen[v]=1;
    int best=lb;
    NEIGH(v,h){
        int add=0;
        NEIGH(w,v) if(!seen[w]){
            ++add;
            if(k==4)seen[w]=1;
        }
        if(k==4)best+=add;
        else best=max(best,lb+add);
    }
    return best;
}
// Counts non-backtracking walks of length 0..k ending at marked vertices.
vector<U64> walks(const CSR &g,int k,const Marks *inside=nullptr){
    vector<U64> a(g.n),b(g.n);
    for(int u=0;u<g.n;++u){
        a[u]=inside?(*inside)[u]:1;
        if(!inside)b[u]=g.deg(u)+1;
        else {
            b[u]=a[u];
            NEIGH(v,u)b[u]+=(*inside)[v];
        }
    }
    for(int i=2;i<=k;++i){
        for(int u=0;u<g.n;++u){
            U64 s=0;
            NEIGH(v,u)s+=b[v];
            a[u]=g.deg(u)?s-U64(g.deg(u)-1)*a[u]:a[u];
        }
        a.swap(b);
    }
    return b;
}
// Exact threshold test for max_P (min_P a + min_P o) when T=N[h].
// On T the inside cap is |T| (k>=2), so a path may stop at its first
// outside vertex x. Its inside bottleneck a(x) never changes on T.
// Only the largest feasible a(x) can help when extending a path.
void coupled_capacity(const CSR &g,int h,int k,int lb,const Marks &T,
                      vector<U64> &score,vector<U64> &outside,Marks &keep){
    const int block=g.deg(h)+1;
    for(int u=0;u<g.n;++u){
        const U64 in=min<U64>(block,outside[u]);
        outside[u]=min<U64>(g.n-block,score[u]-outside[u]);
        // Encode a(x)+1 so zero can represent no feasible path.
        score[u]=!T[u] && in+outside[u]>U64(lb) ? in+1 : 0;
        keep[u]=score[u]!=0;
    }
    vector<int> next(block);
    auto vertex=[&](int i){return i==0?h:g.to[g.pos[h]+i-1];};
    for(int step=0;step<k;++step){
        bool changed=false;
        for(int i=0;i<block;++i){
            int u=vertex(i);
            U64 best=score[u];
            NEIGH(v,u) best=max(best,score[v]);
            next[i]=best+outside[u]>U64(lb)+1?int(best):0;
            changed|=U64(next[i])!=score[u];
        }
        if(!changed)break;
        for(int i=0;i<block;++i){
            int u=vertex(i);
            score[u]=next[i];
            keep[u]=next[i]!=0;
        }
    }
}

// Historical independent maxima and endpoint-only controls.
void independent_capacity(const CSR &g,int h,int k,int lb,const Marks &T,
                          vector<U64> &all,vector<U64> &w,Marks &keep,bool path){
    // Reuse both walk buffers for synchronous (A,O) states. Each
    // coordinate fits in 32 bits after capping by its block size.
    struct Cap { uint32_t in,out; };
    auto pack=[](Cap c){return (U64(c.in)<<32)|c.out;};
    auto unpack=[](U64 v){return Cap{uint32_t(v>>32),uint32_t(v)};};
    vector<Cap> cap(g.n);
    const int block=g.deg(h)+1;
    for(int u=0;u<g.n;++u){
        // Subtract before capping. Q consists of eligible outside points.
        cap[u]={uint32_t(min<U64>(block,w[u])),
                uint32_t(min<U64>(g.n-block,all[u]-w[u]))};
        bool source=!T[u] && all[u]>U64(lb);
        all[u]=source?pack(cap[u]):0;
    }
    for(int hop=0;hop<k;++hop){
        for(int u=0;u<g.n;++u){
            Cap m=unpack(all[u]);
            // Closed neighborhoods keep saturated states fixed.
            if(!path || all[u]!=pack(cap[u])){
                NEIGH(v,u){
                    Cap t=unpack(all[v]);
                    m.in=max(m.in,t.in);
                    m.out=max(m.out,t.out);
                }
                if(path){
                    m.in=min(m.in,cap[u].in);
                    m.out=min(m.out,cap[u].out);
                }
            }
            w[u]=pack(m);
        }
        all.swap(w);
    }
    for(int u=0;u<g.n;++u){
        Cap m=unpack(all[u]);
        // Mode 6 retains the original endpoint-only ablation.
        keep[u]=(path?m.in+m.out:min(m.in,cap[u].in)+cap[u].out)>uint32_t(lb);
    }
}
// An improving club must include a vertex outside the marked block.
// Such a vertex must be reachable from every member of the club.
int peel(CSR &g,int k,int lb,bool capacity,bool path=true,bool coupled=true){
    auto all=walks(g,k);
    Marks keep(g.n);
    if(capacity){
        int h=g.hub();
        Marks T(g.n);
        T[h]=1;
        NEIGH(v,h) T[v]=1;
        auto w=walks(g,k,&T);
        if(path && coupled) coupled_capacity(g,h,k,lb,T,all,w,keep);
        else independent_capacity(g,h,k,lb,T,all,w,keep,path);
    }else{
        for(int u=0;u<g.n;u++) keep[u]=all[u]>U64(lb);
    }
    int old=g.n;
    if(find(keep.begin(),keep.end(),0)!=keep.end())g.filter(keep);
    return old-g.n;
}
#include "local.hpp"
int main(int argc,char **argv) try {
    require(argc==4 || argc==5,"sparse GRAPH k MODE [residual]");
    auto parse=[](const string &s){
        size_t used; int x=stoi(s,&used);
        require(used==s.size(),"expected integer");return x;
    };
    int k=parse(argv[2]),mode=parse(argv[3]);
    require(k>=2 && k<=4 && mode>=0 && mode<=7,"expected k=2..4, mode=0..7");
    const bool coupled=mode!=7;
    if(mode==7)mode=4; // Full pipeline with the old independent capacities.
    auto t=Clock::now();
    CSR g=read_graph(argv[1]);
    double io=elapsed(t);t=Clock::now();
    int n=g.n,m=g.m(),lb=lower(g,k),rounds=0,extra=0;
    while(g.n>lb && rounds<24){
        ++rounds;
        if(peel(g,k,lb,false)==0){
            if(!mode || mode==5)break;
            int d=peel(g,k,lb,true,mode!=6,coupled);extra+=d;
            if(!d)break;
        }
    }
    double cheap=elapsed(t);
    int before=g.n,drop1=0,drop2=0;
    if(mode>=2 && mode<=5)drop1=sparse_pass(g,k,lb,200000000,false);
    double exact=elapsed(t)-cheap;
    if(mode>=3 && mode<=5 && (mode==3 || (g.n<=20000 && g.m()<=200000 && drop1>0)))
        drop2=sparse_pass(g,k,lb,mode==3?200000000:20000000,true);
    double pre=elapsed(t);
    if(argc>4 && g.n>lb){
        require(!filesystem::exists(argv[4]),"residual output already exists");
        g.write(argv[4]);
    }
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    cout<<n<<','<<m<<','<<lb<<','<<rounds<<','<<extra<<','<<g.n<<','<<g.m()<<','<<io<<','<<pre<<','<<ru.ru_maxrss<<','<<before<<','<<drop1<<','<<drop2<<','<<cheap<<','<<exact<<'\n';
    return 0;
} catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
