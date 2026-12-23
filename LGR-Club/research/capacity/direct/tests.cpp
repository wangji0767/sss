#include "direct.hpp"
#include <iostream>
#include <random>
using namespace std;
using namespace direct;
static int cases=0, subsets=0, constructions=0;
void require(bool ok){ if(!ok) throw logic_error("certification failed"); }
void link(Rows &g,int u,int v){g[u].set(v);g[v].set(u);}
bool feasible(const Rows&g,int mask,int k){
    int n=g.size(),d[12][12];
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) d[i][j]= i==j?0:g[i][j]?1:999;
    for(int t=0;t<n;++t) if(mask>>t&1)
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) d[i][j]=min(d[i][j],d[i][t]+d[t][j]);
    for(int i=0;i<n;++i) if(mask>>i&1) for(int j=0;j<n;++j)
        if((mask>>j&1)&&d[i][j]>k)return false;
    return true;
}
void check(const Rows&g,int f,int k){
    Root r(g,f,k);
    int u=r.U.to_ulong(),n=g.size();
    vector<int> clubs;
    for(int m=1;m<(1<<n);++m) if((m>>f&1) && feasible(g,m,k)) clubs.push_back(m);
    vector<Bits> largest(n);
    vector<int> ranks(1<<n,-1);
    for(int t=u;;t=(t-1)&u){
        Bits T(t);
        int exact=0;
        for(int s:clubs) exact=max(exact,__builtin_popcount(s&t));
        int a=r.capacity(T),b=r.reverse(T);
        require(exact<=b && b<=a);
        ranks[t]=b;
        for(int d=1;d<=size(T)-a;++d) largest[d]|=T;
        ++subsets;
        if(!t)break;
    }
    for(int t=u;;t=(t-1)&u){
        for(int x=0;x<n;++x) if(t>>x&1) require(ranks[t]>=ranks[t^(1<<x)]);
        if(!t) break;
    }
    for(int d=1;d<=size(r.U);++d) {
        Bits M=r.largest(r.U,d);
        require(M==largest[d] && (M.none() || r.capacity(M)<=size(M)-d));
        auto z=r.grow(r.U,d,{},true);
        require(ranks[z.T.to_ulong()]<=d);
        for(int x=0;x<n;++x) if(r.U[x]&&!z.T[x]) require(ranks[(z.T|single(x)).to_ulong()]>d);
        ++constructions;
    }
    ++cases;
}
void families(){
    int count=0;
    for(int k=2;k<=6;++k) for(int b=2;b<=10;++b) {
        int t=b+1;
        Rows g(1+t*k);
        Bits T;
        for(int i=0;i<t;i++){
            int y=0;
            for(int h=0;h<k-1;++h){
                int x=t+1+i*(k-1)+h;
                link(g,y,x); y=x;
            }
            for(int j=0;j<t;++j) if(j!=i) link(g,y,j+1);
            T.set(i+1);
        }
        Root r(g,0,k);
        require(r.largest(T,1)==T && r.capacity(T)==b && r.reverse(T)==b);
        for(int i=0;i<t;++i) {
            Bits S=(T|single(0))&~single(i+1);
            for(int h=0;h<k-1;++h) S.set(t+1+i*(k-1)+h);
            for(int x=0;x<int(g.size());++x) if(S[x]) require(expand(g,single(x),S,k)==S);
        }
        ++count;
    }
    for(int b=2;b<=10;++b) for(int m:{b,b+3}){
        int t=b+1;
        Rows g(1+t+t*m);
        for(int i=0;i<t;++i){
            link(g,0,i+1);
            for(int j=0;j<t;++j) if(j!=i)
                for(int z=0;z<m;++z)link(g,i+1,1+t+j*m+z);
        }
        Root r(g,0,2);
        require(r.reverse(r.U)==b*m+1);
        ++count;
    }
    cout<<"structured families "<<count<<"\n";
}
int main(){
    families();
    for(int n=1;n<=5;++n) for(int mask=0;mask<(1<<(n*(n-1)/2));++mask){
        Rows g(n); int p=0;
        for(int i=0;i<n;i++) for(int j=0;j<i;j++) if(mask>>p++&1) link(g,i,j);
        for(int k:{2,3,4}) for(int f=0;f<n;f++)check(g,f,k);
    }
    mt19937 rng(981265);
    for(int j=0;j<120;++j){
        int n=6+j%5;Rows g(n);
        for(int x=0;x<n;++x) for(int y=0;y<x;y++) if(int(rng()%100)<15+(j/5)%8*10)link(g,x,y);
        for(int k:{2,3,4}) check(g,rng()%n,k);
    }
    cout<<cases<<" rooted cases, "<<subsets<<" subsets, "<<constructions<<" prescribed capacities OK\n";
}
