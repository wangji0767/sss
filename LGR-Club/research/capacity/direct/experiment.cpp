#include "direct.hpp"
#include <iostream>
#include <fstream>
#include <random>
#include <numeric>
using namespace std;
using namespace direct;
Rows read_edges(const string &file){
    ifstream in(file);
    int n,m;
    if(!(in>>n>>m)||n<1||n>N||m<0) throw runtime_error("expected n m, n<=256");
    Rows g(n);
    for(int j=0;j<m;++j){
        int a,b;
        if(!(in>>a>>b)||min(a,b)<1||max(a,b)>n) throw runtime_error("expected 1-based edges");
        if(a!=b){g[a-1].set(b-1);g[b-1].set(a-1);}
    }
    return g;
}
int main(int argc,char **argv){
    cout<<"graph,k,root,n,size,cap,saving,ub,pack,blocks,lift_n,lift_b,lift_ub,lift_pack,reverse\n";
    for(int i=1;i<argc;++i){
        string file=argv[i];
        auto g=read_edges(file);
        for(int k:{2,3,4}) for(int f=0;f<int(g.size());++f){
            Root r(g,f,k);
            auto chain=r.chain(r.U);
            Block best=chain.empty()? Block{r.U,size(r.U)}:chain.back();
            Bits rest=r.U;
            int saved=0,blocks=0;
            while(!chain.empty()){
                Block b=chain.back();
                ++blocks;
                saved+=b.saving();
                rest&=~b.T;
                chain=r.chain(rest);
            }
            Block lifted=best;
            rest=r.U;
            int more=0;
            while(rest.any()){
                auto c=r.chain(rest);
                if(c.empty()) break;
                Block t=c.back();
                Block l=r.grow(rest,t.cap,t.T);
                if(rest==r.U) lifted=l;
                more+=l.saving();
                rest&=~l.T;
            }
            cout<<file.substr(file.find_last_of('/')+1)<<','<<k<<','<<f+1<<','<<size(r.A)
                <<','<<size(best.T)<<','<<best.cap<<','<<best.saving()<<','<<size(r.A)-best.saving()
                <<','<<size(r.A)-saved<<','<<blocks<<','<<size(lifted.T)<<','<<lifted.cap<<','<<size(r.A)-lifted.saving()<<','<<size(r.A)-more<<','<<1+r.reverse(r.U)<<'\n';
        }
    }
    return 0;
}
