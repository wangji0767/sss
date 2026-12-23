#define main experiment_main
#include "experiment.cpp"
#undef main
int main(int argc,char **argv){
    if(argc<5) return 1;
    Rows g=read_edges(argv[1]);
    int f=stoi(argv[2])-1,k=stoi(argv[3]);
    Root r(g,f,k);
    for(int i=4;i<argc;++i){
        int b=stoi(argv[i]);
        auto block=r.grow(r.U,b,{},true);
        int cap=r.reverse(block.T);
        if(cap>b) throw logic_error("invalid");
        cout<<argv[1]<<' '<<f+1<<' '<<k<<' '<<b<<' '<<size(block.T)<<' '<<cap;
        for(int u=0;u<int(g.size());++u) if(block.T[u]) cout<<' '<<u+1;
        cout<<endl;
    }
}
