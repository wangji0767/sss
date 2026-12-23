// Include the generated instrumented header with -include (see build.py).
#include <iostream>
void check_time() {}
void check_mb() {}
void check_mb_alloc(long long) {}

int main() {
    const int m=128;
    std::vector<std::vector<int>> g(2*m+3);
    auto link=[&](int a,int b){g[a].push_back(b); g[b].push_back(a);};
    link(0,1); link(0,2);
    for(int r=0;r<m;++r) {link(1,3+r); link(2,3+m+r);}
    for(int k=3;k<=6;++k) {
        for(const char* mode : {"forward","cone"}) {
            setenv("LGR_KDN",mode,1);
            KDN::KDN idx;
            idx.init(g.size(),k,g,false);
            idx.delete_vertex(0);
            for(int v=1;v<int(g.size());++v) assert(idx.get_current_size(v)==m+1);
            const uint64_t expected=2*m*(mode[0]=='c' ? 1 : k-2);
            assert(idx.stats[5]==expected);
            std::cout << k << ',' << mode << ',' << expected << '\n';
        }
    }
}
