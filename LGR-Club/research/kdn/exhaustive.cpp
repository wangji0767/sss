// By relabeling any deleted vertex to zero, testing all labeled graphs
// covers every single deletion on six vertices. APSP oracle is independent.
#include "../../src/KDN.hpp"
#include <iostream>
void check_time() {}
void check_mb() {}
void check_mb_alloc(long long) {}

int main() {
    constexpr int n=6;
    KDN::KDN idx;
    size_t checks=0;
    for (unsigned mask=0; mask<(1u<<(n*(n-1)/2)); ++mask) {
        std::vector<std::vector<int>> g(n);
        int d[n][n];
        int b=0;
        for (int v=0;v<n;++v) {
            d[v][v]=0;
            for(int u=0;u<v;++u) {
                const bool edge=(mask >> b++) & 1;
                if(edge) {g[u].push_back(v); g[v].push_back(u);}
                d[u][v]=d[v][u]=edge ? 1 : 99;
            }
        }
        for(int r=1;r<n;++r)
            for(int u=1;u<n;++u)
                for(int v=1;v<n;++v)
                    d[u][v]=std::min(d[u][v],d[u][r]+d[r][v]);
        for(int k=3;k<=6;++k) {
            idx.init(n,k,g,false);
            idx.delete_vertex(0);
            for(int u=1;u<n;++u) {
                std::vector<int> expected(k+1);
                for(int v=1;v<n;++v)
                    if(v!=u && d[u][v]<=k) {
                        ++expected[0]; ++expected[d[u][v]];
                    }
                if (idx.get_layer(u,k)!=expected || idx.get_current_size(u)!=1+expected[0]) {
                    std::cerr << "graph="<<mask<<" k="<<k<<" vertex="<<u<<'\n';
                    return 1;
                }
                ++checks;
            }
        }
    }
    std::cout << checks << " profiles match Floyd-Warshall\n";
}
