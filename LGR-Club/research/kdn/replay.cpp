// Deterministic minimum layer-profile peeling. No search, policy or RSS polling.
#ifndef KDN_EXPERIMENT
#include "../../src/KDN.hpp"
#endif
#include "../../src/Graph.hpp"
#include "../../src/IndexedPriorityQueue.hpp"
#include <chrono>
#include <fstream>

void check_time() {}
void check_mb() {}
void check_mb_alloc(long long) {}

using Clock = std::chrono::steady_clock;
int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const Graph g(argv[1]);
    const int k = std::stoi(argv[2]);
    KDN::KDN idx;
    HEAP::FastIndexedPQ<std::vector<int>> heap;
    heap.init(g.V);
    const auto start = Clock::now();
    idx.init(g.V,k,g.adj,false);
    const auto ready = Clock::now();
    uint64_t digest = 0;
    auto refresh = [&](int v) {
        auto key = idx.get_layer(v,k);
        key.push_back(v);
        heap.push_or_update(v,key);
        // Commutative within a step, independent of neighborhood ordering.
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (auto a : key) h = (h ^ unsigned(a))*1099511628211ULL;
        digest += h;
    };
    for (int v=0;v<g.V;++v) refresh(v);
    double updates = 0;
    while (!heap.empty()) {
        int v = heap.pop();
        digest = (digest ^ unsigned(v))*1099511628211ULL;
        auto before = Clock::now();
        auto affected = idx.get_k_neighbors(v,k);
        idx.delete_vertex(v);
        updates += std::chrono::duration<double>(Clock::now()-before).count();
        for (int a : affected) refresh(a);
    }
    double init = std::chrono::duration<double>(ready-start).count();
    // VmHWM is per executable. getrusage can include the Python launcher.
    std::ifstream status("/proc/self/status");
    long rss = -1;
    for (std::string field; status >> field; ) {
        if (field == "VmHWM:") { status >> rss; break; }
        std::getline(status,field);
    }
    if (rss < 0) return 3;
    std::cout << g.V << ',' << g.E << ',' << digest << ',' << init << ',' << updates
              << ',' << rss;
#ifdef KDN_STATS
    for (auto count : idx.stats) std::cout << ',' << count;
#endif
    std::cout << '\n';
}
