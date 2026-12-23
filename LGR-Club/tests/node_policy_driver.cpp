// Exercise deep search independently of the preprocessing heuristic bound.
#define main production_main
#include "../src/main.cpp"
#undef main
int main(int argc, char** argv) {
    Graph g = Parse(argc, argv);
    Params.enable_stage1 = Params.enable_stage2 = false;
    Params.quiet = false;
    ALL_TIME.set_time_limit_s(Params.time);
    g = Init(g);
    best_sz = g.V ? 1 : 0; // Valid trivial bound; deliberately force branching.
    for (int root = 0; root < g.V; ++root) {
        Graph sub; sub.init(g.V);
        auto remap = [&](int u) { return u == root ? 0 : (u == 0 ? root : u); };
        for (auto e : g.edges) sub.add_edge(remap(e.first), remap(e.second));
        ctx.bitkdn.init(sub.V, Params.k, sub.adj);
        Set F(sub.V), U(sub.V);
        for (int u = 0; u < sub.V; ++u) U.add(u);
        Search({0, 1}, F, U);
        // Search must restore all graph/set state before the next root.
        assert(F.size() == 0 && U.size() == sub.V);
        for (int u = 0; u < sub.V; ++u) {
            assert(ctx.bitkdn.is_active(u));
            assert(ctx.inq[u] == 0);
        }
        assert(ctx.bitkdn.validate_current_sizes(sub.V));
        for (int source = 0; source < sub.V; ++source) {
            std::vector<int> d(sub.V, -1), q{source}; d[source] = 0;
            for (size_t i = 0; i < q.size(); ++i)
                for (int v : sub.adj[q[i]]) if (d[v] < 0) {
                    d[v] = d[q[i]] + 1; q.push_back(v);
                }
            for (int v = 0; v < sub.V; ++v) {
                const int expected = d[v] < 0 || d[v] > Params.k ? Params.k + 1 : d[v];
                assert(ctx.bitkdn.get_distance(source, v) == expected);
            }
        }
    }
    std::cout << "ANS:" << best_sz << "\nOUT:accept\n";
    std::cout << "BNBCRITICAL:stops=" << BNB_POLICY_STATS.stops
              << ",forced_distance_deleted=" << BNB_POLICY_STATS.forced_distance_deleted << '\n';
}
