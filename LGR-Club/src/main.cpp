#include <bits/stdc++.h>
#include <unistd.h>
#include "KDN.hpp"
#include "Timer.hpp"
#include "Graph.hpp"
#include "IndexedPriorityQueue.hpp"
#ifndef LGR_NO_POWER
#include "DSATUR.hpp"
#else
#include "StreamingBound.hpp"
#include "AnchorBound.hpp"
#endif
#include "Set.hpp"
#ifdef LGR_LEGACY_BNB
#include "BitKDN.hpp"
#else
#include "SearchKDN.hpp"
#ifndef LGR_NO_POWER
#include "PivotBound.hpp"
#endif
#endif
#include "LargeKLowerBound.hpp"
using namespace std;

 
struct SolverParams {
    int k = 2;
#ifdef LGR_NO_POWER
    int anchor_depth = -1;
#endif
    double time = 3600;
    double reduction_time = 1000;
    double mem = 30720;
    double large_k_lb_time = 1.0;
    string reduction_policy = "full";
    string critical_model_file;
    string reduction_trace_file;
    bool enable_stage1 = true;
    bool enable_stage2 = true;
#if !defined(LGR_NO_POWER) && !defined(LGR_LEGACY_BNB)
    bool pivot_bound = false;
#endif
    bool bnb_criticalq = false;
    bool preprocess_only = false;
    bool quiet = false;
    string file_name;
} Params;
int best_sz = 0;
Timer ALL_TIME;
ProcessCpuTimer ALGORITHM_CPU_TIME;
bool REDUCTION_TIME_ACTIVE = false;
double REDUCTION_DEADLINE = 0.0;
bool REDUCTION_MUTATION_ACTIVE = false;
bool REDUCTION_TIMEOUT_DEFERRED = false;
bool REDUCTION_KDN_QUERYABLE = false;
int REDUCTION_REPORT_VERTICES = 0;
long long REDUCTION_REPORT_EDGES = 0;
const char* REDUCTION_REPORT_STAGE = "startup";
std::unique_ptr<std::ofstream> REDUCTION_TRACE;
bool REDUCTION_SNAPSHOT_ACTIVE = false;
long long REDUCTION_SNAPSHOT_CHECKED = 0;
long long REDUCTION_SNAPSHOT_DELETED = 0;
long long REDUCTION_SNAPSHOT_FAILED = 0;
long long REDUCTION_SNAPSHOT_QUEUE_REFRESHES = 0;
int REDUCTION_SNAPSHOT_VERTICES = 0;
long long REDUCTION_SNAPSHOT_EDGES = 0;
bool REDUCTION_SNAPSHOT_MODEL_LOADED = false;
double REDUCTION_SNAPSHOT_SECONDS = 0.0;
void print_timeout_reduction_stats();
 
Graph Parse(int argc, char* argv[]) {   
    if (argc < 2) {
        throw std::invalid_argument(
            "usage: mkcb <input_file> [-k <val>] [-time <val>] "
#ifdef LGR_NO_POWER
            "[-anchor-depth <nonnegative integer>] "
#endif
#if !defined(LGR_NO_POWER) && !defined(LGR_LEGACY_BNB)
            "[-pivot-bound] "
#endif
            "[-reduction-time <val>] [-mem <val>] "
            "[-reduction <full|criticalq|drm>] [-critical-model <path>] "
            "[-large-k-lb-time <seconds; 0 disables>] [-preprocess-only] [-quiet]");
    }
    Params.file_name = argv[1];
    if (Params.file_name.empty() || Params.file_name[0] == '-') {
        throw std::invalid_argument("input_file must be provided before options");
    }
    auto require_value = [&](int& i, const std::string& option) -> std::string {
        if (i + 1 >= argc) {
            throw std::invalid_argument(option + " requires a value");
        }
        return argv[++i];
    };
    auto parse_int = [](const std::string& value, const std::string& option) -> int {
        size_t parsed = 0;
        int result = std::stoi(value, &parsed);
        if (parsed != value.size()) throw std::invalid_argument(option + " requires an integer");
        return result;
    };
    auto parse_double = [](const std::string& value, const std::string& option) -> double {
        size_t parsed = 0;
        double result = std::stod(value, &parsed);
        if (parsed != value.size()) throw std::invalid_argument(option + " requires a number");
        return result;
    };
    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-k") {
            Params.k = parse_int(require_value(i, arg), arg);
#ifdef LGR_NO_POWER
        } else if (arg == "-anchor-depth") {
            Params.anchor_depth = parse_int(require_value(i, arg), arg);
            if (Params.anchor_depth < 0)
                throw std::invalid_argument("-anchor-depth must be nonnegative");
#endif
#if !defined(LGR_NO_POWER) && !defined(LGR_LEGACY_BNB)
        } else if (arg == "-pivot-bound") {
            Params.pivot_bound = true;
#endif
        } else if (arg == "-time") {
            Params.time = parse_double(require_value(i, arg), arg);
        } else if (arg == "-reduction-time") {
            Params.reduction_time = parse_double(require_value(i, arg), arg);
        } else if (arg == "-mem") {
            Params.mem = parse_double(require_value(i, arg), arg);
        } else if (arg == "-large-k-lb-time") {
            Params.large_k_lb_time = parse_double(require_value(i, arg), arg);
        } else if (arg == "-reduction") {
            Params.reduction_policy = require_value(i, arg);
        } else if (arg == "-critical-model") {
            Params.critical_model_file = require_value(i, arg);
        } else if (arg == "-critical-trace-file") {
            Params.reduction_trace_file = require_value(i, arg);
        } else if (arg == "-disable-stage1") {
            Params.enable_stage1 = false;
        } else if (arg == "-disable-stage2") {
            Params.enable_stage2 = false;
        } else if (arg == "-bnb-criticalq") {
            Params.bnb_criticalq = true;
        } else if (arg == "-preprocess-only") {
            Params.preprocess_only = true;
        } else if (arg == "-quiet") {
            Params.quiet = true;
        } else {
            throw std::invalid_argument("unknown option: " + arg);
        }
    }
    if (Params.k < 2) throw std::invalid_argument("-k must be at least 2");
    if (!std::isfinite(Params.large_k_lb_time) || Params.large_k_lb_time < 0.0) {
        throw std::invalid_argument("-large-k-lb-time must be a nonnegative finite number");
    }
    if (!std::isfinite(Params.time) || Params.time <= 0.0) {
        throw std::invalid_argument("-time must be a positive finite number");
    }
    if (!std::isfinite(Params.reduction_time) || Params.reduction_time <= 0.0) {
        throw std::invalid_argument("-reduction-time must be a positive finite number");
    }
    if (!std::isfinite(Params.mem) || Params.mem <= 0.0) {
        throw std::invalid_argument("-mem must be a positive finite number");
    }
    if (Params.reduction_policy != "full" && Params.reduction_policy != "criticalq" &&
        Params.reduction_policy != "drm") {
        throw std::invalid_argument("-reduction must be full, criticalq, or drm");
    }
    return Graph(Params.file_name);
}

static long long get_rss_mb() {
    long long rss_pages = 0;
    FILE* fp = std::fopen("/proc/self/statm", "r");
    if (!fp) return -1;
    long long size_pages = 0;
    int ok = std::fscanf(fp, "%lld %lld", &size_pages, &rss_pages);
    std::fclose(fp);
    if (ok != 2) return -1;
    long long page_size = (long long)sysconf(_SC_PAGESIZE);
    if (page_size <= 0) return -1;
    long long bytes = rss_pages * page_size;
    return bytes / (1024LL * 1024LL);   
}
int DROPV = 0, DROPE = 0;
bool is_DROP = false, is_G = false;
KDN::KDN kdn;

int reduction_report_vertices() {
    return REDUCTION_KDN_QUERYABLE ? kdn.get_total_active_count() : REDUCTION_REPORT_VERTICES;
}

long long reduction_report_edges() {
    return REDUCTION_KDN_QUERYABLE ? kdn.get_active_edge_count() : REDUCTION_REPORT_EDGES;
}

void begin_kdn_init_report(const Graph& graph, const char* stage) {
    REDUCTION_KDN_QUERYABLE = false;
    REDUCTION_REPORT_VERTICES = graph.V;
    REDUCTION_REPORT_EDGES = graph.E;
    REDUCTION_REPORT_STAGE = stage;
}

void finish_kdn_init_report(const char* stage) {
    REDUCTION_KDN_QUERYABLE = true;
    REDUCTION_REPORT_VERTICES = kdn.get_total_active_count();
    REDUCTION_REPORT_EDGES = kdn.get_active_edge_count();
    REDUCTION_REPORT_STAGE = stage;
}

void check_time() {
    const double elapsed = ALL_TIME.elapsed_s();
    const bool reduction_timeout = REDUCTION_TIME_ACTIVE && elapsed > REDUCTION_DEADLINE;
    if (elapsed > Params.time || reduction_timeout) {
        if (REDUCTION_MUTATION_ACTIVE) {
            REDUCTION_TIMEOUT_DEFERRED = true;
            return;
        }
        if (Params.quiet) std::cout.clear();
        if (REDUCTION_TRACE && *REDUCTION_TRACE) {
            *REDUCTION_TRACE << "TIMEOUT," << std::setprecision(17) << elapsed << '\n';
            REDUCTION_TRACE->flush();
        }
        std::cout << "GV:" << reduction_report_vertices() << std::endl;
        std::cout << "GE:" << reduction_report_edges() << std::endl;
        print_timeout_reduction_stats();
        std::cout << "TIME:" << std::fixed << std::setprecision(3) << elapsed << std::endl;
        std::cout << "CPU_TIME:" << std::fixed << std::setprecision(6)
                  << ALGORITHM_CPU_TIME.elapsed_s() << std::endl;
        std::cout << "OUT:" << "time_out" << std::endl;
        exit(0);
    }
}
void check_mb() {
    if (get_rss_mb() > Params.mem) {
        if (Params.quiet) std::cout.clear();
        if(is_DROP) {
            std::cout << "GV:" << DROPV << std::endl;
            std::cout << "GE:" << DROPE << std::endl;
        }
        else if(!is_G) {
            std::cout << "GV:" << kdn.get_total_active_count() << std::endl;
            std::cout << "GE:" << kdn.get_active_edge_count() << std::endl;
        }
        std::cout << "CPU_TIME:" << std::fixed << std::setprecision(6)
                  << ALGORITHM_CPU_TIME.elapsed_s() << std::endl;
        std::cout << "OUT:" << "mem_out" << std::endl;
        exit(0);
    }
}

void check_mb_alloc(long long bytes) {
    if (get_rss_mb() + bytes / (1024 * 1024) > Params.mem) {
        if (Params.quiet) std::cout.clear();
        if(is_DROP) {
            std::cout << "GV:" << DROPV << std::endl;
            std::cout << "GE:" << DROPE << std::endl;
        }
        else if(!is_G) {
            std::cout << "GV:" << kdn.get_total_active_count() << std::endl;
            std::cout << "GE:" << kdn.get_active_edge_count() << std::endl;
        }
        std::cout << "CPU_TIME:" << std::fixed << std::setprecision(6)
                  << ALGORITHM_CPU_TIME.elapsed_s() << std::endl;
        std::cout << "OUT:" << "mem_out" << std::endl;
        exit(0);
    }
}

struct Context {
    vector<int> UB;
    vector<int> inq;        
    
     
    HEAP::FastIndexedPQ<std::vector<int>> pq;  
    
     
    vector<int> global_to_local;
    vector<int> local_deg;
    std::vector<std::pair<int,int>> edges;
    std::vector<std::vector<int>> local_adj;
    
#ifndef LGR_NO_POWER
    DSATUR::Solver dsatur;
#else
    StreamingBound bound;
#endif
    KDN::KDN local_kdn;
    
     
    vector<int> local_q; 
#ifdef LGR_LEGACY_BNB
    BitKDN::KDN bitkdn;
#else
    KDN::SearchIndex bitkdn;
#ifndef LGR_NO_POWER
    pivot::Matching pivot_bound;
#endif
#endif

    vector<int> global_k_size;
    vector<int> global_k_order;

     
    std::vector<int> drop_in_set;
    std::vector<int> drop_q;
    std::vector<int> drop_seen;
    std::vector<uint8_t> drop_dist;
    int drop_seen_token = 1;

    void prepare_drop(int V) {
        if ((int)drop_in_set.size() < V) drop_in_set.resize(V, 0);
        if ((int)drop_q.size() < V) drop_q.resize(V);
        if ((int)drop_seen.size() < V) drop_seen.resize(V, 0);
        if ((int)drop_dist.size() < V) drop_dist.resize(V);
    }
};
Context ctx;

bool DROP(KDN::KDN &kdn, const Graph& g, Set& node) {
    int old_best = best_sz;
    is_DROP = true;
    DROPV = kdn.get_total_active_count(), DROPE = kdn.get_active_edge_count();

    std::vector<int> insertion_priority(g.V, 0);
    for (int i = 0; i < node.size(); ++i) {
        int u = node[i];
        if (kdn.is_active(u)) insertion_priority[u] = kdn.get_current_size(u);
    }
    std::vector<std::pair<int, int>> dropped;
    dropped.reserve(node.size());

    ctx.pq.init(g.V);
    for (int i = 0; i < node.size(); i++) if(kdn.is_active(node[i])) {
        int u = node[i];
        ctx.pq.push_or_update(u, kdn.get_layer(u, Params.k));
    }
    while(ctx.pq.size()) { 
        
        int u = ctx.pq.top();
        if(kdn.get_current_size(u) == ctx.pq.size()) break; 
        ctx.pq.pop();
        vector<int> nbrs = kdn.get_k_neighbors(u, Params.k);
        dropped.push_back({insertion_priority[u], u});
        REDUCTION_MUTATION_ACTIVE = true;
        kdn.delete_vertex(u);  
        REDUCTION_MUTATION_ACTIVE = false;
        if (REDUCTION_TIMEOUT_DEFERRED) check_time();
        
        for (int v : nbrs) {
            ctx.pq.push_or_update(v, kdn.get_layer(v, Params.k));
        }
    }
    int active_cnt = kdn.get_total_active_count();
    
    if(active_cnt > best_sz) {
        best_sz = active_cnt;
    }
     
    ctx.prepare_drop(g.V);

    int membership_token = ++ctx.drop_seen_token;
    if (membership_token == 0) {
        std::fill(ctx.drop_in_set.begin(), ctx.drop_in_set.begin() + g.V, 0);
        std::fill(ctx.drop_seen.begin(), ctx.drop_seen.begin() + g.V, 0);
        ctx.drop_seen_token = 1;
        membership_token = ctx.drop_seen_token;
    }

    int set_sz = 0;
    for (int i = 0; i < node.size(); ++i) {
        int u = node[i];
        
        if (kdn.is_active(u)) {
            ctx.drop_in_set[u] = membership_token;
            set_sz++;
        }
    }
     
    auto can_add = [&](int v) -> bool {
        int bfs_token = ++ctx.drop_seen_token;
        if (bfs_token == 0) {
            std::fill(ctx.drop_seen.begin(), ctx.drop_seen.begin() + g.V, 0);
            bfs_token = 1;
            ctx.drop_seen_token = bfs_token;
        }

        int head = 0, tail = 0;
        ctx.drop_seen[v] = bfs_token;
        ctx.drop_dist[v] = 0;
        ctx.drop_q[tail++] = v;

        int reached = 0;
        while (head < tail) {
            int x = ctx.drop_q[head++];
            uint8_t dx = ctx.drop_dist[x];
            if (dx == (uint8_t)Params.k) continue;

            for (int y : g.adj[x]) {
                if (ctx.drop_in_set[y] != membership_token) continue;
                if (ctx.drop_seen[y] == bfs_token) continue;
                ctx.drop_seen[y] = bfs_token;
                ctx.drop_dist[y] = (uint8_t)(dx + 1);
                if (ctx.drop_in_set[y] == membership_token) {
                    if (++reached == set_sz) return true;
                }
                ctx.drop_q[tail++] = y;
            }
        }
        return reached == set_sz;
    };

    std::sort(dropped.begin(), dropped.end(), [](const auto& a, const auto& b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    });
    for (const auto& entry : dropped) {
        const int v = entry.second;
        check_time();
        if (!can_add(v)) continue;
        ctx.drop_in_set[v] = membership_token;
        set_sz++;
        if (set_sz > best_sz) best_sz = set_sz;
    }
    is_DROP = false;
    return best_sz > old_best;
}
int calc_ub(Graph &g, KDN::KDN &kdn, int u) {
    check_time();
    int cur_sz = kdn.get_current_size(u);
    if (cur_sz <= best_sz) return cur_sz;

    std::vector<int> nodes = kdn.get_k_neighbors(u, Params.k);
#ifndef LGR_NO_POWER
    nodes.push_back(u);
    int n = (int)nodes.size();

     
    for (int i = 0; i < n; ++i) {
        int id = nodes[i];
        ctx.global_to_local[id] = i;
    }

     
    if (ctx.local_q.size() < (size_t)n) ctx.local_q.resize(n + 100);

    for (int i = 0; i < n; ++i) {
        int gi = nodes[i];
        for (int j : g.adj[gi]) {
            int j_local = ctx.global_to_local[j];
            if (j_local != -1 && j_local > i) {
                ctx.edges.push_back({i, j_local});
            }
        }
         
         
    }
    int out_max_color = 0;
    long long out_edge_count = 0;
    ctx.dsatur.solve(n, ctx.edges, Params.k, out_max_color, out_edge_count, best_sz);
    
     
    for(int i=0; i<n; ++i) ctx.global_to_local[nodes[i]] = -1;
    ctx.edges.clear();
    
     
    int S = (int)(1.0 + std::sqrt(1.0 + 8.0 * (double)out_edge_count)) * 0.5;
     
    if (S <= best_sz) return S;
    return out_max_color + 1;
    
#else
    // Only the comparison with best_sz is used by the reduction loop.
    if (Params.anchor_depth >= 0 && cur_sz > best_sz &&
        AnchorBound(g.adj,Params.k,{u},nodes,best_sz+1).prune(Params.anchor_depth))
        return best_sz;
    return ctx.bound.prune_root(g.adj,Params.k,u,std::move(nodes),best_sz,
                           [&](int v){ return kdn.get_current_size(v); }, kdn.bound_scratch())
           ? best_sz : cur_sz;
#endif
}

struct CriticalQModel {
    static constexpr int MIN_K = 2;
    static constexpr int MAX_K = 4;
    std::array<bool, MAX_K + 1> available{};
    std::array<std::array<double, 5>, MAX_K + 1> stop{};
    std::array<std::array<double, 5>, MAX_K + 1> cont{};
    bool learned_stop_bias = false;
    bool stop90_density_features = false;
    bool soft90_unit_penalty_features = false;
    bool soft90_reset_penalty_features = false;
    bool deleted_scaled_gap_features = false;
    bool initial_size_scaled_gap_features = false;
    bool no_remaining_fraction_features = false;
    bool recent_yield_third_feature = false;
    bool candidate_bound_slack_features = false;
    bool candidate_bound_guard = false;
    bool failure_only_scaled_features = false;
    bool recent_yield_features = false;
    bool next_candidate_features = false;
    bool valid = false;

    void load(const string& path) {
        std::ifstream in(path);
        string header;
        if (!(in >> header)) return;
        if (header == "RABNB_COMPACT_ADVANTAGE_V32_MONOTONE_TOLERANCE_SPLIT_LOG_RETENTION_DENSITY" ||
            header == "RABNB_COMPACT_ADVANTAGE_V31_BIAS_SPLIT_LOG_RETENTION_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            learned_stop_bias = true;
        } else if (header == "RABNB_COMPACT_Q_V24_CANDIDATE_BOUND_GUARDED_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            candidate_bound_slack_features = true;
            candidate_bound_guard = true;
        } else if (header == "RABNB_COMPACT_Q_V23_CANDIDATE_BOUND_SLACK_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            candidate_bound_slack_features = true;
        } else if (header == "RABNB_COMPACT_Q_V22_RECENT_YIELD_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            recent_yield_third_feature = true;
        } else if (header == "RABNB_COMPACT_Q_V21_RELATIVE_NEXT_CANDIDATE_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            next_candidate_features = true;
        } else if (header == "RABNB_COMPACT_Q_V20_NO_REMAINING_FRACTION_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
            no_remaining_fraction_features = true;
        } else if (header == "RABNB_COMPACT_Q_V19_INITIAL_SIZE_SCALED_GAP_DENSITY") {
            stop90_density_features = true;
            initial_size_scaled_gap_features = true;
        } else if (header == "RABNB_COMPACT_Q_V18_DELETED_SCALED_GAP_DENSITY") {
            stop90_density_features = true;
            deleted_scaled_gap_features = true;
        } else if (header == "RABNB_COMPACT_Q_V17_NEXT_CANDIDATE_FAILURE_ONLY_DENSITY") {
            stop90_density_features = true;
            failure_only_scaled_features = true;
            recent_yield_features = true;
            next_candidate_features = true;
        } else if (header == "RABNB_COMPACT_Q_V16_RECENT_YIELD_FAILURE_ONLY_DENSITY") {
            stop90_density_features = true;
            failure_only_scaled_features = true;
            recent_yield_features = true;
        } else if (header == "RABNB_COMPACT_Q_V15_ADVANTAGE_FAILURE_ONLY_SCALED_DENSITY" ||
            header == "RABNB_COMPACT_Q_V14_COMBINED_FAILURE_ONLY_SCALED_DENSITY" ||
            header == "RABNB_COMPACT_Q_V13_FAILURE_ONLY_SCALED_DENSITY") {
            stop90_density_features = true;
            failure_only_scaled_features = true;
        } else if (header == "RABNB_COMPACT_ADVANTAGE_V30_SPLIT_LOG_RETENTION_DENSITY" ||
            header == "RABNB_COMPACT_ADVANTAGE_V29_SPLIT_NET_BENEFIT_DENSITY" ||
            header == "RABNB_COMPACT_ADVANTAGE_V28_SPLIT_SOFT90_DENSITY" ||
            header == "RABNB_COMPACT_Q_V27_POLICY_LEVEL_LOG_RETENTION_DENSITY" ||
            header == "RABNB_COMPACT_Q_V26_POLICY_LEVEL_NET_BENEFIT_DENSITY" ||
            header == "RABNB_COMPACT_Q_V25_POLICY_LEVEL_SOFT90_DENSITY" ||
            header == "RABNB_COMPACT_Q_V12_BALANCED_SOFT90_DENSITY" ||
            header == "RABNB_COMPACT_Q_V11_RESET_SOFT90_DENSITY") {
            stop90_density_features = true;
            soft90_reset_penalty_features = true;
        } else if (header == "RABNB_COMPACT_Q_V10_SOFT90_DENSITY") {
            stop90_density_features = true;
            soft90_unit_penalty_features = true;
        } else if (header == "RABNB_COMPACT_Q_V9_STOP90_DENSITY") {
            stop90_density_features = true;
        } else if (header != "RABNB_COMPACT_Q_V8_EVENT_DENSITY") {
            return;
        }
        for (int row = 0; row < 3; ++row) {
            int k = 0;
            if (!(in >> k) || k < MIN_K || k > MAX_K) return;
            const int weight_count = learned_stop_bias ? 5 : 4;
            for (int i = 0; i < weight_count; ++i)
                if (!(in >> stop[k][i]) || !std::isfinite(stop[k][i])) return;
            for (int i = 0; i < weight_count; ++i)
                if (!(in >> cont[k][i]) || !std::isfinite(cont[k][i])) return;
            available[k] = true;
        }
        valid = available[2] && available[3] && available[4];
    }

    std::array<double, 4> features(int deletion_gap, long long failures,
                                   long long checks, int remaining_vertices,
                                   long long remaining_edges, int initial_vertices,
                                   long long k_neighborhood_size_sum,
                                   double fatigue, double unit_penalty,
                                   double recent_yield,
                                   int next_candidate_k_neighborhood_size) const {
        if (stop90_density_features) {
            const double deletion_ratio = recent_yield_features ? recent_yield
                : (checks > 0 ? (double)(checks - failures) / checks : 0.0);
            const double remaining_fraction = initial_vertices > 0
                ? (double)remaining_vertices / initial_vertices : 0.0;
            const double density = remaining_vertices > 0
                ? (double)k_neighborhood_size_sum /
                  ((double)remaining_vertices * remaining_vertices) : 0.0;
            double penalty_feature = 0.0;
            if (failure_only_scaled_features) {
                const double denominator = (double)std::max(0, deletion_gap) + remaining_vertices;
                penalty_feature = denominator > 0.0 ? deletion_gap / denominator : 0.0;
            } else {
                const double gap = std::max(0, deletion_gap);
                if (deleted_scaled_gap_features) {
                    const double deleted = std::max(0LL, checks - failures);
                    penalty_feature = gap + deleted > 0.0 ? gap / (gap + deleted) : 0.0;
                } else if (initial_size_scaled_gap_features) {
                    penalty_feature = gap + initial_vertices > 0.0
                        ? gap / (gap + initial_vertices) : 0.0;
                } else {
                    const double penalty = soft90_reset_penalty_features
                        ? gap : (soft90_unit_penalty_features ? unit_penalty : fatigue);
                    penalty_feature = penalty / (1.0 + penalty);
                }
            }
            if (next_candidate_features) {
                const double average_k_neighborhood = remaining_vertices > 0
                    ? (double)k_neighborhood_size_sum / remaining_vertices : 0.0;
                const double relative_next = next_candidate_k_neighborhood_size + average_k_neighborhood > 0.0
                    ? next_candidate_k_neighborhood_size /
                      (next_candidate_k_neighborhood_size + average_k_neighborhood) : 0.0;
                return {penalty_feature, deletion_ratio, relative_next, density};
            }
            if (no_remaining_fraction_features) {
                return {penalty_feature, deletion_ratio, 0.0, density};
            }
            if (candidate_bound_slack_features) {
                const double next_size = std::max(0, next_candidate_k_neighborhood_size);
                const double denominator = best_sz + next_size;
                const double candidate_slack = denominator > 0.0
                    ? (best_sz - next_size) / denominator : 0.0;
                return {penalty_feature, deletion_ratio, candidate_slack, density};
            }
            if (recent_yield_third_feature) {
                return {penalty_feature, deletion_ratio, recent_yield, density};
            }
            return {penalty_feature, deletion_ratio, remaining_fraction, density};
        }
        const double deletion_rate = 1.0 / (1.0 + std::max(0, deletion_gap));
        const double deletion_ratio = checks > 0 ? (double)(checks - failures) / checks : 0.0;
        const double remaining_fraction = initial_vertices > 0
            ? (double)remaining_vertices / initial_vertices : 0.0;
        const double average_degree = remaining_vertices > 0
            ? 2.0 * (double)remaining_edges / remaining_vertices : 0.0;
        return {deletion_rate, deletion_ratio, remaining_fraction, std::log1p(average_degree)};
    }

    bool should_stop(int k, const std::array<double, 4>& phi) const {
        double stop_value = learned_stop_bias ? stop[k][4] : 0.0;
        double continue_value = learned_stop_bias ? cont[k][4] : 0.0;
        for (int i = 0; i < 4; ++i) {
            stop_value += stop[k][i] * phi[i];
            continue_value += cont[k][i] * phi[i];
        }
        return stop_value > continue_value;
    }
};

struct ReductionStats {
    long long checked = 0;
    long long deleted = 0;
    long long failed = 0;
    long long queue_refreshes = 0;
    bool model_loaded = false;
    bool stopped = false;
    double seconds = 0.0;
    uint64_t residual_hash = 0;
    int remaining_vertices = 0;
    long long remaining_edges = 0;
};
ReductionStats LAST_REDUCTION_STATS;
bool HAVE_REDUCTION_STATS = false;

CriticalQModel BNB_MODEL;
bool BNB_MODEL_LOADED = false;
struct BnBPolicyStats {
    long long optional_checked = 0;
    long long deleted = 0;
    long long forced_distance_deleted = 0;
    long long stops = 0;
} BNB_POLICY_STATS;

uint64_t active_vertex_hash(const Set& node) {
    uint64_t hash = 1469598103934665603ULL;
    vector<int> vertices(node.size());
    for (int i = 0; i < node.size(); ++i) vertices[i] = node[i];
    std::sort(vertices.begin(), vertices.end());
    for (int vertex : vertices) {
        uint32_t value = (uint32_t)vertex;
        for (int byte = 0; byte < 4; ++byte) {
            hash ^= (value >> (byte * 8)) & 0xffU;
            hash *= 1099511628211ULL;
        }
    }
    return hash;
}

void print_quiet_critical_stats() {
    if (!HAVE_REDUCTION_STATS) return;
    const ReductionStats& reduction = LAST_REDUCTION_STATS;
    std::cout << "CRITICAL:policy=" << Params.reduction_policy
              << ",checked=" << reduction.checked
              << ",deleted=" << reduction.deleted
              << ",failed=" << reduction.failed
              << ",queue_refreshes=" << reduction.queue_refreshes
              << ",remaining_vertices=" << reduction.remaining_vertices
              << ",remaining_edges=" << reduction.remaining_edges
              << ",residual_hash=" << reduction.residual_hash
              << ",model_loaded=" << (reduction.model_loaded ? 1 : 0)
              << ",stopped=" << (reduction.stopped ? 1 : 0)
              << ",partial=0"
              << ",time=" << std::fixed << std::setprecision(6) << reduction.seconds
              << std::endl;
}

void print_timeout_reduction_stats() {
    if (Params.reduction_policy == "drm" && REDUCTION_SNAPSHOT_ACTIVE) {
        std::cout << "CRITICAL:policy=drm"
                  << ",checked=" << REDUCTION_SNAPSHOT_CHECKED
                  << ",deleted=" << REDUCTION_SNAPSHOT_DELETED
                  << ",failed=" << REDUCTION_SNAPSHOT_FAILED
                  << ",queue_refreshes=" << REDUCTION_SNAPSHOT_QUEUE_REFRESHES
                  << ",remaining_vertices=" << REDUCTION_SNAPSHOT_VERTICES
                  << ",remaining_edges=" << REDUCTION_SNAPSHOT_EDGES
                  << ",residual_hash=partial,model_loaded=0,stopped=0,partial=1"
                  << ",stage=" << REDUCTION_REPORT_STAGE
                  << ",time=" << std::fixed << std::setprecision(6)
                  << REDUCTION_SNAPSHOT_SECONDS << std::endl;
        return;
    }
    if (REDUCTION_SNAPSHOT_ACTIVE) {
        const int live_vertices = kdn.get_total_active_count();
        const long long live_edges = kdn.get_active_edge_count();
        std::cout << "CRITICAL:policy=" << Params.reduction_policy
                  << ",checked=" << REDUCTION_SNAPSHOT_CHECKED
                  << ",deleted=" << REDUCTION_SNAPSHOT_DELETED
                  << ",failed=" << REDUCTION_SNAPSHOT_FAILED
                  << ",queue_refreshes=" << REDUCTION_SNAPSHOT_QUEUE_REFRESHES
                  << ",remaining_vertices=" << live_vertices
                  << ",remaining_edges=" << live_edges
                  << ",residual_hash=partial"
                  << ",model_loaded=" << (REDUCTION_SNAPSHOT_MODEL_LOADED ? 1 : 0)
                  << ",stopped=0"
                  << ",partial=1"
                  << ",stage=" << REDUCTION_REPORT_STAGE
                  << ",time=" << std::fixed << std::setprecision(6)
                  << REDUCTION_SNAPSHOT_SECONDS << std::endl;
        return;
    }
    if (HAVE_REDUCTION_STATS) {
        print_quiet_critical_stats();
        return;
    }
    std::cout << "CRITICAL:policy=" << Params.reduction_policy
              << ",checked=0,deleted=0,failed=0,queue_refreshes=0"
              << ",remaining_vertices=" << reduction_report_vertices()
              << ",remaining_edges=" << reduction_report_edges()
              << ",residual_hash=partial"
              << ",model_loaded=0,stopped=0,partial=1"
              << ",stage=" << REDUCTION_REPORT_STAGE
              << ",time=0.000000" << std::endl;
}

long long active_k_neighborhood_size_sum(const Set& node) {
    long long total = 0;
    for (int i = 0; i < node.size(); ++i) {
        total += kdn.get_current_size(node[i]);
    }
    return total;
}

ReductionStats run_full_reduction(Graph& g, Set& node) {
    ReductionStats stats;
    CriticalQModel model;
    const bool learned_policy = Params.reduction_policy == "criticalq";
    if (learned_policy) {
        if (Params.critical_model_file.empty()) {
            throw std::runtime_error("criticalq requires -critical-model <path>");
        }
        model.load(Params.critical_model_file);
    }
    stats.model_loaded = model.valid && Params.k >= CriticalQModel::MIN_K &&
                         Params.k <= CriticalQModel::MAX_K && model.available[Params.k];
    if (learned_policy && !stats.model_loaded) {
        throw std::runtime_error("invalid criticalq model or unsupported k");
    }
    const int initial_vertices = node.size();
    long long active_edges = kdn.get_active_edge_count();
    long long k_neighborhood_size_sum = active_k_neighborhood_size_sum(node);
    if (!Params.reduction_trace_file.empty()) {
        REDUCTION_TRACE = std::make_unique<std::ofstream>(Params.reduction_trace_file,
                                                          std::ios::out | std::ios::trunc);
        if (!*REDUCTION_TRACE) throw std::runtime_error("cannot open reduction trace file");
        REDUCTION_TRACE->setf(std::ios::unitbuf);
        *REDUCTION_TRACE << "RABNB_CRITICAL_TRACE_V3\n";
        *REDUCTION_TRACE << "META," << Params.k << ',' << initial_vertices << ','
                         << active_edges << ',' << k_neighborhood_size_sum << '\n';
    }

    HEAP::FastIndexedPQ<std::pair<int, int>> candidates;
    candidates.init(g.V);
    for (int i = 0; i < node.size(); ++i) {
        const int u = node[i];
        if (kdn.is_active(u)) candidates.push_or_update(u, {kdn.get_current_size(u), u});
    }

    Timer reduction_timer;
    REDUCTION_TIME_ACTIVE = true;
    REDUCTION_DEADLINE = ALL_TIME.elapsed_s() + Params.reduction_time;
    REDUCTION_MUTATION_ACTIVE = false;
    REDUCTION_TIMEOUT_DEFERRED = false;
    int deletion_gap = 0;
    double fatigue = 0.0;
    double unit_penalty = 0.0;
    long long successes_since_failure = 0;
    double recent_yield = 0.0;
    REDUCTION_SNAPSHOT_ACTIVE = true;
    REDUCTION_SNAPSHOT_MODEL_LOADED = stats.model_loaded;
    REDUCTION_SNAPSHOT_CHECKED = 0;
    REDUCTION_SNAPSHOT_DELETED = 0;
    REDUCTION_SNAPSHOT_FAILED = 0;
    REDUCTION_SNAPSHOT_QUEUE_REFRESHES = 0;
    REDUCTION_SNAPSHOT_VERTICES = node.size();
    REDUCTION_SNAPSHOT_EDGES = active_edges;
    REDUCTION_SNAPSHOT_SECONDS = 0.0;

    while (!candidates.empty()) {
        check_time();
        const int u = candidates.pop();
        if (!kdn.is_active(u)) continue;

        const bool removable = calc_ub(g, kdn, u) <= best_sz;
        ++stats.checked;
        bool policy_stop = false;
        if (removable) {
            vector<int> affected = kdn.get_k_neighbors(u, Params.k);
            vector<int> affected_sizes;
            affected_sizes.reserve(affected.size());
            for (int v : affected) affected_sizes.push_back(kdn.get_current_size(v));
            const int removed_size = kdn.get_current_size(u);
            long long removed_edges = 0;
            for (int v : g.adj[u]) {
                if (kdn.is_active(v)) ++removed_edges;
            }
            REDUCTION_MUTATION_ACTIVE = true;
            kdn.delete_vertex(u);
            REDUCTION_MUTATION_ACTIVE = false;
            node.remove(u);
            active_edges -= removed_edges;
            k_neighborhood_size_sum -= removed_size;
            for (size_t i = 0; i < affected.size(); ++i) {
                k_neighborhood_size_sum += kdn.get_current_size(affected[i]) - affected_sizes[i];
            }
            ++stats.deleted;
            deletion_gap = 0;
            fatigue *= 0.1;
            unit_penalty = std::max(0.0, unit_penalty - 1.0);
            ++successes_since_failure;
            recent_yield = (double)successes_since_failure / (successes_since_failure + 1.0);
            for (int v : affected) {
                if (kdn.is_active(v)) {
                    candidates.push_or_update(v, {kdn.get_current_size(v), v});
                    ++stats.queue_refreshes;
                }
            }
        } else {
            ++stats.failed;
            ++deletion_gap;
            fatigue = 0.9 * fatigue + 1.0;
            unit_penalty += 1.0;
            recent_yield = (double)successes_since_failure / (successes_since_failure + 1.0);
            successes_since_failure = 0;
        }

        while (!candidates.empty() && !kdn.is_active(candidates.top())) candidates.pop();
        const int next_candidate_k_neighborhood_size = candidates.empty()
            ? 0 : kdn.get_current_size(candidates.top());

        if (learned_policy && stats.model_loaded &&
            (!model.failure_only_scaled_features || !removable)) {
            const auto phi = model.features(deletion_gap, stats.failed, stats.checked,
                                            node.size(), active_edges, initial_vertices,
                                            k_neighborhood_size_sum, fatigue, unit_penalty,
                                            recent_yield,
                                            next_candidate_k_neighborhood_size);
            const bool next_is_guaranteed_removable = model.candidate_bound_guard &&
                next_candidate_k_neighborhood_size > 0 &&
                next_candidate_k_neighborhood_size <= best_sz;
            if (!next_is_guaranteed_removable && model.should_stop(Params.k, phi)) {
                stats.stopped = true;
                policy_stop = true;
            }
        }
        if (REDUCTION_TRACE && *REDUCTION_TRACE) {
            *REDUCTION_TRACE << "CHECK," << stats.checked << ',' << (removable ? 0 : 1)
                             << ',' << (removable ? 1 : 0) << ','
                             << std::setprecision(17) << reduction_timer.elapsed_s() << ','
                             << node.size() << ',' << active_edges << ','
                             << k_neighborhood_size_sum << ','
                             << next_candidate_k_neighborhood_size << '\n';
        }
        REDUCTION_SNAPSHOT_CHECKED = stats.checked;
        REDUCTION_SNAPSHOT_DELETED = stats.deleted;
        REDUCTION_SNAPSHOT_FAILED = stats.failed;
        REDUCTION_SNAPSHOT_QUEUE_REFRESHES = stats.queue_refreshes;
        REDUCTION_SNAPSHOT_VERTICES = node.size();
        REDUCTION_SNAPSHOT_EDGES = active_edges;
        REDUCTION_SNAPSHOT_SECONDS = reduction_timer.elapsed_s();
        if (REDUCTION_TIMEOUT_DEFERRED) check_time();
        if (policy_stop) break;
    }

    REDUCTION_TIME_ACTIVE = false;
    stats.seconds = reduction_timer.elapsed_s();
    stats.remaining_vertices = node.size();
    stats.remaining_edges = active_edges;
    stats.residual_hash = active_vertex_hash(node);
    REDUCTION_SNAPSHOT_ACTIVE = false;
    if (REDUCTION_TRACE && *REDUCTION_TRACE) {
        *REDUCTION_TRACE << "END," << stats.checked << ',' << stats.deleted << ','
                         << std::setprecision(17) << stats.seconds << ',' << node.size() << ','
                         << active_edges << ',' << k_neighborhood_size_sum << ','
                         << stats.residual_hash << ','
                         << (stats.stopped ? 1 : 0) << '\n';
        REDUCTION_TRACE->flush();
        REDUCTION_TRACE.reset();
    }
    return stats;
}

struct DrmBfsWorkspace {
    vector<int> seen;
    vector<unsigned char> dist;
    vector<int> queue;
    int token = 0;

    explicit DrmBfsWorkspace(int n) : seen(n, 0), dist(n, 0), queue(n) {}

    vector<int> neighborhood(const Graph& g, const vector<unsigned char>& active,
                             int source, int radius) {
        ++token;
        if (token == INT_MAX) {
            fill(seen.begin(), seen.end(), 0);
            token = 1;
        }
        vector<int> result;
        int head = 0, tail = 0;
        seen[source] = token;
        dist[source] = 0;
        queue[tail++] = source;
        result.push_back(source);
        while (head < tail) {
            const int u = queue[head++];
            if (dist[u] == radius) continue;
            for (int v : g.adj[u]) {
                if (!active[v] || seen[v] == token) continue;
                seen[v] = token;
                dist[v] = (unsigned char)(dist[u] + 1);
                queue[tail++] = v;
                result.push_back(v);
            }
            if ((head & 4095) == 0) check_time();
        }
        return result;
    }
};

Graph drm_induced_graph(const Graph& g, const vector<unsigned char>& active) {
    vector<int> local(g.V, -1);
    int count = 0;
    for (int v = 0; v < g.V; ++v) if (active[v]) local[v] = count++;
    Graph reduced;
    reduced.init(count);
    for (const auto& [u, v] : g.edges) {
        if (active[u] && active[v]) reduced.add_edge(local[u], local[v]);
    }
    return reduced;
}

ReductionStats run_drm_reduction(Graph& g) {
    ReductionStats stats;
    Timer reduction_timer;
    REDUCTION_TIME_ACTIVE = true;
    REDUCTION_DEADLINE = ALL_TIME.elapsed_s() + Params.reduction_time;
    REDUCTION_REPORT_STAGE = "nukcp_drm";

    const int n = g.V;
    vector<unsigned char> active(n, 1), queued(n, 0);
    vector<int> ub(n, -1);
    DrmBfsWorkspace bfs(n);

    int lb = 0;
    if (Params.k == 3) {
        for (const auto& [u, v] : g.edges) {
            vector<int> neighborhood = bfs.neighborhood(g, active, u, 1);
            ++bfs.token;
            if (bfs.token == INT_MAX) {
                fill(bfs.seen.begin(), bfs.seen.end(), 0);
                bfs.token = 1;
            }
            for (int x : neighborhood) bfs.seen[x] = bfs.token;
            int size = (int)neighborhood.size();
            for (int x : g.adj[v]) {
                if (bfs.seen[x] != bfs.token) {
                    bfs.seen[x] = bfs.token;
                    ++size;
                }
            }
            if (bfs.seen[v] != bfs.token) ++size;
            lb = max(lb, size);
            if ((u & 4095) == 0) check_time();
        }
    } else {
        const int radius = Params.k / 2;
        for (int v = 0; v < n; ++v) {
            lb = max(lb, (int)bfs.neighborhood(g, active, v, radius).size());
            if ((v & 4095) == 0) check_time();
        }
    }
    best_sz = max(best_sz, lb);

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int a, int b) {
        return g.adj[a].size() != g.adj[b].size()
            ? g.adj[a].size() < g.adj[b].size() : a < b;
    });
    vector<int> position(n);
    for (int i = 0; i < n; ++i) position[order[i]] = i;

    long long active_edges = g.E;
    REDUCTION_SNAPSHOT_ACTIVE = true;
    REDUCTION_SNAPSHOT_CHECKED = 0;
    REDUCTION_SNAPSHOT_DELETED = 0;
    REDUCTION_SNAPSHOT_FAILED = 0;
    REDUCTION_SNAPSHOT_QUEUE_REFRESHES = 0;
    REDUCTION_SNAPSHOT_VERTICES = n;
    REDUCTION_SNAPSHOT_EDGES = active_edges;
    REDUCTION_SNAPSHOT_SECONDS = 0.0;

    auto publish = [&]() {
        int remaining = 0;
        for (unsigned char value : active) remaining += value;
        REDUCTION_SNAPSHOT_CHECKED = stats.checked;
        REDUCTION_SNAPSHOT_DELETED = stats.deleted;
        REDUCTION_SNAPSHOT_FAILED = stats.failed;
        REDUCTION_SNAPSHOT_QUEUE_REFRESHES = stats.queue_refreshes;
        REDUCTION_SNAPSHOT_VERTICES = remaining;
        REDUCTION_SNAPSHOT_EDGES = active_edges;
        REDUCTION_SNAPSHOT_SECONDS = reduction_timer.elapsed_s();
    };

    queue<int> deletion_queue;
    auto delete_vertex = [&](int v, bool only_initialized) {
        vector<int> affected = bfs.neighborhood(g, active, v, Params.k);
        for (int u : g.adj[v]) if (active[u]) --active_edges;
        active[v] = 0;
        ++stats.deleted;
        for (int u : affected) {
            if (u == v || !active[u]) continue;
            if (only_initialized && position[u] >= position[v]) continue;
            if (ub[u] < 0) continue;
            --ub[u];
            if (ub[u] <= lb && !queued[u]) {
                queued[u] = 1;
                deletion_queue.push(u);
                ++stats.queue_refreshes;
            }
        }
    };

    for (int i = 0; i < n; ++i) {
        const int v = order[i];
        if (!active[v]) continue;
        ub[v] = (int)bfs.neighborhood(g, active, v, Params.k).size();
        ++stats.checked;
        if (ub[v] <= lb) {
            delete_vertex(v, true);
        } else {
            ++stats.failed;
        }
        publish();
        check_time();
    }

    while (!deletion_queue.empty()) {
        const int v = deletion_queue.front();
        deletion_queue.pop();
        if (!active[v]) continue;
        delete_vertex(v, false);
        publish();
        check_time();
    }

    REDUCTION_TIME_ACTIVE = false;
    g = drm_induced_graph(g, active);
    stats.seconds = reduction_timer.elapsed_s();
    stats.remaining_vertices = g.V;
    stats.remaining_edges = g.E;
    Set survivors(g.V);
    for (int v = 0; v < g.V; ++v) survivors.add(v);
    stats.residual_hash = active_vertex_hash(survivors);
    REDUCTION_SNAPSHOT_ACTIVE = false;
    return stats;
}

void init_kdn_with_materialized_hidden_pruning(Graph& g, Set& node,
                                               const char* report_stage,
                                               bool apply_hidden_pruning) {
    kdn.init(g.V, Params.k, g.adj, apply_hidden_pruning);
    if (!apply_hidden_pruning) {
        node.init(g.V);
        for (int v = 0; v < g.V; ++v) node.add(v);
        finish_kdn_init_report(report_stage);
        return;
    }
    vector<int> survivors = kdn.get_active_raw_vertices();
    if ((int)survivors.size() != g.V) {
        vector<int> local(g.V, -1);
        for (int i = 0; i < (int)survivors.size(); ++i) local[survivors[i]] = i;
        Graph reduced;
        reduced.init((int)survivors.size());
        for (const auto& [u, v] : g.edges) {
            if (local[u] != -1 && local[v] != -1) {
                reduced.add_edge(local[u], local[v]);
            }
        }
        g = std::move(reduced);
        kdn.init(g.V, Params.k, g.adj, false);
    }
    node.init(g.V);
    for (int v = 0; v < g.V; ++v) node.add(v);
    finish_kdn_init_report(report_stage);
}
#define A_LB 1
#define B_LB 1
#define GR2
Graph Init(Graph g) {
    ALL_TIME.reset();
    ALGORITHM_CPU_TIME.reset();
    BNB_POLICY_STATS = {};
    HAVE_REDUCTION_STATS = false;
    REDUCTION_SNAPSHOT_ACTIVE = false;
    if (Params.bnb_criticalq) {
        if (Params.critical_model_file.empty()) {
            throw std::runtime_error("-bnb-criticalq requires -critical-model <path>");
        }
        BNB_MODEL.load(Params.critical_model_file);
        BNB_MODEL_LOADED = BNB_MODEL.valid && Params.k >= CriticalQModel::MIN_K &&
                           Params.k <= CriticalQModel::MAX_K && BNB_MODEL.available[Params.k];
        if (!BNB_MODEL_LOADED) {
            throw std::runtime_error("invalid BnB criticalq model or unsupported k");
        }
    }
    if (Params.reduction_policy == "drm") {
        begin_kdn_init_report(g, "nukcp_drm");
        const ReductionStats reduction = run_drm_reduction(g);
        LAST_REDUCTION_STATS = reduction;
        HAVE_REDUCTION_STATS = true;
        // DRM returns a freshly numbered induced graph. Search needs a
        // permutation and a strict rank, even for vertices of equal coreness.
        if (!Params.preprocess_only && g.V) {
            ctx.inq.assign(g.V, 0);
            ctx.local_q.resize(g.V);
            g.ComputeDegeneracy();
            for (int i=0; i<g.V; ++i) g.core[g.degeneracy_order[i]] = i;
        }
        return g;
    }
    begin_kdn_init_report(g, "phase1_setup");
    Timer timer;
#ifndef LGR_NO_POWER
    ctx.UB.assign(g.V, INT_MAX);
    ctx.local_deg.resize(g.V);
    ctx.local_adj.resize(g.V);
#endif
    ctx.inq.assign(g.V, 0);
    
    ctx.global_to_local.assign(g.V, -1);
    ctx.local_q.resize(g.V);    
    
    Set node(g.V);
    for (int i = 0; i < g.V; ++i) {
        node.add(i);
    }

    check_time();
    
    begin_kdn_init_report(g, "phase1_kdn_init");
    init_kdn_with_materialized_hidden_pruning(g, node, "phase1", Params.enable_stage1);
    best_sz = std::max(best_sz, kdn.get_initial_lb());

    if ((Params.k == 5 || Params.k == 6) && Params.large_k_lb_time > 0 && best_sz < g.V) {
        const int previous = best_sz;
        const double budget = std::min(Params.large_k_lb_time, Params.time * 0.05);
        // Use the existing sparse KDN preprocessing path. A separate full
        // BitKDN initialization here costs more than the seed pass saves.
        auto lower = large_k_lb::improve(g.adj, Params.k, best_sz, budget, [] {
            check_time();
            check_mb();
        });
        // Keep the cycle-seed fallback for k=6: the bitset pass covers balls
        // and edge cores, while the portable pass additionally enumerates
        // short cycles. It runs only with the unspent budget.
        if (Params.k == 6 && lower.bound <= best_sz && lower.seconds < budget) {
            auto fallback = large_k_lb::improve(g.adj, Params.k, best_sz,
                                                 budget - lower.seconds, [] {
                check_time();
                check_mb();
            });
            if (fallback.bound > lower.bound) lower.bound = fallback.bound;
            lower.seeds += fallback.seeds;
            lower.inserted += fallback.inserted;
            lower.seconds += fallback.seconds;
            lower.budget_exhausted = lower.budget_exhausted || fallback.budget_exhausted;
        }
        best_sz = std::max(best_sz, lower.bound);
        std::cout << "LARGEKLB:before=" << previous << ",after=" << best_sz
                  << ",seeds=" << lower.seeds << ",inserted=" << lower.inserted
                  << ",budget_exhausted=" << lower.budget_exhausted
                  << ",time=" << lower.seconds << std::endl;
    }

    #ifdef A_LB
    if (Params.enable_stage1) {
    
    kdn.clear_history(); 
    kdn.set_logging(false);
    ctx.pq.init(g.V);
    for (int i = 0; i < node.size(); i++) {
        int u = node[i];
        ctx.pq.push_or_update(u, kdn.get_layer(u, 0));
    }
    while(ctx.pq.size()) {
        check_time();
        int u = ctx.pq.top();
        ctx.pq.pop();
        if(kdn.get_current_size(u) <= best_sz) {
            vector<int> nbrs = kdn.get_k_neighbors(u, Params.k);
            REDUCTION_MUTATION_ACTIVE = true;
            kdn.delete_vertex(u);
            REDUCTION_MUTATION_ACTIVE = false;
            if (REDUCTION_TIMEOUT_DEFERRED) check_time();
            node.remove(u);
            for (int v : nbrs)  {
                ctx.pq.push_or_update(v, kdn.get_layer(v, 0));
            }
        }
    }   
    }
    #endif
    vector<int> nodei(node.size());
    #ifdef B_LB
    if (Params.enable_stage2) {
    
    DROP(kdn, g, node);
    Graph ng1;
    ng1.init(node.size());

    for (int i = 0; i < node.size(); i++) {
        ctx.global_to_local[node[i]] = i;
    }
    for (int i = 0; i < node.size(); i++) {
        int u = node[i];
        for (int v : g.adj[u]) if(u < v) {
            if (ctx.global_to_local[v] != -1) {
                ng1.add_edge(i, ctx.global_to_local[v]);
            }
        }
    }  
    for (int i = 0; i < node.size(); i++) {
        ctx.global_to_local[node[i]] = -1;
    }
    
    g = std::move(ng1);
    begin_kdn_init_report(g, "phase1_rebuild_kdn_init");
    init_kdn_with_materialized_hidden_pruning(g, node, "phase1_rebuild",
                                               Params.enable_stage1);
    }
    #endif
    #ifdef GR2
    if (Params.enable_stage2) {
        if (Params.reduction_policy != "full" && Params.reduction_policy != "criticalq") {
            throw std::runtime_error("-reduction must be full, criticalq, or drm");
        }
        REDUCTION_REPORT_STAGE = "global_reduction";
        const ReductionStats reduction = run_full_reduction(g, node);
        LAST_REDUCTION_STATS = reduction;
        HAVE_REDUCTION_STATS = true;
        std::cout << "CRITICAL:policy=" << Params.reduction_policy
                  << ",checked=" << reduction.checked
                  << ",deleted=" << reduction.deleted
                  << ",failed=" << reduction.failed
                  << ",queue_refreshes=" << reduction.queue_refreshes
                  << ",remaining_vertices=" << reduction.remaining_vertices
                  << ",remaining_edges=" << reduction.remaining_edges
                  << ",residual_hash=" << reduction.residual_hash
                  << ",model_loaded=" << (reduction.model_loaded ? 1 : 0)
                  << ",stopped=" << (reduction.stopped ? 1 : 0)
                  << ",partial=0"
                  << ",time=" << std::fixed << std::setprecision(6) << reduction.seconds
                  << std::endl;
    }
    #endif
    
     
    vector<int> degeneracy_order;
    vector<int> opened(g.V, 0);
    vector<int> val(g.V);
    vector<int> order(g.V);
    
    Graph ng;
    ng.init(node.size());

    for (int i = 0; i < node.size(); i++) {
        ctx.global_to_local[node[i]] = i;
    }
    for (int i = 0; i < node.size(); i++) {
        int u = node[i];
        for (int v : g.adj[u]) if(u < v) {
            if (ctx.global_to_local[v] != -1) {
                ng.add_edge(i, ctx.global_to_local[v]);
            }
        }
    }

    if(1){
        degeneracy_order.assign(node.size(), 0);
        val.assign(g.V, 0);
        ctx.pq.init(g.V);
        for (int i = 0; i < node.size(); i++) {
            int u = node[i];
            ctx.pq.push_or_update(u, kdn.get_layer(u, 1));
        }
        for (int i = 0; i < node.size(); i++) {
            check_time();
            int u = ctx.pq.top();
            val[u] = kdn.get_current_size(u);
            ctx.pq.pop();
            vector<int> nbrs = kdn.get_k_neighbors(u, Params.k);
            REDUCTION_MUTATION_ACTIVE = true;
            kdn.delete_vertex(u);
            REDUCTION_MUTATION_ACTIVE = false;
            if (REDUCTION_TIMEOUT_DEFERRED) check_time();
            for (int v : nbrs)  {
                if (kdn.is_active(v)) ctx.pq.push_or_update(v, kdn.get_layer(v, 1));
            }
            
            ng.core[ctx.global_to_local[u]] = i;
            degeneracy_order[i] = u;
        }
        sort(degeneracy_order.begin(), degeneracy_order.end(), [&](int a, int b) {
            return val[a] < val[b];
        });
         
        for (int i = 0; i < node.size(); i++) {
            int u = degeneracy_order[i];
            ng.degeneracy_order[i] = ctx.global_to_local[u];
            ctx.global_to_local[u] = -1;
        }
    }
    return ng;
}
#define RULE1
 
#define RULE3
inline bool within_k(int a, int b) {
#ifdef LGR_LEGACY_BNB
    return ctx.bitkdn.get_distance(a,b) <= Params.k;
#else
    return ctx.bitkdn.compatible(a,b);
#endif
}

void remove_search_vertex(int x, const Set& selected, vector<pair<int,int>>* edges) {
#ifdef LGR_LEGACY_BNB
    (void)selected;
    ctx.bitkdn.delete_vertex(x,edges);
#else
    ctx.bitkdn.delete_selected(x,*edges,[&](int v) { return selected.contains(v); });
#endif
}

int Pick(Set& U, int C = 0) {
     
    if(C == 0) {
#ifdef LGR_LEGACY_BNB
        vector<int> min_layer;
#endif
        int best_u = -1;
        for (int i = 0; i < U.size(); ++i) {
            if ((i & 1023) == 0) check_time();
            int v = U[i];
            #ifndef RULE3
            bool compatible = true;
            for (int j = 0; j < F.size(); j++) {
                if(!within_k(v, F[j])) {
                    compatible = false;
                    break;
                }
            }
            if (!compatible) continue;
            #endif
     
#ifdef LGR_LEGACY_BNB
            auto layer = ctx.bitkdn.get_layer(v);
            if (best_u < 0 || layer < min_layer) {
                min_layer = layer;
                best_u = v;
            }
#else
            if (best_u < 0 || ctx.bitkdn.layer_less(v,best_u)) best_u = v;
#endif
        }
        return best_u;
    } else {
        int max_dist = INT_MIN;
        int best_u = -1;
        for (int i = 0; i < U.size(); ++i) {
            if ((i & 1023) == 0) check_time();
            int v = U[i];
            int dist = ctx.bitkdn.get_current_size(v);
            if (dist > max_dist) {
                max_dist = dist;
                best_u = v;
            }
        }
        return best_u;
    }
}

struct BnBPolicyState {
    int initial_vertices = 0;
    int active_vertices = 0;
    long long k_neighborhood_size_sum = 0;
    long long checked = 0;
    long long deleted = 0;
    long long failed = 0;
    int deletion_gap = 0;

    explicit BnBPolicyState(int capacity) {
        for (int v = 0; v < capacity; ++v) {
            if (!ctx.bitkdn.is_active(v)) continue;
            ++active_vertices;
            k_neighborhood_size_sum += ctx.bitkdn.get_current_size(v);
        }
        initial_vertices = active_vertices;
    }

    void record_deletion(int removed_size, const vector<int>& neighbors,
                         const vector<int>& neighbor_sizes) {
        k_neighborhood_size_sum -= removed_size;
        for (size_t i = 0; i < neighbors.size(); ++i) {
            k_neighborhood_size_sum += ctx.bitkdn.get_current_size(neighbors[i]) - neighbor_sizes[i];
        }
        --active_vertices;
        ++deleted;
        deletion_gap = 0;
    }
};

void Search(pair<int, int> op, Set &F, Set& U) {
     
    check_time();
    int head = 0, tail = 0;
    int stateF = F.checkpoint();
    int stateU = U.checkpoint();
    ctx.bitkdn.push_checkpoint();
    auto BACK = [&]() { 
        F.rewind(stateF);
        U.rewind(stateU);
        ctx.bitkdn.pop_checkpoint();
        while(head < tail) {
            ctx.inq[ctx.local_q[head++]] = 0;
        }
    };
    std::vector<std::pair<int, int>>* edges = &ctx.edges;
    (void)edges;
    if(op.second != -1) {
    if (op.second == 1) {
        F.add(op.first);
        U.remove(op.first); 
        
         
        int u_sz = U.size();
        for (int i = 0; i < u_sz; ++i) {
            if ((i & 1023) == 0) check_time();
            int u = U[i];
            (void)u;
             
            #ifdef RULE3
            if (!ctx.inq[u] && !within_k(op.first, u)) {
                ctx.local_q[tail++] = u;
                ctx.inq[u] = 1;
            }
            #endif
        }
    } else { 
        U.remove(op.first);
        std::vector<int> ng = ctx.bitkdn.get_k_neighbors(op.first, Params.k);
        #ifdef RULE3
        edges->clear();
        remove_search_vertex(op.first,F,edges);
        #else
        ctx.bitkdn.delete_vertex(op.first);
        #endif
        int idx = 0;
        for (int v : ng) {
            (void)v;
            if ((idx++ & 1023) == 0) check_time();
            #ifdef RULE1
            if (ctx.bitkdn.get_current_size(v) <= best_sz && !ctx.inq[v]) {
                if(F.contains(v)) {
                    BACK();
                    return;
                }
                ctx.local_q[tail++] = v;
                ctx.inq[v] = 1;
                continue;
            }
            #endif
            
        }
        #ifdef RULE3
            for (size_t i = 0; i < edges->size(); i++) {
                int u = edges->at(i).first;
                int v = edges->at(i).second;
                if(F.contains(u) and F.contains(v)) {
                    BACK();
                    return;
                }
                if(F.contains(u) and U.contains(v)) {
                    if(!ctx.inq[v]) {
                        ctx.local_q[tail++] = v;
                        ctx.inq[v] = 1;
                    }
                } else if(U.contains(u) and F.contains(v)) {
                    if(!ctx.inq[u]) {
                        ctx.local_q[tail++] = u;
                        ctx.inq[u] = 1;
                    }
                }
            }
            edges->clear();
        #endif
    }
    }
    BnBPolicyState policy_state(F.capacity());
    bool bnb_reduction_stopped = false;
    auto violates_distance_constraint = [&](int v) {
        for (int i = 0; i < F.size(); ++i) {
            if (!within_k(v, F[i])) return true;
        }
        return false;
    };
    auto enqueue_distance_violations = [&]() {
        // Reuse consumed slots: a skipped optional vertex may later become
        // mandatory and be queued again after another deletion.
        const int pending = tail - head;
        for (int i = 0; i < pending; ++i) ctx.local_q[i] = ctx.local_q[head + i];
        head = 0;
        tail = pending;
        const int u_sz = U.size();
        for (int i = 0; i < u_sz; ++i) {
            if ((i & 1023) == 0) check_time();
            const int u = U[i];
            if (!ctx.inq[u] && violates_distance_constraint(u)) {
                ctx.local_q[tail++] = u;
                ctx.inq[u] = 1;
            }
        }
    };
    // Mandatory feasibility is independent of optional policy decisions.
    auto selected_distances_valid = [&]() {
        for (int i = 0; i < F.size(); ++i) {
            check_time();
            for (int j = 0; j < i; ++j) {
                if (!within_k(F[i], F[j])) return false;
            }
        }
        return true;
    };
    if (Params.bnb_criticalq) {
        if (!selected_distances_valid()) { BACK(); return; }
        enqueue_distance_violations();
    }
#ifdef LGR_NO_POWER
    // Reuse the deletion queue and this checkpoint for failed first choices.
    do {
#endif
    while (head < tail) {
        if ((head & 255) == 0) check_time();
        int v = ctx.local_q[head++];
        ctx.inq[v] = 0;
        const bool distance_forced = violates_distance_constraint(v);
        if (bnb_reduction_stopped && !distance_forced) continue;

        std::vector<int> neigh = ctx.bitkdn.get_k_neighbors(v, Params.k); 
        std::vector<int> neighbor_sizes;
        const int removed_size = ctx.bitkdn.get_current_size(v);
        if (Params.bnb_criticalq && BNB_MODEL_LOADED) {
            neighbor_sizes.reserve(neigh.size());
            for (int u : neigh) neighbor_sizes.push_back(ctx.bitkdn.get_current_size(u));
        }
        #ifdef RULE3
        edges->clear();
        remove_search_vertex(v,F,edges);
        #else
        ctx.bitkdn.delete_vertex(v);
        #endif
        if (v == 0 or F.contains(v)) {
            BACK();
            return;
        }

        if (U.contains(v)) {
            U.remove(v);
            if (Params.bnb_criticalq && BNB_MODEL_LOADED) {
                policy_state.record_deletion(removed_size, neigh, neighbor_sizes);
                ++BNB_POLICY_STATS.deleted;
                if (distance_forced) ++BNB_POLICY_STATS.forced_distance_deleted;
            }
            if (U.size() + F.size() <= best_sz) {
                BACK();
                return;
            }
            for (int u : neigh) {
                if (ctx.inq[u]) continue;
                
                #ifdef RULE1
                 
                if (!bnb_reduction_stopped && ctx.bitkdn.get_current_size(u) <= best_sz) {
                    if(F.contains(u)) {
                        BACK();
                        return;
                    }
                    ctx.local_q[tail++] = u;
                    ctx.inq[u] = 1;
                    continue;
                }
                #endif
            }
            #ifdef RULE3
            for (size_t i = 0; i < edges->size(); i++) {
                int u = edges->at(i).first;
                int v = edges->at(i).second;
                if(F.contains(u) and F.contains(v)) {
                    BACK();
                    return;
                }
                if(F.contains(u) and U.contains(v)) {
                    if(!ctx.inq[v]) {
                        ctx.local_q[tail++] = v;
                        ctx.inq[v] = 1;
                    }
                } else if(U.contains(u) and F.contains(v)) {
                    if(!ctx.inq[u]) {
                        ctx.local_q[tail++] = u;
                        ctx.inq[u] = 1;
                    }
                }
            }
            edges->clear();
            #endif

            // Deletion can lengthen paths even after learned STOP. Explicitly
            // propagate mandatory distances independently of RULE1/RULE3 queues.
            if (Params.bnb_criticalq) {
                if (!selected_distances_valid()) { BACK(); return; }
                enqueue_distance_violations();
            }
            if (Params.bnb_criticalq && BNB_MODEL_LOADED && !distance_forced &&
                !bnb_reduction_stopped) {
                ++policy_state.checked;
                ++BNB_POLICY_STATS.optional_checked;
                const auto phi = BNB_MODEL.features(policy_state.deletion_gap,
                                                    policy_state.failed,
                                                    policy_state.checked,
                                                    policy_state.active_vertices,
                                                    0,
                                                    policy_state.initial_vertices,
                                                    policy_state.k_neighborhood_size_sum,
                                                    0.0, 0.0, 0.0, 0);
                if (BNB_MODEL.should_stop(Params.k, phi)) {
                    bnb_reduction_stopped = true;
                    ++BNB_POLICY_STATS.stops;
                    enqueue_distance_violations();
                }
            }
        }
    }
    if (U.size() + F.size() <= best_sz) {
        BACK();
        return;
    }
    bool ok = true;
    for (int i = 0; i < U.size(); i++) {
        if ((i & 1023) == 0) check_time();
        int u = U[i];
        if (ctx.bitkdn.get_current_size(u) != F.size() + U.size()) {
            ok = false;
            break;
        }
    }
     
     
    if (ok) {
        if (F.size() + U.size() > best_sz) {
            best_sz = F.size() + U.size();  
            std::cout << "New Best Solution Found: " << best_sz << ' ' << ALL_TIME.elapsed_s() << std::endl;
        }
        BACK();
        return;
    }

#ifndef LGR_NO_POWER
    int limit = best_sz - F.size();
    
     
    int current_chi=0;
     
     
    if(F.size() != 0) {
#ifdef LGR_LEGACY_BNB
        ctx.edges.clear();
        for (int i = 0; i < U.size(); i++) {
            for (int j = i + 1; j < U.size(); j++) {
                if (ctx.bitkdn.get_distance(U[i], U[j]) <= Params.k) {
                        ctx.edges.push_back({i, j});
                    }
                }
        }
        
        long long edges_count = 0;
        ctx.dsatur.solve(U.size(), ctx.edges, 1, current_chi, edges_count, limit);
#else
        ctx.dsatur.solve_candidates(U,ctx.bitkdn,F.size(),current_chi,limit);
#endif
        if(current_chi + 1 <= limit) {
            BACK();
            return;
        }
    }
     
     
#else
    if (F.size() <= best_sz) {
        head = tail = 0;
        auto reject = [&](int v) {
            // Learned STOP can skip optional deletions. Do not requeue them.
            if (Params.bnb_criticalq) return;
            assert(U.contains(v) && !ctx.inq[v]);
            ctx.local_q[tail++] = v;
            ctx.inq[v] = 1;
        };
        vector<int> fixed, candidates;
        fixed.reserve(F.size());
        candidates.reserve(U.size());
        for (int i=0; i<F.size(); ++i) fixed.push_back(F[i]);
        for (int i=0; i<U.size(); ++i) candidates.push_back(U[i]);
        if (Params.anchor_depth >= 0) {
            vector<int> excluded;
            if (AnchorBound(ctx.bitkdn.adjacency(),Params.k,fixed,candidates,best_sz+1)
                    .prune(Params.anchor_depth,&excluded)) {
                BACK();
                return;
            }
            for (int v : excluded) reject(v);
            // Process these exclusions before invoking the existing bound.
            if (head < tail) continue;
        }
        if (ctx.bound.prune(ctx.bitkdn.adjacency(),Params.k,fixed,
                            std::move(candidates),best_sz,
                            [&](int v){ return ctx.bitkdn.get_current_size(v); },
                            ctx.bitkdn.bound_scratch(), reject)) {
            BACK();
            return;
        }
    }
    } while (head < tail);
#endif
    int pick = Pick( U, 0);
    if(pick == -1) {
        BACK();
        return;
    }
    bool skip_include = false;
#if !defined(LGR_NO_POWER) && !defined(LGR_LEGACY_BNB)
    skip_include = Params.pivot_bound &&
        ctx.pivot_bound.reject(ctx.bitkdn,pick,F,U,best_sz);
#endif
    if (!skip_include) {
        Search({pick, 1}, F, U);
    }
    
    if (F.size() + U.size() <= best_sz + 1) {
        BACK();
        return;
    }
    Search({pick, 0}, F, U);

    BACK();
}

void BnB(Graph &g) {
    if (!g.V) return;
    vector<int> seen(g.V,-1), distance(g.V), index(g.V), queue(g.V);
    for (int root : g.degeneracy_order) {
        check_time();
        int n = 1;
        queue[0] = root;
        distance[root] = 0;
        seen[root] = root;
        for (int p=0; p<n; ++p) {
            if ((p & 255) == 0) check_time();
            int u = queue[p];
            index[u] = p;
            if (distance[u] == Params.k) continue;
            for (int v : g.adj[u]) {
                if (g.core[v] > g.core[root] && seen[v] != root) {
                    seen[v] = root;
                    distance[v] = distance[u]+1;
                    queue[n++] = v;
                }
            }
        }
        if (n <= best_sz) continue;
        // The BFS queue is also the local-to-global map. The input graph
        // already has simple symmetric adjacency, so no hash is necessary.
        vector<vector<int>> adj(n);
        for (int p=0; p<n; ++p)
            for (int v : g.adj[queue[p]])
                if (seen[v] == root) adj[p].push_back(index[v]);
        ctx.bitkdn.init(n, Params.k, std::move(adj));
        Set F(n), U(n);
        for (int u=0; u<n; ++u) U.add(u);
        Search({0,1}, F, U);
    }
}

int main(int argc, char* argv[]) {
     
    try {
        Graph g = Parse(argc, argv);
        
        ALL_TIME.set_time_limit_s(Params.time);
         
        
        std::cout << "V:" << g.V << std::endl;
        std::cout << "E:" << g.E << std::endl;
        if (Params.quiet) std::cout.setstate(std::ios_base::failbit);
        Timer preprocess_timer;
        g = Init(std::move(g));
        if (Params.preprocess_only) {
            const double algorithm_time = ALL_TIME.elapsed_s();
            const double cpu_time = ALGORITHM_CPU_TIME.elapsed_s();
            if (Params.quiet) std::cout.clear();
            std::cout << "GV:" << g.V << std::endl;
            std::cout << "GE:" << g.E << std::endl;
            print_quiet_critical_stats();
            std::cout << "PREP:time=" << std::fixed << std::setprecision(6)
                      << preprocess_timer.elapsed_s() << std::endl;
            std::cout << "ANS:" << best_sz << std::endl;
            std::cout << "TIME:" << std::fixed << std::setprecision(3)
                      << algorithm_time << std::endl;
            std::cout << "CPU_TIME:" << std::fixed << std::setprecision(6) << cpu_time << std::endl;
            std::cout << "OUT:preprocess" << std::endl;
            return 0;
        }
        is_G = true;
        // Preprocessing may have allocated far larger graphs than the
        // current root. Do not carry their capacities into the search.
        REDUCTION_REPORT_VERTICES = g.V;
        REDUCTION_REPORT_EDGES = g.E;
        REDUCTION_KDN_QUERYABLE = false;
        kdn = KDN::KDN{};
#ifndef LGR_NO_POWER
        ctx.dsatur = DSATUR::Solver{};
#else
        ctx.bound = StreamingBound{};
#endif
        decltype(ctx.edges){}.swap(ctx.edges);
        if(g.V)BnB(g);
        const double algorithm_time = ALL_TIME.elapsed_s();
        const double cpu_time = ALGORITHM_CPU_TIME.elapsed_s();
        if (Params.quiet) std::cout.clear();
        std::cout << "GV:" << g.V << std::endl;
        std::cout << "GE:" << g.E << std::endl;
        if (Params.quiet) {
            print_quiet_critical_stats();
            std::cout << "BNBCRITICAL:enabled=" << (Params.bnb_criticalq ? 1 : 0)
                      << ",optional_checked=" << BNB_POLICY_STATS.optional_checked
                      << ",deleted=" << BNB_POLICY_STATS.deleted
                      << ",forced_distance_deleted=" << BNB_POLICY_STATS.forced_distance_deleted
                      << ",stops=" << BNB_POLICY_STATS.stops << std::endl;
        }
        std::cout << "PREP:time=" << std::fixed << std::setprecision(6)
                  << preprocess_timer.elapsed_s() << std::endl;
        std::cout << "ANS:" << best_sz << std::endl;
        std::cout << "TIME:" << std::fixed << std::setprecision(3) << algorithm_time << std::endl;
        std::cout << "CPU_TIME:" << std::fixed << std::setprecision(6) << cpu_time << std::endl;
        std::cout << "OUT:" << "accept" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Exception: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
