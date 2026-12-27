#pragma once

#include "ExactDropKDN.hpp"
#include "KClubReduction.hpp"
#include "Layer1LowerBound.hpp"

#include <chrono>
#include <optional>

namespace layer1_peel_kdn {

struct Result {
    layer1_lb::Result lower;  // witness always uses original IDs
    k_club_reduction::Result peel;
    std::vector<int> original_id;  // local -> original
    std::vector<int> local_id;     // original -> local, -1 for deleted vertices
    std::optional<exact_drop::Engine> index;
    double lb_ms = 0, peel_ms = 0, kdn_ms = 0;
};

// Input is a simple undirected graph with zero-based IDs.
inline Result build(const exact_drop::Graph& adj, int k) {
    using Clock = std::chrono::steady_clock;
    using Ms = std::chrono::duration<double, std::milli>;
    if (k < 2 || k > 1000000) throw std::invalid_argument("KDN requires 2 <= k <= 1000000");
    Result r;
    const auto start = Clock::now();
    r.lower = layer1_lb::compute(adj, k);
    const auto after_lb = Clock::now();
    r.lb_ms = Ms(after_lb - start).count();
    r.peel = k_club_reduction::reduce_cert_peel(adj, k, r.lower.bound);
    const auto after_peel = Clock::now();
    r.peel_ms = Ms(after_peel - after_lb).count();
    if (r.peel.timed_out || !r.peel.remaining) return r;

    // Compact in original ID order to preserve deterministic tie-breaking.
    r.local_id.assign(adj.size(), -1);
    r.original_id.reserve(r.peel.remaining);
    for (int v = 0; v < static_cast<int>(adj.size()); ++v) {
        if (!r.peel.alive[v]) continue;
        r.local_id[v] = static_cast<int>(r.original_id.size());
        r.original_id.push_back(v);
    }
    exact_drop::Graph residual(r.peel.remaining);
    for (int v : r.original_id) {
        auto& row = residual[r.local_id[v]];
        for (int w : adj[v]) {
            if (r.local_id[w] >= 0) row.push_back(r.local_id[w]);
        }
    }
    r.index.emplace(std::move(residual), k, exact_drop::Mode::Guard);
    r.index->build();
    r.kdn_ms = Ms(Clock::now() - after_peel).count();
    return r;
}

}  // namespace layer1_peel_kdn
