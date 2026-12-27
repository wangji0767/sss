#pragma once

#include "CleanDrop.hpp"
#include "KClubReduction.hpp"
#include "Layer1LowerBound.hpp"

namespace layer1_peel_drop {

struct Result {
    int initial_bound;
    int remaining;
    clean_drop::DropResult solution;
};

// The incumbent can contain peeled vertices. Keep its original IDs until
// a strictly larger witness is found in the surviving induced graph.
inline Result solve(const clean_drop::Graph& adj, int k) {
    auto seed = layer1_lb::compute(adj, k);
    auto peel = k_club_reduction::reduce_cert_peel(adj, k, seed.bound);
    if (peel.timed_out) throw std::runtime_error("Cert-Peel interrupted");

    clean_drop::DropResult best;
    if (peel.remaining) best = clean_drop::solve_drop(adj, k, peel.alive, seed.bound);
    if (best.club.empty()) {
        best.bound = seed.bound;
        best.club = std::move(seed.witness);
    }
    return {seed.bound, peel.remaining, std::move(best)};
}

}  // namespace layer1_peel_drop
