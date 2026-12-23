#pragma once
#include <algorithm>
#include <vector>
#include "KDN.hpp"

// Threshold version of the first-selected-candidate bound. IDs belong to
// the caller's graph. Only the current BFS or source batch is needed.
class StreamingBound {
    using Rows = std::vector<std::vector<int>>;
    using Mask = std::vector<unsigned char>;
    Mask suffix, domain, seen;
    std::vector<int> queue, members;

    void prepare(const Rows& graph) {
        if (graph.size() > suffix.size()) {
            suffix.resize(graph.size());
            domain.resize(graph.size());
            seen.resize(graph.size());
        }
    }

    // Leave the visited set in seen until the next scan.
    int ball(const Rows& graph, int k, int source, const Mask& allowed, int stop) {
        for (int v : queue) seen[v] = 0;
        queue.clear();
        queue.push_back(source);
        seen[source] = 1;
        size_t head = 0;
        for (int d = 0; d < k && head < queue.size(); ++d) {
            const size_t end = queue.size();
            while (head < end) {
                if (head && (head & 1023) == 0) check_time();
                for (int v : graph[queue[head++]]) {
                    if (!allowed[v] || seen[v]) continue;
                    // Layer k cannot supply the penultimate vertex on
                    // a path of length at most k from this source.
                    seen[v] = d+1 == k ? 2 : 1;
                    queue.push_back(v);
                    if (int(queue.size()) >= stop) return int(queue.size());
                }
            }
        }
        return int(queue.size());
    }

    // Pack disjoint conflicts across source blocks. The search variant
    // also takes a third mutually incompatible vertex when one is available.
    // Only endpoint marks survive the block.
    template<bool Joint>
    int pack_conflicts(const uint64_t* reached, int start, int width, int needed) {
        uint64_t free = 0;
        for (int j=0; j<width; ++j)
            if (!domain[members[start+j]]) free |= uint64_t(1)<<j;
        for (int i=0; free && i<int(members.size()); ++i) {
            const int x = members[i];
            if (domain[x]) continue;
            const uint64_t choices = free & ~reached[x];
            if (!choices) continue;
            const int j = __builtin_ctzll(choices);
            const int y = members[start+j];
            domain[x] = domain[y] = 1;
            if (!--needed) return 0;
            free &= ~(uint64_t(1)<<j);
            if (i >= start && i < start+width)
                free &= ~(uint64_t(1)<<(i-start));
            if constexpr (!Joint) continue;
            const uint64_t third = choices & ~reached[y];
            if (third) {
                domain[members[start+__builtin_ctzll(third)]] = 1;
                free &= ~(third & -third);
                if (!--needed) return 0;
            }
        }
        return needed;
    }

    // A completion needs 'need' pairwise compatible optional vertices.
    // Test only the current source word. Unknown (including budget exhaustion)
    // is a pass, and no temporary choice escapes into the search state.
    bool can_extend(const uint64_t* reached, uint64_t pool, int need, int& budget) const {
        while (need > 1) {
            if (__builtin_popcountll(pool) < need) return false;
            if (--budget < 0) return true;
            // Greedy disjoint conflict certificates within this word.
            int slack = __builtin_popcountll(pool)-need;
            for (uint64_t free=pool; free;) {
                const int x = members[__builtin_ctzll(free)];
                free &= free-1;
                const uint64_t choices = free & ~reached[x];
                if (!choices) continue;
                if (--slack < 0) return false;
                free ^= choices & -choices;
                const uint64_t third = choices & ~reached[members[__builtin_ctzll(choices)]];
                if (third) {
                    if (--slack < 0) return false;
                    free ^= third & -third;
                }
            }
            uint64_t pivot = 0, neighbors = 0;
            int minimum = __builtin_popcountll(pool);
            const uint64_t before = pool;
            for (uint64_t bits=pool; bits; bits &= bits-1) {
                const uint64_t bit = bits & -bits;
                const uint64_t row = reached[members[__builtin_ctzll(bits)]] & pool;
                const int count = __builtin_popcountll(row);
                // Closed support includes the vertex itself.
                if (count < need) pool ^= bit;
                else if (count < minimum) {
                    minimum = count;
                    pivot = bit;
                    neighbors = row;
                }
            }
            if (pool != before) continue;
            if (!pivot) return true;
            if (can_extend(reached, neighbors ^ pivot, need-1, budget)) return true;
            pool ^= pivot;
        }
        return need <= 0 || pool;
    }

    // R[y] contains the sources that may coexist with y. If mandatory
    // f cannot reach y in k-1 steps, some neighbor z of y must be within
    // k-1 steps of f AND coexist with every selected source. The previous
    // propagation buffer still holds the exact (k-1)-step masks.
    void last_relay(const Rows& graph, int k, uint64_t f, uint64_t all,
                    uint64_t* reach, const uint64_t* prev) {
        const uint64_t near = prev[members[__builtin_ctzll(f)]];
        for (uint64_t far=all & ~near; far; far &= far-1) {
            const uint64_t self = far & -far;
            const int y = members[__builtin_ctzll(far)];
            uint64_t lost = reach[y] & ~self;
            if (k == 2) {
                // In one batch prev also gives the original closed adjacency.
                for (uint64_t z=prev[y] & near; z && lost; z &= z-1)
                    lost &= ~reach[members[__builtin_ctzll(z)]];
            } else {
                for (int z : graph[y]) if (prev[z] & f) {
                    lost &= ~reach[z];
                    if (!lost) break;
                }
            }
            // One-sided failure proves a symmetric conflict. Updating in
            // place can only remove further impossible pairs.
            reach[y] &= ~lost;
            for (; lost; lost &= lost-1)
                reach[members[__builtin_ctzll(lost)]] &= ~self;
        }
    }

    // In multi-block search the first choice v is mandatory. The
    // original suffix BFS put its distance-k layer last. Deletions
    // cannot shorten distances, so the old prefix remains a safe
    // superset of the available relays, even when v is outside the batch.
    void outer_layer(const Rows& graph, int start, uint64_t* reach) {
        for (int i=int(members.size())-1; i>=0; --i) {
            const int y = members[i];
            if (seen[y] != 2) break;
            uint64_t lost = reach[y];
            for (int z : graph[y]) if (seen[z] == 1) {
                lost &= ~reach[z];
                if (!lost) break;
            }
            if (!lost) continue;
            const unsigned j = unsigned(i-start);
            if (j < 64) lost &= ~(uint64_t(1)<<j);
            reach[y] &= ~lost;
            if (j < 64) {
                for (; lost; lost &= lost-1)
                    reach[members[start+__builtin_ctzll(lost)]] &= ~(uint64_t(1)<<j);
            }
        }
    }

    // For k=2 a mandatory vertex need not belong to this batch. Push
    // through its neighbors, retaining zero masks outside the domain.
    void push_two(const Rows& graph, int f, uint64_t* a, uint64_t* b) {
        for (int y : members) b[y] = 0;
        b[f] = a[f];
        for (int z : graph[f]) if (a[z]) {
            b[z] |= a[f];
            const uint64_t via = a[z] & a[f];
            for (int y : graph[z]) if (a[y]) b[y] |= via;
        }
        for (int y : members) a[y] &= b[y];
    }

    // One word per vertex holds a block of source IDs, never a whole
    // distance matrix. Each surviving vertex may miss at most n-L-1 sources
    // and must reach every mandatory vertex. All cuts in a pass are simultaneous.
    template<bool Pack, bool Joint=false, bool Paths=false>
    bool batch_possible(const Rows& graph, int k, int v, int lower,
                        KDN::BatchScratch work) {
        auto [a, b, missed, capacity] = work;
        // Zero outside the domain too, so adjacency scans need no membership test.
        std::fill_n(a,capacity,0);
        std::fill_n(b,capacity,0);
        for (int pass=0; pass<3; ++pass) {
            int n = int(members.size());
            const uint64_t limit = n-lower;
            // With one block the joint test does its own packing.
            const bool match = Pack && (Joint ? n > 64 && limit <= 2ULL*n/3
                                               : limit <= uint64_t(n/2));
            int needed = int(limit);
            for (int x : members) {
                missed[x] = 0;
                if (match) domain[x] = Joint && (x == v || suffix[x] == 2);
            }
            for (int start=0; start<n; start+=64) {
                check_time();
                const int width = std::min(64,n-start);
                const uint64_t all = ~uint64_t(0) >> (64-width);
                uint64_t required = 0;
                for (int x : members) a[x] = 0;
                for (int j=0; j<width; ++j) {
                    int x = members[start+j];
                    a[x] = uint64_t(1)<<j;
                    if (x == v || suffix[x] == 2) required |= a[x];
                }
                for (int step=0; step<k; ++step) {
                    for (int x : members) {
                        uint64_t mask = a[x];
                        if (mask != all)
                            for (int y : graph[x]) mask |= a[y];
                        b[x] = mask;
                    }
                    std::swap(a,b);
                }
                if constexpr (Paths) {
                    // Only use the small-domain kernel in global reduction.
                    // Search can also filter larger domains without retaining
                    // any row from a previous batch.
                    if (n <= 64) {
                        int left = k == 2 ? 3 : 1;
                        for (uint64_t bits=required; bits && left; bits &= bits-1, --left)
                            last_relay(graph,k,bits & -bits,all,a,b);
                    } else if (Joint && k > 2) {
                        outer_layer(graph,start,a);
                    } else if (Joint && k == 2) {
                        int left = 3;
                        for (int f : members) if (f == v || suffix[f] == 2) {
                            push_two(graph,f,a,b);
                            if (!--left) break;
                        }
                        // The packing and pivot routines expect closed masks.
                        for (int j=0; j<width; ++j)
                            a[members[start+j]] |= uint64_t(1)<<j;
                    }
                }
                int live = 0;
                for (int x : members) {
                    if ((a[x] & required) != required) missed[x] = limit;
                    missed[x] += __builtin_popcountll(all ^ a[x]);
                    if (missed[x] < limit) ++live;
                    else if (x == v || suffix[x] == 2) return false;
                    else if (Joint && match && !domain[x]) {
                        // Charge a forced omission only if no previous
                        // conflict certificate has already used this vertex.
                        domain[x] = 1;
                        if (!--needed) return false;
                    }
                }
                if (live <= lower) return false;
                if (match) {
                    needed = pack_conflicts<Joint>(a,start,width,needed);
                    if (!needed) return false;
                }
                if constexpr (Joint) {
                    // Probe only the first block. If many omissions are
                    // available outside it, the relaxation is usually loose.
                    if (!start && (live == n || pass == 2) && (n <= 64 || limit <= 42)) {
                        // Every mandatory vertex must reach every chosen
                        // optional vertex in this induced domain.
                        uint64_t pool = all ^ required;
                        for (int x : members)
                            if (x == v || suffix[x] == 2) pool &= a[x];
                        // Optimistically allow every vertex outside the word.
                        const int need = lower+1-(n-width)-__builtin_popcountll(required);
                        // Work limits affect strength only. Multi-block probes
                        // and larger radii had less payoff in the search ablation.
                        int budget = n > 64 ? 8 : (k == 2 ? 128 : 16);
                        if (!can_extend(a,pool,need,budget))
                            return false;
                    }
                }
            }
            int count = 0;
            for (int x : members) {
                if (missed[x] < limit) members[count++] = x;
                else {
                    a[x] = b[x] = 0;
                    domain[x] = 0;
                }
            }
            if (count == n) break;
            members.resize(count);
        }
        return true;
    }

    // If the first selected candidate is v, earlier candidates cannot
    // serve as intermediates. All solution paths stay in this suffix ball.
    template<int MinBatch, bool Pack, bool Joint, bool Paths>
    bool possible(const Rows& graph, int k, const std::vector<int>& fixed,
                  int v, int remaining, int lower, KDN::BatchScratch work) {
        check_time();
        int size = ball(graph,k,v,suffix,remaining);
        if (size <= lower) return false;
        for (int f : fixed) if (!seen[f]) return false;
        for (int x : members) domain[x] = 0;
        members = queue;
        // Bound the cost of clearing the borrowed arrays on small subdomains.
        if (work.size == graph.size() && size >= MinBatch && work.size <= 32ULL*size)
            return batch_possible<Pack,Joint,Paths>(graph,k,v,lower,work);
        for (int x : members) domain[x] = 1;

        // Intersect mandatory balls in the progressively smaller domain.
        // A removed vertex cannot occur in any improving completion.
        int scans = 0;
        for (int f : fixed) {
            if ((++scans & 63) == 0) check_time();
            if (ball(graph,k,f,domain,size) == size) continue;
            if (!seen[v]) return false;
            for (int x : fixed) if (!seen[x]) return false;
            for (int x : members) if (domain[x] && !seen[x]) {
                domain[x] = 0;
                if (--size <= lower) return false;
            }
        }
        // Threshold form of the h-index test with one label per vertex.
        // A survivor must reach at least lower+1 vertices, including itself.
        int supported = 0;
        for (int x : members) if (domain[x]) {
            if ((++scans & 63) == 0) check_time();
            if (ball(graph,k,x,domain,lower+1) > lower) {
                if (++supported > lower) return true;
            } else {
                if (x == v || suffix[x] == 2)
                    return false;
                domain[x] = 0;
                if (--size <= lower) return false;
            }
        }
        return false;
    }

public:
    struct Ignore { void operator()(int) const {} };

    // Reduction starts with a known closed root ball. Peel it once before
    // splitting into first choices. These removals are local to this root.
    template<int MinRoot=32, bool Paths=true, class BallSize>
    bool prune_root(const Rows& graph, int k, int root, std::vector<int> order,
                    int lower, BallSize ball_size, KDN::BatchScratch work) {
        if (int(order.size())+1 <= lower) return true;
        const bool local = work.size == graph.size() && int(order.size()) >= MinRoot &&
                           work.size <= 32ULL*(order.size()+1);
        if (local) {
            prepare(graph);
            for (int x : members) domain[x] = 0;
            members.reserve(order.size()+1);
            members = order;
            members.push_back(root);
            if (!batch_possible<true,false,Paths>(graph,k,root,lower,work)) return true;
            // Stable compaction keeps the mandatory root in the last slot.
            assert(members.back() == root);
            order.assign(members.begin(),members.end()-1);
        }
        return prune<1,true,false,Paths>(graph,k,{root},std::move(order),lower,ball_size,work,Ignore{},local);
    }

    // A positive answer is a proof. A negative answer is inconclusive.
    template<int MinBatch=1, bool Pack=true, bool Joint=Pack, bool Paths=Joint,
             class BallSize, class Reject=Ignore>
    bool prune(const Rows& graph, int k, const std::vector<int>& fixed,
               std::vector<int> order, int lower, BallSize ball_size,
               KDN::BatchScratch work = {}, Reject reject = {}, bool local_order = false) {
        if (int(fixed.size()) > lower) return false;
        prepare(graph);
        for (int x : fixed) suffix[x] = 2;
        for (int x : order) suffix[x] = 1;
        std::sort(order.begin(),order.end(),[&](int a,int b) {
            // Most conflicts in the last root pass first. Only sorting reads
            // this scratch data, which the next conditional pass overwrites.
            if (local_order && work.missed[a] != work.missed[b])
                return work.missed[a] > work.missed[b];
            int sa = ball_size(a), sb = ball_size(b);
            return sa == sb ? a < b : sa < sb;
        });
        int remaining = int(fixed.size() + order.size());
        bool excluded = true;
        for (int v : order) {
            if (remaining <= lower) break;
            if (ball_size(v) > lower && possible<MinBatch,Pack,Joint,Paths>(graph,k,fixed,v,remaining,lower,work)) {
                excluded = false;
                break;
            }
            // Every earlier first-choice case has failed. No improving
            // completion can contain v, even if a later case survives.
            reject(v);
            suffix[v] = 0;
            --remaining;
        }
        for (int x : fixed) suffix[x] = 0;
        for (int x : order) suffix[x] = 0;
        return excluded;
    }
};
