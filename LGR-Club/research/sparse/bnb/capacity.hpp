#pragma once
// Included immediately before Search() in the instrumented translation unit.
namespace cap {
const int mode = std::getenv("CLUB_CAP") ? std::atoi(std::getenv("CLUB_CAP")) : 0;
struct {
    long long nodes = 0, checks = 0, probes = 0, rejected = 0, cuts = 0, deep = 0;
} stats;
void report(double seconds) {
    fprintf(stderr, "CAP %lld %lld %lld %lld %lld %lld %.9f\n",
            stats.nodes, stats.checks, stats.probes, stats.rejected, stats.cuts, stats.deep, seconds);
}

template<int N>
struct Node {
    using Bits = std::bitset<N>;
    Bits adj[N], ball[N], active, fixed;
    int k = Params.k, L = best_sz;
    const int n = ctx.bitkdn.get_n();

    Node(const Set &F, const Set &U) {
        for (int i = 0; i < F.size(); ++i) fixed.set(F[i]);
        active = fixed;
        for (int i = 0; i < U.size(); ++i) active.set(U[i]);
        for (int v = active._Find_first(); v < n; v = active._Find_next(v)) {
            for (int w = 0; w < N/64; ++w) {
                auto a = ctx.bitkdn.active_layer_word(v, 1, w);
                auto b = a;
                for (int d = 2; d <= k; ++d)
                    b |= ctx.bitkdn.active_layer_word(v, d, w);
                adj[v] |= Bits(a) << (64*w);
                ball[v] |= Bits(b) << (64*w);
            }
            ball[v].set(v);
        }
    }

    // Original shared block, replacing walk overcounts by current exact ball sizes.
    Bits shared() const {
        int hub = active._Find_first();
        for (int v = hub; v < n; v = active._Find_next(v))
            if (adj[v].count() > adj[hub].count()) hub = v;
        Bits T = adj[hub];
        T.set(hub);
        if (int(T.count()) > L) return {};
        int a[N], p[N], next[N];
        for (int v = active._Find_first(); v < n; v = active._Find_next(v)) {
            a[v] = (T & ball[v]).count();
            p[v] = T[v] || int(ball[v].count()) <= L ? 0 : a[v];
        }
        for (int i = 0; i < k; ++i) {
            for (int v = active._Find_first(); v < n; v = active._Find_next(v)) {
                int best = p[v];
                for (int u = adj[v]._Find_first(); u < n && best < a[v]; u = adj[v]._Find_next(u))
                    best = max(best, p[u]);
                next[v] = min(a[v], best);
            }
            for (int v = active._Find_first(); v < n; v = active._Find_next(v)) p[v] = next[v];
        }
        Bits drop;
        for (int v = active._Find_first(); v < n; v = active._Find_next(v))
            if (p[v] + int(ball[v].count()) - a[v] <= L) drop.set(v);
        return drop;
    }

    // Test whether x can reach at least L+1 members in the induced graph on D.
    bool enough(int x, const Bits &D) const {
        Bits seen = adj[x] & D;
        seen.set(x);
        if (int(seen.count()) > L) return true;
        Bits front = seen;
        front.reset(x);
        for (int i = 1; i < k && front.any(); ++i) {
            Bits add;
            for (int y = front._Find_first(); y < n; y = front._Find_next(y)) add |= adj[y];
            front = (add & D) & ~seen;
            seen |= front;
            if (int(seen.count()) > L) return true;
        }
        return false;
    }

    // Conditional capacity of the entire domain if v is selected.
    bool impossible(int v, Bits D, bool induced) const {
        D &= ball[v];
        if (int(D.count()) <= L || (fixed & ~D).any()) return true;
        for (int pass = 0; pass < 3; ++pass) {
            auto size = D.count();
            for (int x = D._Find_first(); x < n; x = D._Find_next(x)) {
                if (int((ball[x] & D).count()) <= L || (induced && !enough(x, D))) {
                    if (fixed[x] || x == v) return true;
                    D.reset(x);
                    if (int(D.count()) <= L) return true;
                }
            }
            if (size == D.count()) break;
        }
        return false;
    }

    Bits probe(const Set &U) const {
        int order[N];
        for (int i = 0; i < U.size(); ++i) order[i] = U[i];
        auto smaller = [&](int a, int b) {
            return ctx.bitkdn.get_current_size(a) < ctx.bitkdn.get_current_size(b);
        };
        int count = mode == 6 ? min(U.size(), 2) :
                    (mode == 4 || mode == 5) ? min(U.size(), 8) : U.size();
        std::partial_sort(order, order + count, order + U.size(), smaller);
        Bits D = active;
        for (int i = 0; i < count; ++i) {
            if ((i & 31) == 0) check_time();
            int v = order[i];
            if ((D & ~ball[v]).none()) continue;
            ++stats.probes;
            if (impossible(v, D, mode != 2)) {
                D.reset(v);
                if (int(D.count()) <= L) break;
            }
        }
        return active & ~D;
    }

    bool run(const Set &U, int &tail) const {
        Bits drop = (mode == 1 || mode == 7) ? shared() : probe(U);
        stats.rejected += drop.count();
        if ((drop & fixed).any() || int(active.count() - drop.count()) <= L) {
            ++stats.cuts;
            return true;
        }
        // Only proven candidate failures are visible to the solver. Reuse
        // its normal queue, incremental distance updates and checkpoint.
        for (int v = drop._Find_first(); v < n; v = drop._Find_next(v)) {
            assert(U.contains(v) && !ctx.inq[v]);
            ctx.inq[v] = 1;
            ctx.local_q[tail++] = v;
        }
        return false;
    }
};
bool filter(const Set &F, const Set &U, int &tail) {
    ++stats.checks;
    stats.deep += F.size() > 1;
    int n = ctx.bitkdn.get_n();
    if (n <= 64) return Node<64>(F,U).run(U,tail);
    if (n <= 128) return Node<128>(F,U).run(U,tail);
    return Node<256>(F,U).run(U,tail);
}
} // namespace cap
