#pragma once

#include "ExactDropKDN.hpp"
#include "Layer1LowerBound.hpp"
#include "Layer1PeelDrop.hpp"

namespace club_improve {
using exact_drop::Graph;
using exact_drop::Word;
using V = std::vector<int>;

// A unit is a singleton or an outside edge. bad is -1 (no obstruction),
// a unique old endpoint, or -2 (at least two distinct obstructions).
struct Unit {
    int v, w, bad = -1;
};

class Exchange {
    const Graph& g;
    const int n, k;
    const V& initial;
    V in, seen, q;
    int epoch = 0;
    std::vector<Word> reach, tmp, near;
    long long credit;

    void mark(const V& c) {
        std::fill(in.begin(), in.end(), 0);
        for (int v : c) in[v] = 1;
    }

    // Reverse BFS from a tile of targets. Only domain vertices relay.
    // Outside endpoints receive bits but never propagate them.
    void spread(const V& domain, const V& targets, int off, bool save_near=false) {
        std::fill(reach.begin(), reach.end(), 0);
        for (int j=0; j<64 && off+j<int(targets.size()); ++j)
            reach[targets[off+j]] = Word(1) << j;
        for (int d=1; d<=k; ++d) {
            tmp=reach;
            credit-=n;
            for (int x:domain) if (reach[x]) {
                credit-=static_cast<long long>(g[x].size());
                for (int y:g[x]) tmp[y]|=reach[x];
            }
            reach.swap(tmp);
            if (save_near && d==k-1) near=reach;
        }
    }

    static Word mask(int len) {
        return len >= 64 ? ~Word(0) : (Word(1) << len)-1;
    }

    bool valid(const V& c) {
        for (int i = 0; i < int(c.size()); i += 64) {
            spread(c,c,i);
            Word all = mask(int(c.size())-i);
            for (int v : c) if (reach[v] != all) return false;
        }
        return true;
    }

    std::vector<Unit> defects(const V& c) {
        mark(c);
        std::vector<Unit> units;
        for (int v = 0; v < n; ++v) if (!in[v]) {
            if (initial[v] <= int(c.size())) continue;
            units.push_back({v,-1});
            for (int w : g[v]) if (v<w && !in[w] && initial[w]>int(c.size()))
                units.push_back({v,w});
        }
        for (int i = 0; i < int(c.size()) && !units.empty(); i += 64) {
            spread(c,c,i,true);
            Word all = mask(int(c.size())-i);
            std::size_t write = 0;
            for (Unit a : units) {
                Word miss = ~reach[a.v];
                if (a.w >= 0) {
                    miss = (miss & ~near[a.w]) | (~reach[a.w] & ~near[a.v]);
                }
                miss &= all;
                if (miss) {
                    if (a.bad >= 0 || (miss & (miss-1))) continue;
                    a.bad = c[i+__builtin_ctzll(miss)];
                }
                units[write++] = a;
            }
            units.resize(write);
        }
        return units;
    }

    // A newly inserted vertex must reach the entire trial set. Old-old
    // distances are checked separately when a vertex is removed.
    bool covers(int s, int size) {
        if (epoch == std::numeric_limits<int>::max()) {
            std::fill(seen.begin(),seen.end(),0);
            epoch = 0;
        }
        seen[s] = ++epoch;
        q.clear();
        q.push_back(s);
        int h = 0;
        for (int d = 0; d < k && h < int(q.size()); ++d) {
            int end = int(q.size());
            while (h < end) {
                int x = q[h++];
                credit -= static_cast<long long>(g[x].size());
                for (int y : g[x]) if (in[y] && seen[y] != epoch) {
                    seen[y] = epoch;
                    q.push_back(y);
                    if (int(q.size()) == size) return true;
                }
            }
        }
        return int(q.size()) == size;
    }

    bool step(V& c) {
        auto units = defects(c);
        std::vector<long long> popularity(n+1);
        for (auto a : units) popularity[a.bad+1] += 1+(a.w>=0);
        std::sort(units.begin(),units.end(),[&](Unit a, Unit b) {
            if (a.bad != b.bad) {
                if (a.bad < 0 || b.bad < 0) return a.bad < b.bad;
                if (popularity[a.bad+1] != popularity[b.bad+1])
                    return popularity[a.bad+1] > popularity[b.bad+1];
                return a.bad < b.bad;
            }
            if ((a.w<0) != (b.w<0)) return a.w>=0;
            if (initial[a.v]!=initial[b.v]) return initial[a.v]>initial[b.v];
            return a.v!=b.v ? a.v<b.v : a.w<b.w;
        });
        for (std::size_t h=0; h<units.size();) {
            const int p = units[h].bad;
            if (p>=0 && popularity[p+1]<2) break;
            V trial;
            for (int v : c) if (v!=p) trial.push_back(v);
            mark(trial);
            while (h<units.size() && units[h].bad==p) {
                auto a = units[h++];
                bool add_v = !in[a.v], add_w = a.w>=0 && !in[a.w];
                if (!add_v && !add_w) continue;
                const int size = int(trial.size()) + add_v + add_w;
                if (add_v) in[a.v]=1;
                if (add_w) in[a.w]=1;
                if ((!add_v || covers(a.v,size)) && (!add_w || covers(a.w,size))) {
                    if (add_v) trial.push_back(a.v);
                    if (add_w) trial.push_back(a.w);
                } else {
                    if (add_v) in[a.v]=0;
                    if (add_w) in[a.w]=0;
                }
            }
            if (trial.size()>c.size() && (p<0 || valid(trial))) {
                c.swap(trial);
                return true;
            }
            if (credit<=0) break;
        }
        return false;
    }

    // For larger coalitions, allow every vertex in domain as a relay.
    // The targets are still only the old club. A bad old-old pair is fatal;
    // every other failed endpoint can be removed simultaneously.
    bool coalition(V& c) {
        mark(c);
        V domain=c, bad(n,-1), pop(n+1);
        for (int x=0;x<n;++x)
            if (!in[x] && initial[x]>int(c.size())) domain.push_back(x);
        if (domain.size()==c.size()) return false;
        for (int i=0;i<int(c.size());i+=64) {
            spread(domain,c,i);
            for (int x:domain) if (!in[x]) {
                Word miss=mask(int(c.size())-i)&~reach[x];
                if (miss) bad[x]=(bad[x]!=-1 || (miss&(miss-1))) ? -2 : c[i+__builtin_ctzll(miss)];
            }
        }
        for (int x:domain) if (!in[x] && bad[x]>=-1) ++pop[bad[x]+1];
        V order;
        if (pop[0]) order.push_back(-1);
        for (int p:c) if (pop[p+1] && pop[p+1]+pop[0]>1) order.push_back(p);
        std::sort(order.begin(),order.end(),[&](int a,int b){
            if (a<0 || b<0) return a<b;
            return pop[a+1]!=pop[b+1] ? pop[a+1]>pop[b+1] : a<b;
        });
        for (int p:order) {
            V old;
            for (int x:c) if (x!=p) old.push_back(x);
            V trial=old;
            for (int x:domain) if (!in[x] && (bad[x]==-1 || bad[x]==p)) trial.push_back(x);
            V fail(n);
            while (trial.size()>c.size()) {
                bool impossible=false;
                for (int i=0;i<int(old.size());i+=64) {
                    spread(trial,old,i);
                    Word all=mask(int(old.size())-i);
                    for (int x:trial) if (reach[x]!=all) {
                        if (in[x]) impossible=true;
                        fail[x]=1;
                    }
                    if (impossible) break;
                }
                if (impossible) break;
                auto end=std::remove_if(trial.begin()+old.size(),trial.end(),[&](int x){return fail[x];});
                if (end==trial.end()) {
                    // Only new-new pairs may still fail. Discard the most
                    // conflicting outsider and restore endpoint closure.
                    std::fill(fail.begin(),fail.end(),0);
                    for (int i=int(old.size());i<int(trial.size());i+=64) {
                        spread(trial,trial,i);
                        Word all=mask(int(trial.size())-i);
                        for (int x:trial) if (!in[x]) fail[x]+=__builtin_popcountll(all&~reach[x]);
                    }
                    auto worst=std::max_element(trial.begin()+old.size(),trial.end(),
                        [&](int a,int b){return fail[a]<fail[b];});
                    if (!fail[*worst]) {
                        c.swap(trial);
                        return true;
                    }
                    trial.erase(worst);
                    std::fill(fail.begin(),fail.end(),0);
                } else trial.erase(end,trial.end());
                if (credit<=0) return false;
            }
            if (credit<=0) return false;
        }
        return false;
    }

    // Odd diameter: score edges by a union bound, then inspect the most
    // promising centers first. B_{r-1} of either endpoint lies in both balls.
    void edges(V& c) {
        const int r=k/2;
        V ball(n), inner(n);
        auto bfs=[&](int x,int y) {
            q.clear();
            if (epoch==std::numeric_limits<int>::max()) {
                std::fill(seen.begin(),seen.end(),0);
                epoch=0;
            }
            seen[x]=++epoch;
            q.push_back(x);
            if (y>=0) { seen[y]=epoch; q.push_back(y); }
            int h=0;
            for (int d=0;d<r;++d) {
                int end=int(q.size());
                if (d==r-1 && y<0) inner[x]=end;
                while (h<end) {
                    int v=q[h++];
                    credit-=static_cast<long long>(g[v].size());
                    for (int z:g[v]) if (seen[z]!=epoch) {
                        seen[z]=epoch;
                        q.push_back(z);
                    }
                }
            }
            return int(q.size());
        };
        for (int x=0;x<n;++x) {
            if (credit<=0) return;
            ball[x]=bfs(x,-1);
        }
        struct Center {int x,y,ub;};
        std::vector<Center> pairs;
        for (int x=0;x<n;++x) for (int y:g[x]) if (x<y) {
            int ub=int(std::min<long long>(n,static_cast<long long>(ball[x])+ball[y]-std::max(inner[x],inner[y])));
            if (ub>int(c.size())) pairs.push_back({x,y,ub});
        }
        std::sort(pairs.begin(),pairs.end(),[](Center a,Center b){
            if (a.ub!=b.ub) return a.ub>b.ub;
            return a.x!=b.x ? a.x<b.x : a.y<b.y;
        });
        for (auto a:pairs) {
            if (a.ub<=int(c.size()) || credit<=0) break;
            if (bfs(a.x,a.y)>int(c.size())) c=q;
        }
    }

public:
    Exchange(const Graph& graph, int radius, const exact_drop::EngineResult& er)
        : g(graph), n(int(g.size())), k(radius), initial(er.init_k_size),
          in(n), seen(n), reach(n), tmp(n), near(n), credit(er.stats.visits) {
        if (initial.size()!=g.size()) throw std::invalid_argument("missing initial ball sizes");
    }

    void run(V& c, bool centers=true) {
        // Even diameters use exact best balls. At radius one a clique
        // expansion needs just one hop. Larger odd radii use edge bounds.
        if (centers && (k%2==0 || k/2==1)) {
            auto seed = layer1_lb::compute(g,k);
            if (seed.witness.size()>c.size()) c.swap(seed.witness);
        }
        if (centers && k%2) edges(c);
        // One local pass is unconditional. Extra searches share the actual
        // number of Guard visits as a scan budget, never a validity cutoff.
        while (int(c.size())<n) {
            if (!step(c) && (credit<=0 || !coalition(c))) break;
            if (credit<=0) break;
        }
    }
};

inline void improve(const Graph& g, int k, const exact_drop::EngineResult& er, V& c) {
    Exchange(g,k,er).run(c);
}

inline exact_drop::DropResult solve(const Graph& g, int k) {
    return exact_drop::solve_drop(g, k, std::vector<std::uint8_t>(g.size(), 1),
                                  0, exact_drop::Mode::Guard, true, improve);
}

// Compatibility entry for callers of the Layer1 + Cert-Peel pipeline.
inline exact_drop::DropResult solve_after_peel(const Graph& g, int k) {
    auto best = layer1_peel_drop::solve(g, k).solution;
    exact_drop::Stats stats;
    stats.batches = best.batches;
    stats.refreshed = best.refreshed;
    return {std::move(best.club), best.bound, stats};
}
} // namespace club_improve
