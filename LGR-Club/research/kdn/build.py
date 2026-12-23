"""Compile isolated ablations. Fail on source drift instead of silently comparing identical code."""
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / 'build/kdn'
OUT.mkdir(parents=True, exist_ok=True)
s = (ROOT / 'src/KDN.hpp').read_text()


def edit(a, b):
    global s
    if s.count(a) != 1:
        raise ValueError((a, s.count(a)))
    s = s.replace(a, b)


edit('    enum class Mode', '''    bool directed=false, no_filter=false, plain=false, forward_only=false;
#ifdef KDN_STATS
public:
    uint64_t stats[7] = {};
private:
#endif
    enum class Mode''')
edit('        if (!name ||', '''        directed = name && !strcmp(name,"directed");
        no_filter = directed || (name && !strcmp(name,"half"));
        plain = name && !strcmp(name,"pull");
        forward_only = name && !strcmp(name,"forward");
        if (no_filter) mode = Mode::Batch;
        else if (plain || forward_only) mode = Mode::Cone;
        else if (!name ||''')
# Directed streaming baseline. Each (source,target) updates only the
# target histogram. Same live adjacency and push/pull schedule as batch.
edit('i <= k / 2;', 'i <= (directed ? k-1 : k/2);')
edit('            if (i > 1) {', '            if (i > 1 && !no_filter) {')
edit('        list_counts[size_t(a) * (k + 1) + d] += delta;', '''        if (!directed) {
            list_counts[size_t(a) * (k + 1) + d] += delta;
            k_degree[a] += delta;
        }''')
edit('        k_degree[a] += delta;\n        k_degree[b]', '        k_degree[b]')
edit('if (t < 2*i)', 'if (t < (directed ? i+1 : 2*i))')
edit('int p = first+1; p < end_of_ball[t-i]', 'int p = directed ? 1 : first+1; p < end_of_ball[t-i]')
edit('uint64_t earlier = p-first', 'uint64_t earlier = directed || p-first')
# Keep memoized demand evaluation; ablate the two parent bounds separately.
edit('if (j > i) missing', 'if (!plain && j > i) missing')
edit('known = j > i ?', 'known = !plain && !forward_only && j > i ?')
edit('if (j > i && t < k) need', 'if (!plain && !forward_only && j > i && t < k) need')
edit('if (!any) break;', 'if (!plain && !any) break;')
edit('                const int width = std::min(64, stop - first);', '''                const int width = std::min(64, stop - first);
#ifdef KDN_STATS
                stats[0] += width;
                ++stats[1];
#endif''')
edit('        for (int w : compact_adj_storage[v]) {', '''        for (int w : compact_adj_storage[v]) {
#ifdef KDN_STATS
            ++stats[2];
#endif''')
edit('                    const uint64_t found = known', '''#ifdef KDN_STATS
                    if (need) {
                        ++stats[3];
                        stats[4] += __builtin_popcountll(need);
                        if (j > i) {
                            stats[5] += __builtin_popcountll(need);
                            if (!plain && !forward_only) {
                                assert(!(twice & need));
                                twice |= once & need;
                                once |= need;
                            }
                        }
                    }
                    if (known && j > i) stats[6] += __builtin_popcountll(known);
#endif
                    const uint64_t found = known''')
edit('                for (int t = d; t <= k; ++t) {', '''#ifdef KDN_STATS
                uint64_t once = 0, twice = 0;
#endif
                for (int t = d; t <= k; ++t) {''')
(OUT / 'instrumented.hpp').write_text(s)
for name, flags in [('ablate', []), ('counters', ['-DKDN_STATS'])]:
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-include',str(OUT/'instrumented.hpp'),
                    '-DKDN_EXPERIMENT', *flags, str(HERE/'replay.cpp'),'-o',str(OUT/name)], check=True)
subprocess.run(['g++','-std=c++17','-O3','-DKDN_STATS','-include',str(OUT/'instrumented.hpp'),
                str(HERE/'witness.cpp'),'-o',str(OUT/'witness')], check=True)
subprocess.run([OUT/'witness'],check=True)
