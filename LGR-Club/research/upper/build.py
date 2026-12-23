"""Generate a benchmark copy with only an extra scalar upper bound at Search."""
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT / 'src'
BUILD = ROOT / 'build' / 'upper'


def replace(text, before, after):
    assert text.count(before) == 1, before
    return text.replace(before, after)


def build():
    BUILD.mkdir(parents=True, exist_ok=True)
    kdn = (SRC / 'BitKDN.hpp').read_text()
    at = '    FORCE_INLINE int get_n() const'
    kdn = replace(kdn, at, '''    uint64_t active_layer_word(int u, int d, int w) const {
        return layers_pool[(size_t(u) * (k_val + 1) + d) * stride + w] & active_mask[w];
    }
''' + at)
    (BUILD / 'BitKDN.hpp').write_text(kdn)
    ds = (SRC / 'DSATUR.hpp').read_text()
    ds = replace(ds, 'int limit = std::numeric_limits<int>::max()',
                 'int limit = std::numeric_limits<int>::max(), int extra = 0')
    ds = replace(ds, 'return run_dsatur_core(n, out_max_color, limit);',
                 'return run_dsatur_core(n, out_max_color, limit + extra);')
    (BUILD / 'DSATUR.hpp').write_text(ds)
    main = (SRC / 'main.cpp').read_text()
    at = 'void Search(pair<int, int> op, Set &F, Set& U) {'
    main = replace(main, at, '#include "hook.hpp"\n' + at + '\n    ++upper::nodes;')
    at = 'ctx.dsatur.solve(U.size(), ctx.edges, 1, current_chi, edges_count, limit);'
    main = replace(main, at, '''const bool enabled = upper::mode && Params.k <= 4 &&
                             ctx.bitkdn.get_n() <= 256 && limit >= 0;
        const int extra = enabled && upper::mode != 1 ? upper::gap : 0;
        const auto &colors = ctx.dsatur.solve(U.size(), ctx.edges, 1, current_chi, edges_count, limit, extra);
        if (enabled && current_chi+1 > limit &&
            (upper::mode == 1 || current_chi+1 <= limit+extra)) {
            const int ub = upper::node_bound(F,U,ctx.bitkdn,colors,current_chi+1,best_sz);
            if (ub <= best_sz) {
                BACK();
                return;
            }
        }''')
    main = replace(main, 'if(g.V)BnB(g);', '''const double cpu_before = ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        upper::report(ALGORITHM_CPU_TIME.elapsed_s() - cpu_before);''')
    (BUILD / 'main.cpp').write_text(main)
    driver = (ROOT / 'tests/node_policy_driver.cpp').read_text()
    driver = replace(driver, '#include "../src/main.cpp"', '#include "main.cpp"')
    driver = replace(driver, '    std::cout << "ANS:"', '    upper::report(0);\n    std::cout << "ANS:"')
    (BUILD / 'check.cpp').write_text(driver)
    for name in ('main', 'check'):
        subprocess.run(['g++', '-std=c++17', '-DLGR_LEGACY_BNB', '-march=native', '-O3', '-Wall', '-Wextra',
                        '-I'+str(HERE), '-I'+str(SRC), str(BUILD / (name+'.cpp')),
                        '-o', str(BUILD / name)], check=True)


if __name__ == '__main__':
    build()
