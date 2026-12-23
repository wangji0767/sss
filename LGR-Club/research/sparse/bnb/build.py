"""Instrument a build copy of Search and BitKDN. No changes to the release binary."""
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SRC = ROOT / 'src'
BUILD = ROOT / 'build' / 'path-bnb'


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

    main = (SRC / 'main.cpp').read_text()
    at = 'void Search(pair<int, int> op, Set &F, Set& U) {'
    main = replace(main, at, '#include "capacity.hpp"\n' + at + '\n    ++cap::stats.nodes;')
    at = '    while (head < tail) {\n        if ((head & 255) == 0) check_time();\n        int v = ctx.local_q[head++];'
    main = replace(main, at, '    bool capacity_done = false;\n    drain_queue:\n' + at)
    at = '    int limit = best_sz - F.size();'
    attempt = '''    // Mandatory reductions have reached a fixed point. Test at most once per node.
    if (!capacity_done && PHASE && !F.empty() && best_sz >= F.size() &&
        Params.k <= 4 && ctx.bitkdn.get_n() <= 256) {
        capacity_done = true;
        head = tail = 0;
        if (cap::filter(F, U, tail)) {
            BACK();
            return;
        }
        if (tail) goto drain_queue;
    }
'''
    main = replace(main, at, attempt.replace('PHASE', 'cap::mode > 0 && cap::mode <= 4') + at)
    at = '    int pick = Pick( U, 0);'
    main = replace(main, at, attempt.replace('PHASE', 'cap::mode >= 5') + at)
    main = replace(main, 'if(g.V)BnB(g);', '''const double cpu_before = ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        cap::report(ALGORITHM_CPU_TIME.elapsed_s() - cpu_before);''')
    (BUILD / 'main.cpp').write_text(main)
    driver = (ROOT / 'tests/node_policy_driver.cpp').read_text()
    driver = replace(driver, '#include "../src/main.cpp"', '#include "main.cpp"')
    driver = replace(driver, '    std::cout << "ANS:"', '    cap::report(0);\n    std::cout << "ANS:"')
    (BUILD / 'check.cpp').write_text(driver)
    for name in ('main', 'check'):
        subprocess.run(['g++', '-std=c++17', '-DLGR_LEGACY_BNB', '-march=native', '-O3', '-Wall', '-Wextra',
                        '-I'+str(HERE), '-I'+str(SRC), str(BUILD / (name+'.cpp')),
                        '-o', str(BUILD / name)], check=True)


if __name__ == '__main__':
    build()
