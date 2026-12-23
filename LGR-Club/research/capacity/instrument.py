"""Build an experimental executable from the current solver without editing src."""
from pathlib import Path
import subprocess
here=Path(__file__).resolve().parent
src=here.parents[1]/'src'
build=here.parents[1]/'build'/'loss'
build.mkdir(exist_ok=True,parents=True)
def edit(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)
ds=(src/'DSATUR.hpp').read_text()
ds=edit(ds,'int limit = std::numeric_limits<int>::max()', 'int limit = std::numeric_limits<int>::max(), int allowance = 0')
ds=edit(ds,'return run_dsatur_core(n, out_max_color, limit);','return run_dsatur_core(n, out_max_color, limit + allowance);')
(build/'DSATUR.hpp').write_text(ds)
s=(src/'main.cpp').read_text()
s=edit(s,'void Search(pair<int, int> op, Set &F, Set& U) {','''#include "hook.hpp"
void Search(pair<int, int> op, Set &F, Set& U) {
    ++nodes;''')
s=edit(s,'ctx.dsatur.solve(U.size(), ctx.edges, 1, current_chi, edges_count, limit);','''int cap = (F.size()+U.size()<=256 && limit>=0) ? extra : 0;
        const auto &colors=ctx.dsatur.solve(U.size(), ctx.edges, 1, current_chi, edges_count, limit,cap);''')
s=edit(s,'if(current_chi + 1 <= limit) {','''if(current_chi + 1 <= limit || (cap && current_chi+1<=limit+cap &&
            test_node(F,U,colors,current_chi+1))) {''')
s=edit(s,'if(g.V)BnB(g);','''const double b0=ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        fprintf(stderr,"STATS %lld %lld %lld %lld %lld %.8f\\n",nodes,attempts,cuts,evals,passes,ALGORITHM_CPU_TIME.elapsed_s()-b0);''')
(build/'main.cpp').write_text(s)
subprocess.run(['g++','-O3','-std=c++17','-DLGR_LEGACY_BNB','-march=native','-Wall','-Wextra','-I'+str(src),'-I'+str(here),str(build/'main.cpp'),'-o',str(build/'bench')],check=True)
# Reuse the repository's exhaustive-root driver to force nontrivial search.
driver=(src.parent/'tests/node_policy_driver.cpp').read_text()
driver=edit(driver,'#include "../src/main.cpp"','#include "main.cpp"')
driver=edit(driver,'    std::cout << "ANS:"','    std::cerr<<"STATS "<<nodes<<" "<<attempts<<" "<<cuts<<std::endl;\n    std::cout << "ANS:"')
(build/'check.cpp').write_text(driver)
subprocess.run(['g++','-O2','-std=c++17','-DLGR_LEGACY_BNB','-march=native','-I'+str(src),'-I'+str(here),str(build/'check.cpp'),'-o',str(build/'check')],check=True)
