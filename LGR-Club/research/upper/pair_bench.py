"""Ablate reduction and BnB independently in a temporary instrumented build."""
import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'research/capacity'))
from samples import generate


def compile_solver(folder):
    source = (root/'src/main.cpp').read_text()
    def edit(before, after):
        nonlocal source
        assert source.count(before) == 1, before
        source = source.replace(before, after)

    edit('struct SolverParams {', '''const int pair_variant = std::atoi(std::getenv("PAIR_VARIANT"));
long long visits = 0;
struct SolverParams {''')
    edit('    return ctx.bound.prune_root(', '''    if (!(pair_variant & 1))
        return ctx.bound.prune<32,false>(g.adj,Params.k,{u},std::move(nodes),best_sz,
            [&](int v){return kdn.get_current_size(v);}, kdn.bound_scratch()) ? best_sz : cur_sz;
    return ctx.bound.prune_root<32,false>(''')
    hook = 'void Search(pair<int, int> op, Set &F, Set& U) {'
    edit(hook, hook+'\n    ++visits;')
    start = source.index('ctx.bound.prune(ctx.bitkdn.adjacency()')
    end = source.index('reject)', start) + len('reject)')
    call = source[start:end]
    # Keep the historical pairs experiment independent of the joint probe.
    pairs = call.replace('.prune(','.prune<1,true,false>(')
    edit(call, '(pair_variant & 2) ? '+pairs+' : '+call.replace('.prune(','.prune<32,false>('))
    edit('        if(g.V)BnB(g);', '''        const double init_cpu = ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        fprintf(stderr,"STAGES %lld %.7f %.7f\\n",visits,init_cpu,
                ALGORITHM_CPU_TIME.elapsed_s()-init_cpu);''')
    cpp = folder/'compare.cpp'
    cpp.write_text(source)
    exe = folder/'compare'
    subprocess.run(['g++','-std=c++17','-O3','-mavx2','-mbmi','-mbmi2','-mpopcnt',
                    '-mlzcnt','-DLGR_NO_POWER','-I',root/'src',cpp,'-o',exe],check=True)
    return exe


def compare(file, k, repeats=1, variants=(0,1,2,3), preprocess=False):
    answers = set()
    for rep in range(repeats):
        for v in variants[rep:] + variants[:rep]:
            cmd = ['/usr/bin/time','-f','RSS %M',exe,file,'-k',str(k),'-quiet','-time','6']
            if preprocess:
                cmd.append('-preprocess-only')
            r = subprocess.run(cmd,env=dict(os.environ,LGR_KDN='batch',PAIR_VARIANT=str(v)),
                               check=True,timeout=20,text=True,capture_output=True)
            f = dict(re.findall(r'^(OUT|GV|ANS|CPU_TIME):(.+)$',r.stdout,re.M))
            red = re.search(r'checked=(\d+),deleted=(\d+),failed=.*?,time=([\d.]+)',r.stdout)
            stages = re.search(r'STAGES (\d+) ([\d.]+) ([\d.]+)',r.stderr)
            assert red and f['OUT'] in ('accept','preprocess','time_out'), r.stdout
            if f['OUT']=='accept':
                answers.add(f['ANS'])
                assert len(answers)==1, (file,k,answers)
            writer.writerow([file.stem,k,rep,('old','reduce','bnb','both')[v],
                             f['OUT'],f.get('ANS'),f.get('GV'),*red.groups(),
                             *(stages.groups() if stages else ('','','')),
                             f['CPU_TIME'],re.search(r'RSS (\d+)',r.stderr)[1]])
            sys.stdout.flush()


with tempfile.TemporaryDirectory() as tmp:
    folder = Path(tmp)
    exe = compile_solver(folder)
    writer = csv.writer(sys.stdout)
    writer.writerow('graph k rep variant status answer remaining checked deleted reduction_wall nodes init_cpu search_cpu total_cpu peak_KiB'.split())
    data = root.parent/'instance/DIMACS'
    for f, k in generate(folder):
        compare(f,k,3)
    compare(data/'football.txt',3,3)
    compare(data/'data.txt',3)
    compare(data/'polblogs.txt',4)
    compare(data/'hep-th.txt',4,variants=(0,1,3))
    compare(data/'email.txt',3,variants=(0,1),preprocess=True)
