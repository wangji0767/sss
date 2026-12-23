"""Compare search bounds after identical stage-one reductions."""
import csv
import os
import re
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'research/capacity'))
from samples import generate


def extra(folder):
    # Same instances as extra.py, without importing its benchmark driver.
    for k,n,p in [(2,135,.104),(2,165,.085),(3,140,.045),(3,180,.034),(4,170,.026),(4,225,.019)]:
        for seed in (2901,2902):
            rng = random.Random(seed)
            edges = [(i,j) for i in range(n) for j in range(i) if rng.random()<p]
            file = folder/f'extra_{k}_{n}_{seed}.txt'
            file.write_text(f'{n} {len(edges)}\n'+''.join(f'{i+1} {j+1}\n' for i,j in edges))
            yield file,k


def build(folder, name):
    source = (root/'src/main.cpp').read_text()
    hook = 'void Search(pair<int, int> op, Set &F, Set& U) {'
    assert source.count(hook) == 1
    source = source.replace(hook, 'long long nodes = 0;\n'+hook+'\n    ++nodes;')
    source = source.replace('        if(g.V)BnB(g);', '''        const double start_search = ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        fprintf(stderr,"SEARCH %lld %.8f\\n",nodes,ALGORITHM_CPU_TIME.elapsed_s()-start_search);''')
    flags = [] if name == 'color' else ['-DLGR_NO_POWER']
    driver = variants[1] if name == 'audit' else name
    calls = {'pairs': 'prune<1,true,false>', 'fixed': 'prune<1,true,true,false>', 'relay': 'prune'}
    if driver in calls:
        call = 'ctx.bound.prune(ctx.bitkdn.adjacency()'
        assert source.count(call) == 1
        source = source.replace(call,call.replace('prune',calls[driver]))
        if driver != 'relay':
            source = source.replace('ctx.bound.prune_root(', 'ctx.bound.prune_root<32,false>(')
    if name == 'audit':
        # Only the baseline driver can actually prune or enqueue exclusions.
        source = source.replace('#include "StreamingBound.hpp"',
                                '#include "StreamingBound.hpp"\n#include "DSATUR.hpp"')
        anchor = 'long long nodes = 0;'
        source = source.replace(anchor,anchor+'''
long long cuts[2][2][8] = {};
DSATUR::Solver audit_color;
''')
        anchor = f'if (ctx.bound.{calls[driver]}(ctx.bitkdn.adjacency()'
        start = source.index(anchor)
        end = source.index('reject)) {', start) + len('reject)) {')
        call = source[start+4:end-3]
        source = source[:start]+'''int chi = 0;
        audit_color.solve_candidates(U,ctx.bitkdn,F.size(),chi,best_sz-F.size());
        const bool color = chi+1 <= best_sz-F.size();
        const bool probe = ctx.bound.'''+calls[variants[2]]+'''(ctx.bitkdn.adjacency(),Params.k,fixed,
                    candidates,best_sz,[&](int x){return ctx.bitkdn.get_current_size(x);},
                    ctx.bitkdn.bound_scratch());
        const bool baseline = '''+call+''';
        ++cuts[F.size()>1][F.size()+U.size()>64][color+2*baseline+4*probe];
        if (baseline) {'''+source[end:]
        anchor = 'if(g.V)BnB(g);'
        source = source.replace(anchor,anchor+'''
        for (auto &by_fixed: cuts) for (auto &by_size: by_fixed) {
            fprintf(stderr,"CUTS");
            for (auto x: by_size) fprintf(stderr," %lld",x);
            fprintf(stderr,"\\n");
        }''')
    cpp = folder/(name+'.cpp')
    cpp.write_text(source)
    cmd = ['g++','-std=c++17','-O3','-mavx2','-mbmi','-mbmi2','-mpopcnt',
           '-mlzcnt',*flags,'-I',root/'src',cpp,'-o',folder/name]
    return subprocess.Popen(cmd)


def run(folder, file, k, repeats):
    if audit:
        cmd = [folder/'audit',file,'-k',str(k),'-quiet','-disable-stage2','-time','30']
        r = subprocess.run(cmd,env=dict(os.environ,LGR_KDN='batch'),text=True,
                           capture_output=True,timeout=45,check=True)
        counts = re.findall(r'^CUTS (.+)$',r.stderr,re.M)
        assert len(counts) == 4 and 'OUT:accept' in r.stdout
        for i,row in enumerate(counts):
            writer.writerow([file.stem,k,i//2,i%2,*row.split()])
        return
    answers, sizes = set(), set()
    names = variants
    times = {name: [] for name in names}
    visits = {}
    for rep in range(repeats):
        for name in names[rep%3:]+names[:rep%3]:
            cmd = ['/usr/bin/time','-f','RSS %M',folder/name,file,'-k',str(k),
                   '-quiet','-time','10','-disable-stage2']
            r = subprocess.run(cmd,env=dict(os.environ,LGR_KDN='batch'),
                               check=True,timeout=30,text=True,capture_output=True)
            f = dict(re.findall(r'^(OUT|GV|ANS|CPU_TIME):(.+)$',r.stdout,re.M))
            stats = re.search(r'SEARCH (\d+) ([\d.]+)',r.stderr)
            assert f['OUT']=='accept' and stats, (file,name,r.stdout,r.stderr)
            answers.add(f['ANS'])
            sizes.add(f['GV'])
            assert len(answers)==len(sizes)==1, (file,k,answers,sizes)
            visits[name] = int(stats[1])
            times[name].append(float(stats[2]))
            writer.writerow([file.stem,k,rep,name,f['ANS'],f['GV'],*stats.groups(),
                             f['CPU_TIME'],re.search(r'RSS (\d+)',r.stderr)[1]])
            sys.stdout.flush()
    print(file.stem,*(f'{visits[n]}/{median(times[n]):.5f}' for n in names), file=sys.stderr)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        audit = '--audit' in sys.argv
        relay = '--relay' in sys.argv
        roots = '--roots' in sys.argv
        if roots and (not relay or audit):
            sys.exit('Use --roots together with --relay and without --audit')
        variants = ['color','fixed','relay'] if relay else ['color','pairs','fixed']
        names = ['audit'] if audit else variants[1:] if roots else variants
        builds = [build(folder,name) for name in names]
        for proc in builds:
            if proc.wait():
                raise RuntimeError('benchmark compilation failed')
        writer = csv.writer(sys.stdout, lineterminator='\n')
        if audit:
            _, base, new = variants
            writer.writerow(f'graph k multi_fixed over64 none color {base} color_{base} {new} color_{new} {base}_{new} all'.split())
        elif roots:
            writer.writerow('graph k variant remaining checked deleted cpu'.split())
        else:
            writer.writerow('graph k rep variant answer remaining nodes search_cpu total_cpu peak_KiB'.split())
        data = root.parent/'instance/DIMACS'
        tasks = [*generate(folder),(data/'football.txt',3),(data/'data.txt',3)]
        if relay:
            tasks.extend(extra(folder))
        if roots:
            tasks.extend([(data/'polblogs.txt',4),(data/'hep-th.txt',4),(data/'email.txt',3)])
        for file,k in tasks:
            if not roots:
                run(folder,file,k,3)
                continue
            for name in names:
                r = subprocess.run([folder/name,file,'-k',str(k),'-preprocess-only','-quiet','-time','12'],
                                   env=dict(os.environ,LGR_KDN='batch'),timeout=30,
                                   text=True,capture_output=True,check=True)
                f = dict(re.findall(r'^(OUT|GV|CPU_TIME):(.+)$',r.stdout,re.M))
                red = re.search(r'checked=(\d+),deleted=(\d+)',r.stdout)
                assert red and f['OUT']=='preprocess', r.stdout
                writer.writerow([file.stem,k,name,f['GV'],*red.groups(),f['CPU_TIME']])
