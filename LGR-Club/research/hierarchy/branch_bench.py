"""Instrument a temporary copy of the real solver. No production code changes."""
import csv
import os
import re
import random
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research/upper'))
from fixed_bench import generate, extra
from branch_check import instance
out = root/'build/branch_research'
exe = out/'probe'


def compile_probe():
    out.mkdir(exist_ok=True)
    source=(root/'src/main.cpp').read_text()
    def replace(a,b):
        nonlocal source
        assert source.count(a)==1, a
        source=source.replace(a,b)
    replace('void Search(pair<int, int> op, Set &F, Set& U) {', '''
long long visits=0, blocks=0, multi=0, cuts=0;
int method=0;
long long limitVisits;
void Search(pair<int, int> op, Set &F, Set& U, const vector<int>* omit=nullptr) {
    if(++visits>limitVisits) {fprintf(stderr,"COVER_REQUIRED\\n");exit(75);}''')
    replace('    if(op.second != -1) {','''    if (omit) for(int v:*omit) {
        assert(U.contains(v) && !ctx.inq[v]);
        ctx.local_q[tail++]=v;
        ctx.inq[v]=1;
    }
    if(op.second != -1) {''')
    index=(root/'src/SearchKDN.hpp').read_text()
    expose='    using SparseKDN::get_current_size;'
    assert index.count(expose)==1
    (out/'SearchKDN.hpp').write_text(index.replace(expose,expose+'\n    using SparseKDN::get_current_size_layer;'))
    gate='    if (F.size() <= best_sz) {'
    replace(gate, (Path(__file__).with_name('low_conflict.inc')).read_text()+
            '    if (!sparse_conflicts && F.size() <= best_sz) {')
    hook='    Search({pick, 1}, F, U);'
    replace(hook,'''    if(method>=3 && method!=10) {
        const int n=F.size()+U.size(), mx=n-ctx.bitkdn.get_current_size(pick);
        long long high=-1;
        for(int i=0;i<U.size();++i){
            const int v=U[i], conflicts=n-ctx.bitkdn.get_current_size(v);
            if(!conflicts) continue;
            const long long degree=ctx.bitkdn.get_current_size_layer(v,1);
            long long score;
            if(method==3 || method==4) score=conflicts>=mx-1 ? degree*(n+1)+conflicts : -1;
            else if(method==5 || method==6 || (method==9 && mx>2)) score=degree*conflicts;
            else score=degree;
            if(score>high) {high=score;pick=v;}
        }
    }
    if (method==1 || method==2 || method==4 || method==6 || method==8) {
        vector<int> group{pick}, pool;
        for(int i=0;i<U.size();++i) if(!within_k(pick,U[i])) pool.push_back(U[i]);
        assert(!pool.empty());
        while(!pool.empty()){
            int next=pool[0];
            for(int v:pool) if(ctx.bitkdn.layer_less(v,next)) next=v;
            group.push_back(next);
            pool.erase(remove_if(pool.begin(),pool.end(),
                        [&](int v){ return within_k(next,v); }),pool.end());
        }
        ++blocks;
        multi += group.size() >= 3;
        const int cap = F.size()+U.size()-int(group.size())+1;
        for(int v:group) {
            if(cap<=best_sz) {++cuts;break;}
            if(method!=1 && v!=group.back()){
                Search({v,1},F,U);
            } else {
                vector<int> exclude;
                for(int w:group) if(w!=v) exclude.push_back(w);
                Search({0,-1},F,U,&exclude);
            }
        }
        BACK();
        return;
    }
'''+hook)
    replace('if(g.V)BnB(g);','''method=atoi(getenv("BRANCH"));
        limitVisits=max(15LL*g.V,1LL<<min(60LL,7LL*g.V/12));
        if(getenv("LIMIT_VISITS")) limitVisits=atoll(getenv("LIMIT_VISITS"));
        const double start=ALGORITHM_CPU_TIME.elapsed_s();
        if(g.V)BnB(g);
        fprintf(stderr,"STAT %lld %lld %lld %lld %.9f\\n", visits,blocks,multi,cuts,
                ALGORITHM_CPU_TIME.elapsed_s()-start);''')
    cpp=out/'probe.cpp'
    cpp.write_text(source)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-DLGR_NO_POWER',
                    '-I',root/'src',cpp,'-o',exe],check=True)


def tasks():
    folder=out/'inputs'
    folder.mkdir(exist_ok=True)
    data=root.parent/'instance/DIMACS'
    if 'extra' in sys.argv:
        for f in sorted((root.parent/'instance/small_instance').glob('*.txt')):
            for k in (2,3,4,5,6):
                yield f,k,'small'
        for seed in range(9410,9430):
            rng=random.Random(seed)
            n=108
            edges=[(i,j) for i in range(n) for j in range(i) if rng.random()<.155]
            f=folder/f'dense_{seed}.txt'
            f.write_text(f'{n} {len(edges)}\n'+''.join(f'{a+1} {b+1}\n' for a,b in edges))
            yield f,2,'dense'
        return
    if 'final' in sys.argv:
        for name in ('adjnoun','dolphins','football','polbooks','karate','lesmis','jazz','celegansneural','data','netscience','celegans_metabolic','email'):
            for k in (2,3,4):
                yield data/(name+'.txt'),k,'real'
        for k,n,prob in [(2,136,.11),(3,145,.047),(4,180,.026)]:
            for seed in range(9101,9111):
                rng=random.Random(seed)
                edges=[(i,j) for i in range(n) for j in range(i) if rng.random()<prob]
                f=folder/f'test_{k}_{n}_{seed}.txt'
                f.write_text(f'{n} {len(edges)}\n'+''.join(f'{a+1} {b+1}\n' for a,b in edges))
                yield f,k,'test'
        for p in range(5,10):
            f=folder/f'family{p}.txt'
            instance(p,f)
            yield f,2,'family'
        return
    for f,k in [*generate(folder), *extra(folder), (data/'football.txt',3),(data/'data.txt',3)]:
        yield f,k,'audit'
    for p in range(5,9):
        f=folder/f'family{p}.txt'
        instance(p,f)
        yield f,2,'family'
    for k,n,prob in [(2,130,.115),(3,150,.047),(4,185,.025)]:
        for seed in range(8100,8105):
            rng=random.Random(seed)
            edges=[(i,j) for i in range(n) for j in range(i) if rng.random()<prob]
            f=folder/f'new_{k}_{n}_{seed}.txt'
            f.write_text(f'{n} {len(edges)}\n'+''.join(f'{a+1} {b+1}\n' for a,b in edges))
            yield f,k,'holdout'


def run(f,k,method,full):
    args=[exe,f,'-k',str(k),'-quiet','-time',('2' if method==1 else ('5' if 'final' in sys.argv else '15'))]
    if not full: args.append('-disable-stage2')
    p=subprocess.run(args,text=True,capture_output=True,timeout=23,
             env=dict(os.environ,LGR_KDN='batch',BRANCH=str(method)))
    fields=dict(re.findall(r'^(OUT|GV|ANS|CPU_TIME):(.+)$',p.stdout,re.M))
    if fields.get('OUT')!='accept':
        if fields.get('OUT')!='time_out':
            raise RuntimeError((p.returncode,p.stdout,p.stderr))
        return ['timeout']+['']*8
    stats=re.search(r'^STAT (.+)$',p.stderr,re.M)[1].split()
    return [fields['OUT'],fields['ANS'],fields['GV'],*stats,fields['CPU_TIME']]


def bench(reps):
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('set graph k full rep method status answer residual visits blocks multi cuts search total'.split())
    with (root/'research/upper/relay_bench.csv').open() as f:
        reference={r['graph']:r['answer'] for r in csv.DictReader(f)}
    def one(task):
        path,k,kind=task
        rows=[]
        answers=set()
        if kind=='audit': answers.add(reference[path.stem])
        timed=set()
        for full in ([0,1] if 'first' in sys.argv else [1]):
            for rep in range(reps):
                order=[0,1,2] if 'first' in sys.argv else [0,3,4,5,6,7,8]
                if 'final' in sys.argv:
                    order=[0,9,10] if kind=='family' else [0,9]
                for i in range(len(order)):
                    method=order[(rep+i)%len(order)]
                    if (full,method) in timed or (method==1 and rep): continue
                    result=run(path,k,method,full)
                    if result[0]=='accept':
                        answers.add(result[1])
                        assert len(answers)==1,(path,answers)
                    else: timed.add((full,method))
                    rows.append([kind,path.stem,k,full,rep,['binary','overlap','ordered','near','near_multi','product','product_multi','degree','degree_multi','adaptive','bound_only'][method],*result])
        return rows
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=8) as pool:
        for rows in pool.map(one,list(tasks())):
            writer.writerows(rows)
            sys.stdout.flush()


if __name__=='__main__':
    if 'reuse' not in sys.argv: compile_probe()
    bench(int(sys.argv[1]))
