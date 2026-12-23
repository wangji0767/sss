"""Compare bounds on the unchanged relay trajectory. No benchmark decisions feed back."""
import csv
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'research/upper'))
from fixed_bench import generate, extra


def compile_probe(tmp):
    s = (root/'src/main.cpp').read_text()
    anchor = 'struct SolverParams {'
    s = s.replace(anchor, '''static int call_number = 0;
static long long counts[2][4][2] = {};
static long long ordering[2] = {};
'''+anchor)
    start = s.index('if (ctx.bound.prune(ctx.bitkdn.adjacency()')
    end = s.index('reject)) {',start)+len('reject)) {')
    call = s[start+4:end-3]
    s = s[:start]+'''++call_number;
        int rank = 3;
        for (int d=1; d<=2; ++d) {
            if (AnchorBound(ctx.bitkdn.adjacency(),Params.k,fixed,candidates,best_sz+1).prune(d)) {
                rank=d;
                break;
            }
        }
        // Same child oracle as U2, but order fixed by the current ball sizes.
        // If U2 passes, every order passes, so only compare on cuts.
        if(rank<=2) {
            auto order=candidates;
            sort(order.begin(),order.end(),[&](int x,int y) {
                int a=ctx.bitkdn.get_current_size(x),b=ctx.bitkdn.get_current_size(y);
                return a==b ? x>y : a>b;
            });
            bool cut=true;
            while(!order.empty()) {
                fixed.push_back(order.back());
                order.pop_back();
                cut=AnchorBound(ctx.bitkdn.adjacency(),Params.k,fixed,order,best_sz+1).prune(1);
                fixed.pop_back();
                if(!cut) break;
            }
            ordering[F.size()>1]+=cut;
        }
        const bool relay = '''+call+''';
        ++counts[F.size()>1][rank][relay];
        if (relay) {'''+s[end:]
    hook = 'if(g.V)BnB(g);'
    assert s.count(hook)==1
    s = s.replace(hook,hook+'''
        for(int j=0; j<2; ++j) {
            auto& group=counts[j];
            fprintf(stderr,"HIER %d %lld",call_number,ordering[j]);
            for(int i=1;i<=3;++i) for(auto x:group[i]) fprintf(stderr," %lld",x);
            fprintf(stderr,"\\n");
        }''')
    cpp=tmp/'probe.cpp'
    cpp.write_text(s)
    exe=tmp/'probe'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-DLGR_NO_POWER',
                    '-I',root/'src',cpp,'-o',exe],check=True)
    return exe


def run(task):
    path,k=task
    p=subprocess.run([exe,path,'-k',str(k),'-disable-stage2','-quiet','-time','900'],
                     env=dict(os.environ,LGR_KDN='batch'),capture_output=True,text=True,
                     check=True,timeout=930)
    rows=re.findall(r'^HIER (.+)$',p.stderr,re.M)
    assert len(rows)==2 and 'OUT:accept' in p.stdout, (path,p.stdout,p.stderr)
    assert re.search(r'^ANS:(\d+)',p.stdout,re.M)[1]==answers[path.stem]
    cells=[list(map(int,r.split())) for r in rows]
    assert sum(sum(r[2:]) for r in cells)==cells[0][0]
    assert all(r[1] <= sum(r[2:6]) for r in cells)
    return [[path.stem,k,i,*r] for i,r in enumerate(cells)]


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)
        exe=compile_probe(tmp)
        data=root.parent/'instance/DIMACS'
        tasks=[*generate(tmp),(data/'football.txt',3),(data/'data.txt',3),*extra(tmp)]
        with (root/'research/upper/relay_bench.csv').open() as f:
            answers={r['graph']:r['answer'] for r in csv.DictReader(f)}
        writer=csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow('graph k multi_fixed task_calls static_u2 u1_only u1_relay u2_only u2_relay neither relay_only'.split())
        with ThreadPoolExecutor(max_workers=12) as pool:
            for rows in pool.map(run,tasks):
                writer.writerows(rows)
                sys.stdout.flush()
