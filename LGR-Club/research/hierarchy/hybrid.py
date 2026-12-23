"""Exact size for plain undirected edge lists, using capped Search then coverage."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
from branch_bench import compile_probe, exe, root
from cover_branch import exact
from mass_branch import read_graph


def build():
    deps=[*root.joinpath('src').glob('*.hpp'), root/'src/main.cpp',
          Path(__file__).with_name('branch_bench.py'),Path(__file__).with_name('low_conflict.inc')]
    if not exe.exists() or any(path.stat().st_mtime > exe.stat().st_mtime for path in deps):
        compile_probe()


def solve(path,k,force=False,search_only=False):
    # Explicit vertex base matches the C++ reader for all plain inputs.
    with path.open() as f:
        n,m=map(int,next(f).split())
        base=1
        for _ in range(m):
            a,b=map(int,next(f).split())
            if not (a and b):
                base=0
    # A chain of binary cuts can exceed the interpreter default.
    sys.setrecursionlimit(max(sys.getrecursionlimit(), n+256))
    if k < 2:
        raise ValueError('k must be >= 2')
    if not force and not search_only and (1 << (n+max(0,n-k-2))) <= 3**n:
        solution,stats=exact(read_graph(path,base),k,check=True,direct=True)
        return solution.bit_count(),'direct',stats.calls
    env=dict(os.environ,LGR_KDN='batch',BRANCH='9')
    env.pop('LIMIT_VISITS',None)
    if force:
        env['LIMIT_VISITS']='0'
    args=[exe,path,'-quiet','-k',str(k),'-time','1e30','-reduction-time','1e30']
    if search_only:
        args+=['-disable-stage1','-disable-stage2']
    p=subprocess.run(args,env=env,capture_output=True,text=True)
    if p.returncode==75 and 'COVER_REQUIRED' in p.stderr:
        solution,stats=exact(read_graph(path,base),k,check=True)
        return solution.bit_count(),'cover',stats.calls
    if p.returncode or 'OUT:accept' not in p.stdout:
        raise RuntimeError((p.stdout,p.stderr))
    return int(re.search(r'^ANS:(\d+)',p.stdout,re.M)[1]),'search',int(re.search(r'STAT (\d+)',p.stderr)[1])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path',type=Path)
    parser.add_argument('-k',type=int,required=True)
    args=parser.parse_args()
    build()
    answer,route,calls=solve(args.path,args.k)
    print(f'OPT={answer} route={route} calls_in_final_phase={calls}')
