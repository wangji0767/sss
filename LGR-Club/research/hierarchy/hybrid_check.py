"""Cross-check the capped adaptive solver, the fallback and the linear family bound."""
from collections import Counter
from pathlib import Path
import random
import sys
import tempfile
from hybrid import build, solve, root, exact
from branch_check import instance
sys.path.insert(0,str(root/'tests'))
from check_large_k_solver import optimum, feasible


def main():
    build()
    rng=random.Random(31072)
    totals=Counter()
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'trial.txt'
        for i in range(100):
            n=7+i%6
            adj=[[] for _ in range(n)]
            edges=[]
            for x in range(n):
                for y in range(x):
                    if rng.random() < (.13,.27,.38,.49,.63)[i%5]:
                        edges.append((x,y))
                        adj[x].append(y)
                        adj[y].append(x)
            base=i%2
            path.write_text(f'{n} {len(edges)}\n'+''.join(f'{x+base} {y+base}\n' for x,y in edges))
            for k in (2,3,4):
                expected=optimum(adj,k)
                mask,stats=exact(adj,k,check=True,direct=True)
                witness=[x for x in range(n) if mask >> x & 1]
                assert len(witness)==expected and feasible(adj,witness,k)
                for force,bare in [(False,False),(False,True),(True,True)]:
                    ans,route,calls=solve(path,k,force,bare)
                    assert ans==expected,(i,k,force,bare,ans,expected)
                    totals[route]+=1
        print(totals,flush=True)
        assert totals['cover']>0
        for p in [4,5,6,7,8,9,10,15,20,30,45,60,90]:
            n,opt=instance(p,path)
            ans,route,calls=solve(path,2)
            print(p,n,ans,calls,flush=True)
            assert ans==opt and route=='search' and calls<=15*n


if __name__=='__main__':
    main()
