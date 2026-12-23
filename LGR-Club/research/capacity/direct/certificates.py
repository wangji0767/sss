"""Check lower witnesses and re-prove the upper bounds in pure Python."""
from pathlib import Path

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[3]/'instance'/'DIMACS'

def read(name):
    with (DATA/name).open() as file:
        n,m=map(int,next(file).split())
        g={v:set() for v in range(1,n+1)}
        for _ in range(m):
            a,b=map(int,next(file).split())
            g[a].add(b)
            g[b].add(a)
    return g

def ball(g,D,v):
    return D & ({v} | g[v] | set().union(*(g[u] for u in g[v]&D)))

def domain(g,D,forced,T,target):
    while forced<=D and len(T&D)>=target:
        H={v:ball(g,D,v) for v in D}
        keep={v for v in D if forced<=H[v] and len(H[v]&T)>=target}
        if D==keep:
            return D
        D=keep
    return set()

def certify(g,f,A,T,b):
    D=A
    while True:
        D=domain(g,D,{f},T,b+1)
        if not D:
            return True
        # Synchronous updates, in contrast to the C++ in-place sweep.
        survivors={x for x in D if domain(g,D,{f,x},T,b+1)}
        if survivors==D:
            return False
        D=survivors

def check(name,f,Q,witnesses,opt,clique):
    g=read(name)
    A=ball(g,set(g),f)
    def club(S):
        return f in S and S<=A and all(ball(g,S,v)==S for v in S)
    assert Q<=A-{f} and len(Q)==len(witnesses)
    # The all-terminal assumption fails even with outside relays allowed.
    D=A
    sizes=[len(A)]
    while Q|{f}<=D:
        R=set.intersection(*(ball(g,D,v) for v in Q|{f}))
        assert R!=D
        sizes.append(len(R))
        D=R
    for x,S in zip(sorted(Q),witnesses):
        assert club(S) and Q&S==Q-{x}
    assert club(opt) and certify(g,f,A,A-{f},len(opt)-1)
    remaining=A.copy()
    H={v:ball(g,A,v) for v in A}
    while remaining:
        u=min(remaining,key=lambda v:(len(H[v]&remaining),v))
        if remaining<=H[u]:
            break
        remaining.remove(u)
    assert len(remaining)>=clique and all(remaining<=H[v] for v in remaining)
    print(name,'minimal obstruction',sorted(Q),'domain sizes',sizes,'exact rooted optimum',len(opt),'power clique',len(remaining))

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    check('football.txt',8,{41,68,74,109},
          [{8,68,69,74,109},{8,41,74,109},{8,10,41,42,68,69,109},{8,41,42,68,74}],
          {5,8,9,10,22,23,24,41,42,52,69,78,79,109,112},16)
    check('jazz.txt',189,{67,88,111,172,183},
          [{32,88,111,117,132,153,168,172,179,183,189},
           {9,67,83,111,121,135,136,149,153,172,179,183,189},
           {67,88,132,135,136,172,179,183,189},
           {11,32,53,67,88,111,132,135,149,179,183,189,196},
           {32,67,83,88,111,132,135,149,153,168,172,189}],
          {7,9,10,11,20,23,24,31,32,33,35,38,40,44,49,50,53,57,58,60,61,62,63,64,65,66,68,71,
           78,80,83,84,91,95,98,99,100,101,105,106,107,108,109,110,111,112,114,116,117,118,121,
           122,123,131,132,135,136,137,139,153,154,158,161,162,164,166,168,171,179,183,187,188,
           189,195,196},85)
    # Exact capacity for a nontrivial proper subset constructed with b=5.
    g=read('football.txt')
    A=ball(g,set(g),8)
    line=next(line for line in (HERE/'blocks.txt').read_text().splitlines()
              if 'football.txt 8 2 5 ' in line)
    T=set(map(int,line.split()[6:]))
    S={99,8,41,74,108,78,82,84,53,54,89}
    assert len(T)==28 and len(T&S)==5 and all(ball(g,S,v)==S for v in S)
    assert certify(g,8,A,T,5)
    print('football 28-terminal block: exact capacity 5')
