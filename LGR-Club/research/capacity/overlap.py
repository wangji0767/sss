"""Exhaustive certificates on the rooted 12-vertex example. No external libraries."""
from itertools import combinations
from verify import ball
g=[{4,6,7,10},{5,6,9},{5,7},{8,10,11},{0,8,10,11},{1,2,10},
   {0,1,8},{0,2,8,9},{3,4,6,7,10,11},{1,7,10,11},{0,3,4,5,8,9,11},{3,4,8,9,10}]
C=[{10},{9},{8},{7},{5},{2,11},{6},{1,4},{3}]
R=set(range(12))
H=[ball(g,R,u,2) for u in R]

def hit(J):
    d=R.copy()
    while True:
        old=d.copy()
        for group in [C[i] for i in sorted(J)]+[{0}]:
            d &= set().union(*(ball(g,d,u,2) for u in d & group))
        if not d:
            return False
        if d==old:
            return True

def peel(use, pivot=None):
    d=R.copy()
    groups=[{0}]+C
    required=[{0}]
    if use:
        required.append(C[pivot])
    elif use is False:
        d-=C[pivot]
    sizes=[len(d)]
    while True:
        new=set()
        for u in d:
            B=ball(g,d,u,2)
            if sum(bool(B & x) for x in groups)>=9 and all(B & x for x in required):
                new.add(u)
        if len(new)<9 or new==d:
            return sizes+[len(new)]
        sizes.append(len(new))
        d=new

if __name__=='__main__':
    assert __debug__ and all(v in g[u] for v in R for u in g[v]) and H[0]==R
    assert set.union(*C)==R-{0} and sum(map(len,C))==11
    assert all(H[u]&G=={u} for G in C for u in G)
    Q=[{0,*t} for n in range(12) for t in combinations(range(1,12),n) if all(v in H[u] for u,v in combinations(t,2))]
    S=[s for s in Q if all(ball(g,s,u,2)==s for u in s)]
    print('largest clique and club:',sorted(max(Q,key=len)),sorted(max(S,key=len)))
    minimal=[]
    for n in range(10):
        for t in combinations(range(9),n):
            J=set(t)
            if not hit(J) and not any(c<=J for c in minimal):
                minimal.append(J)
    print('minimal conflicts:',minimal)
    assert len(minimal)==4 and all(a&b for a,b in combinations(minimal,2))
    assert not set.intersection(*minimal)
    assert all({4,6}&e for e in minimal)
    # Each color occurs in at most three of the four conflicts.
    assert max(sum(i in e for e in minimal) for i in range(9))==3
    assert max(map(len,S))==8 and max(map(len,Q))==10
    assert peel(True,3)[-1]<9 and peel(False,3)[-1]<9
    print('target 9 with no split:',peel(None))
    for pivot in range(9):
        print(pivot,peel(True,pivot),peel(False,pivot))
