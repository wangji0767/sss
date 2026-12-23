"""Check the experimental executable with direct subset enumeration."""
import os,random,re,subprocess,tempfile
from pathlib import Path
from itertools import combinations
from verify import ball

binary = Path(__file__).resolve().parents[2]/'build'/'loss'/'check'
def optimum(g,k):
    for n in range(len(g),0,-1):
        for S in combinations(g,n):
            if all(len(ball(g,set(S),v,k))==n for v in S):
                return n

def run():
    rng=random.Random(62521)
    counts=[0,0,0]
    with tempfile.TemporaryDirectory() as tmp:
        for z in range(114):
            n=7+z%5 if z<90 else 13+z%3
            g={i:set() for i in range(n)}
            edges=[]
            for i,j in combinations(g,2):
                if rng.random()<[.2,.3,.4,.5,.6,.7][(z//5)%6]:
                    g[i].add(j)
                    g[j].add(i)
                    edges.append((i,j))
            f=Path(tmp)/'g.txt'
            f.write_text(f'{n} {len(edges)}\n'+''.join(f'{i+1} {j+1}\n' for i,j in edges))
            for k in (2,3,4):
                opt=optimum(g,k)
                for gap in (0,256):
                    r=subprocess.run([str(binary),str(f),'-k',str(k),'-quiet','-disable-stage1','-disable-stage2'],
                        text=True,capture_output=True,check=True,env={**os.environ,'LOSS_GAP':str(gap),'LOSS_DOMAIN':'1','LOSS_DEPTH':'4'})
                    if f'ANS:{opt}\n' not in r.stdout or 'OUT:accept' not in r.stdout: raise RuntimeError((z,k,gap,opt,r.stdout))
                    counts[0]+=1
                    stats=r.stderr.split()
                    counts[1]+=int(stats[2])
                    counts[2]+=int(stats[3])
    assert counts[2] > 0
    print('solver runs, attempts, certified cuts:',counts)
if __name__=='__main__':
    run()
