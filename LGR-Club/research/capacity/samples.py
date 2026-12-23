import random
from pathlib import Path

def generate(folder):
    folder.mkdir(parents=True,exist_ok=True)
    for k, n, p in [(2,80,.16),(2,100,.15),(3,80,.071),(3,100,.06),(4,100,.04)]:
        for seed in range(3):
            rng=random.Random(1400+seed)
            edges=[(i,j) for i in range(n) for j in range(i) if rng.random()<p]
            file=folder/f'g{k}_{n}_{seed}.txt'
            file.write_text(f'{n} {len(edges)}\n'+''.join(f'{u+1} {v+1}\n' for u,v in edges))
            yield file,k
