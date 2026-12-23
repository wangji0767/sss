"""Original pair index versus streaming variants on identical deletion orders."""
import csv
import os
from pathlib import Path
import random
from statistics import median
import subprocess

here=Path(__file__).resolve().parent
root=here.parents[1]
rng=random.Random(42)
graphs=['football','jazz','celegansneural','email','polblogs']
with (here/'space.csv').open('w') as f:
    out=csv.writer(f)
    out.writerow(['graph','k','mode','rep','digest','init_s','update_s','rss_KiB'])
    for graph in graphs:
        for k in [3,4]:
            ref=None
            results={m:[] for m in ('original','batch','cone')}
            for rep in range(3):
                for m in rng.sample(list(results),3):
                    cmd=[root/'build/kdn/ablate',root.parent/'instance/DIMACS'/(graph+'.txt'),str(k)]
                    r=subprocess.run(cmd,check=True,env=dict(os.environ,LGR_KDN=m),
                                     capture_output=True,text=True,timeout=60)
                    n,e,digest,init,update,rss=r.stdout.strip().split(',')
                    ref=ref or digest
                    assert ref==digest, (graph,k,ref,digest)
                    out.writerow([graph,k,m,rep+1,digest,init,update,rss])
                    results[m].append((float(init)+float(update),int(rss)))
            print(graph,k,[(m,median(r[0] for r in a),median(r[1] for r in a)) for m,a in results.items()],flush=True)
