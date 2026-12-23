"""Paired, repeated runs of one instrumented binary. Inputs are 1-based."""
import csv, os, subprocess, statistics, re, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from samples import generate
here=Path(__file__).resolve().parent
build=here.parents[1]/'build'/'loss'
binary=build/'bench'
graphs=here.parents[2]/'instance'/'DIMACS'
modes=[('baseline',0,0),('gap1',1,0),('peel',256,0),('split1',256,1),('split2',256,2),('split4',256,4),('domain4',256,4)]

no_stage2="--no-stage2" in sys.argv
if no_stage2: modes=[modes[0],modes[-1]]

def bench(item):
    file,k=item
    results=[]
    for rep in range(3):
        shift=(2*rep+k)%len(modes)
        for mode,g,d in modes[shift:]+modes[:shift]:
            run=subprocess.run([str(binary),str(file),'-k',str(k),'-time','30','-quiet']+(['-disable-stage2'] if no_stage2 else []),
                    env={**os.environ,'LOSS_GAP':str(g),'LOSS_DEPTH':str(d),'LOSS_DOMAIN':str(int(mode=='domain4'))},text=True,capture_output=True,check=True)
            if 'OUT:accept' not in run.stdout: raise ValueError((file,k,mode,run.stdout))
            ans=int(re.search(r'^ANS:(\d+)',run.stdout,re.M)[1])
            cpu=float(re.search(r'^CPU_TIME:([\d.]+)',run.stdout,re.M)[1])
            _,nodes,attempts,cuts,evals,passes,search=run.stderr.strip().split()
            results.append((file.stem,k,mode,rep,ans,int(nodes),int(attempts),int(cuts),int(evals),int(passes),float(search),cpu))
    assert len({r[4] for r in results})==1
    return results

def summary(filename):
    by=defaultdict(list)
    with open(filename) as f:
        for r in csv.DictReader(f): by[r['graph'],r['k'],r['mode']].append(r)
    for name in ['all','random','football','real']:
        for mode,_,_ in modes:
            cases=[v for (g,k,m),v in by.items() if m==mode and
                  (name=='all' or (name=='real' and not g.startswith('g')) or
                   (name=='random' and g.startswith('g')) or (name==g and k=='3'))]
            vals=[sum(statistics.median(float(r[key]) for r in v) for v in cases)
                for key in ('nodes','attempts','cuts','evals','passes','search_cpu','cpu')]
            print(name,mode,len(cases),*map(lambda x:round(x,5),vals))

if __name__=='__main__':
    files=[(graphs/(name+'.txt'),k) for name in ['adjnoun','dolphins','football','jazz','karate','lesmis','polbooks'] for k in (2,3,4)]
    if not no_stage2: files+=list(generate(build/'random'))
    path=here/('no_stage2.csv' if no_stage2 else 'search.csv')
    with ThreadPoolExecutor(4) as pool, path.open('w') as f:
        w=csv.writer(f)
        w.writerow('graph k mode rep answer nodes attempts cuts evals passes search_cpu cpu'.split())
        for rows in pool.map(bench,files):
            w.writerows(rows)
            f.flush()
    summary(path)
