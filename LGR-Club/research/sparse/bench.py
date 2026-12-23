"""Serial paired CLI comparison. GNU time measures wall time and child peak RSS."""
import csv,sys,re,subprocess,resource
from pathlib import Path
from solve import ROOT,SOLVER,FIELDS,preprocess
from time import monotonic
base=ROOT.parent/'instance'/'139'/'realworld_graphs'/'graphs'
here=Path(__file__).resolve().parent
large=['inf/inf-road-usa','soc/soc-livejournal','tec/tech-as-skitter','soc/soc-orkut']
def trial(name,k,fast):
    graph=base/name
    cmd=[sys.executable,str(here/'solve.py'),str(graph)] if fast else [str(SOLVER),str(graph),'-quiet']
    def limit():resource.setrlimit(resource.RLIMIT_AS,(2048*2**20,2048*2**20))
    run=subprocess.run(['/usr/bin/time','-f','MEASURE %e %M','timeout','15',*cmd,'-k',str(k),'-time','12','-mem','2048'],
            capture_output=True,text=True,preexec_fn=limit)
    secs,rss=re.search(r'MEASURE ([0-9.]+) (\d+)',run.stderr).groups()
    status=re.search(r'^OUT:(\w+)',run.stdout,re.M)
    ans=re.search(r'^ANS:(\d+)',run.stdout,re.M)
    return [name,k,'sparse' if fast else 'original',status[1] if status else ('timeout' if run.returncode==124 else 'error'),
        ans[1] if ans else '',secs,rss]
def paired(file, cases, repeats):
    with (here/file).open('w') as f:
        w=csv.writer(f)
        w.writerow('graph k method status answer wall_s peak_kib'.split())
        for name,k in cases:
            for rep in range(repeats):
                rows=[trial(name,k,fast) for fast in ([False,True] if rep%2==0 else [True,False])]
                w.writerows(rows);f.flush()
                assert len({r[4] for r in rows if r[3]=='accept'})<=1
                if any(r[3]!='accept' for r in rows):break
def profile(file,cases):
    with (here/file).open('w') as f:
        w=csv.writer(f)
        w.writerow(['graph','k','mode',*FIELDS])
        for name,k,mode in cases:
            r=preprocess(base/name,k,mode,monotonic()+300,4096)
            w.writerow([name,k,mode,*r.values()]);f.flush()
if __name__=='__main__':
    if sys.argv[1]=='pair':
        paired('paired.csv', [(name,2) for name in ['col/ca-MathSciNet','col/ca-citeseer',
            'col/ca-dblp-2012','inf/inf-roadNet-CA','soc/soc-youtube']],3)
    elif sys.argv[1]=='higher':
        paired('higher.csv', [('inf/inf-roadNet-CA',3),('inf/inf-roadNet-CA',4),
            ('col/ca-citeseer',3),('col/ca-dblp-2012',3)],1)

    elif sys.argv[1]=='large':profile('million.csv',[(g,2,4) for g in large])
    elif sys.argv[1]=='ablation':
        profile('ablation.csv',[(g,k,m) for g,k in [('col/ca-dblp-2012',2),('col/ca-citeseer',2),
            ('soc/soc-youtube',3),('col/ca-dblp-2012',3),('inf/inf-roadNet-CA',3),('col/ca-AstroPh',2)] for m in range(7)])
