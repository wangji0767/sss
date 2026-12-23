#!/usr/bin/env python3
"""Independent induced-subgraph oracle; adversarial STOP and CONTINUE policies."""
import sys, pathlib, random, tempfile, subprocess, re, json, os
sys.path.insert(0,str(pathlib.Path(__file__).parent))
from check_large_k_solver import optimum
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOLVER=pathlib.Path(os.environ.get('NODE_POLICY_SOLVER',str(ROOT/'build/bin/node_policy_check_driver')))
if 'NODE_POLICY_SOLVER' not in os.environ:
 subprocess.run(['g++','-std=c++17','-O2','-mavx2','-mbmi','-mbmi2','-mpopcnt','-mlzcnt',
                 str(ROOT/'tests/node_policy_driver.cpp'),'-o',str(SOLVER)],check=True)
rng=random.Random(20261030)
graphs=[]
for n in (6,9,12):
 graphs += [(f'path{n}',n,[(i,i+1) for i in range(n-1)]),
            (f'cycle{n}',n,[(i,(i+1)%n) for i in range(n)]),
            (f'clique{n}',n,[(i,j) for i in range(n) for j in range(i+1,n)]),
            (f'empty{n}',n,[])]
for i in range(60):
 n=6+i%7;p=(.1,.25,.4,.6,.8)[i%5]
 graphs.append((f'random{i}',n,[(u,v) for u in range(n) for v in range(u+1,n) if rng.random()<p]))
runs=stops=forced=0
with tempfile.TemporaryDirectory() as tmp:
 tmp=pathlib.Path(tmp)
 header='RABNB_COMPACT_ADVANTAGE_V30_SPLIT_LOG_RETENTION_DENSITY\n'
 models={}
 for name,sign in [('stop',1),('continue',-1)]:
  models[name]=tmp/(name+'.txt')
  models[name].write_text(header+''.join(f'{k} {sign} {sign} {sign} {sign} 0 0 0 0\n' for k in (2,3,4)))
 models['v30']=ROOT/'models/lgr-club/model.txt'
 for name,n,edges in graphs:
  g=tmp/'graph.txt';g.write_text(f'{n} {len(edges)}\n'+''.join(f'{u} {v}\n' for u,v in edges))
  adj=[[] for _ in range(n)]
  for u,v in edges:adj[u].append(v);adj[v].append(u)
  for k in (2,3,4):
   expected=optimum(adj,k)
   for mode in ('baseline','stop','continue','v30'):
    cmd=[str(SOLVER),str(g),'-k',str(k),'-time','5','-disable-stage1','-disable-stage2','-quiet']
    if mode!='baseline':cmd+=['-bnb-criticalq','-critical-model',str(models[mode])]
    r=subprocess.run(cmd,text=True,capture_output=True,timeout=10)
    match=re.search(r'^ANS:(\d+)$',r.stdout,re.M)
    assert r.returncode==0 and 'OUT:accept' in r.stdout and match,(name,k,mode,r.stdout,r.stderr)
    assert int(match[1])==expected,(name,k,mode,expected,r.stdout)
    m=re.search(r'BNBCRITICAL:([^\n]+)',r.stdout)
    if m:
     f=dict(x.split('=') for x in m[1].split(','));stops+=int(f['stops']);forced+=int(f['forced_distance_deleted'])
    runs+=1
assert stops>0 and forced>0,('coverage',stops,forced)
print(json.dumps(dict(graphs=len(graphs),oracle_cases=len(graphs)*3,solver_runs=runs,learned_stops=stops,forced_distance_deletions=forced,all_answers_match=True),indent=2))
