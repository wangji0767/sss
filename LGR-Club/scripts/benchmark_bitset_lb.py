import concurrent.futures, json, os, pathlib, re, subprocess, time, hashlib
ROOT=pathlib.Path('/home/gj/WANGJI/RABNB'); OUT=ROOT/'experiments/dimacs_k56_bitset_vs_vector_20261030'; OUT.mkdir(exist_ok=True); (OUT/'logs').mkdir(exist_ok=True)
old=ROOT/'experiments/dimacs_k56_large_k_lb_20workers_20261029_160700'; binary=ROOT/'LGR-Club/build/bin/mkcb'; graphs=pathlib.Path('/home/gj/WANGJI/WANGJI/instance/DIMACS'); cores=list(range(20));
# keep only one physical thread per process and use the same 20 logical cores as prior run
jobs=[(p,k) for p in sorted(graphs.glob('*.txt')) for k in (5,6)]
def field(s,n):
 m=re.findall(r'^'+n+r':([^\n]*)',s,re.M); return m[-1].strip() if m else ''
def run(job):
 p,k=job; core=cores[jobs.index(job)%20]; cmd=['taskset','-c',str(core),str(binary),str(p),'-k',str(k),'-time','1000','-reduction-time','1000','-mem','4096','-reduction','full','-large-k-lb-time','1']
 t=time.monotonic();
 try:
  r=subprocess.run(cmd,capture_output=True,text=True,timeout=1060); out=r.stdout+r.stderr; code=r.returncode
 except subprocess.TimeoutExpired as e:
  out=(e.stdout or '') if isinstance(e.stdout,str) else ''; code=124
 (OUT/'logs'/f'{p.stem}_k{k}.log').write_text(out)
 return {'graph':p.name,'k':k,'outcome':field(out,'OUT') or ('external_timeout' if code==124 else 'error'),'answer':field(out,'ANS'),'seconds':field(out,'TIME'),'cpu_seconds':field(out,'CPU_TIME'),'lower':field(out,'LARGEKLB'),'code':code}
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
 results=[]
 for r in ex.map(run,jobs):
  results.append(r); print(len(results),r,flush=True)
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
# Pair against old enhanced records
oldrows=[json.loads(x) for x in (old/'completed.jsonl').read_text().splitlines() if x.strip()]
oldmap={(x['graph'],x['k']):x for x in oldrows if x['method']=='enhanced'}
pairs=[]
for r in results:
 o=oldmap[(r['graph'],r['k'])];
 if r['outcome']=='accept' and o['outcome']=='accept': pairs.append({**r,'old_seconds':o['seconds'],'new_seconds':r['seconds'],'speedup':float(o['seconds'])/float(r['seconds'])})
summary={'jobs':len(results),'new_solved':sum(r['outcome']=='accept' for r in results),'old_solved':sum(x['outcome']=='accept' for x in oldrows if x['method']=='enhanced'),'pairs':len(pairs),'pair_old_seconds':sum(float(x['old_seconds']) for x in pairs),'pair_new_seconds':sum(float(x['new_seconds']) for x in pairs),'pair_speedup':(sum(float(x['old_seconds']) for x in pairs)/sum(float(x['new_seconds']) for x in pairs) if pairs else None),'k5':{},'k6':{}}
for k in (5,6):
 q=[x for x in pairs if x['k']==k]; summary[f'k{k}']={'pairs':len(q),'old_seconds':sum(float(x['old_seconds']) for x in q),'new_seconds':sum(float(x['new_seconds']) for x in q),'speedup':(sum(float(x['old_seconds']) for x in q)/sum(float(x['new_seconds']) for x in q) if q else None),'answer_mismatch':sum(x['answer']!=oldmap[(x['graph'],k)]['answer'] for x in q)}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary,indent=2))
