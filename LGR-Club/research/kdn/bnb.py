"""Paired reversible-index stress test and solver runs with both stages disabled."""
from pathlib import Path
import csv
import os
import sys
import re
import subprocess
import tempfile
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BIN = ROOT/'build/bin'
INPUT = ROOT.parent/'instance/DIMACS'
subprocess.run(['make','all','legacy-bnb'], cwd=ROOT, check=True)
test = BIN/'search_index'
subprocess.run(['g++','-std=c++17','-O3','-march=native',str(ROOT/'tests/search_index.cpp'),
                '-o',str(test)],check=True)
subprocess.run([test],check=True)
stress = [('football',2),('jazz',3),('email',2),('email',3),('email',4),
          ('polblogs',3),('polblogs',4),('power',3),('netscience',3)]
search = [('football',2),('football',3),('jazz',3),('email',2),
          ('polbooks',3),('power',3),('netscience',3),('celegansneural',3)]
# Keep slower instances in a separate file so the quick test stays reproducible.
output = 'bnb.csv'
if sys.argv[1:] == ['--extended']:
    output = 'bnb_extended.csv'
    stress = []
    search = [('polblogs',4)]
elif sys.argv[1:]:
    raise SystemExit('usage: python3 research/kdn/bnb.py [--extended]')
with tempfile.TemporaryDirectory() as temp, (HERE/output).open('w') as data:
    mem = Path(temp)/'memory'
    rows = csv.writer(data)
    rows.writerow(['test','graph','k','index','rep','digest_or_answer','init','delete','undo','seconds','peak_KiB'])
    for case,graphs in [('stack',stress),('solver',search)]:
        for graph,k in graphs:
            g = INPUT/(graph+'.txt')
            ref = None
            samples = {'legacy':[], 'search':[]}
            for rep in range(5):
                for mode in (list(samples) if rep%2==0 else reversed(samples)):
                    if case == 'stack':
                        cmd = [test,g,str(k),mode]
                    else:
                        exe = BIN/('mkcb' if mode=='search' else 'mkcb-legacy-bnb')
                        cmd = [exe,g,'-k',str(k),'-disable-stage1','-disable-stage2','-quiet','-time','60']
                    r = subprocess.run(['/usr/bin/time','-f','%M','-o',mem,*cmd],text=True,
                                       env=dict(os.environ,LGR_KDN='batch'),capture_output=True,
                                       check=True,timeout=120)
                    if case == 'stack':
                        result,*parts = r.stdout.strip().split(',')
                        elapsed = sum(map(float,parts))
                    else:
                        fields = dict(re.findall(r'^(OUT|CPU_TIME|ANS|GV):(.+)$',r.stdout,re.M))
                        assert fields['OUT']=='accept' and int(fields['GV'])>0, r.stdout
                        result,parts,elapsed = fields['ANS'],['']*3,float(fields['CPU_TIME'])
                    ref = ref or result
                    assert ref==result, (case,graph,k,mode,ref,result)
                    rss = int(mem.read_text())
                    rows.writerow([case,graph,k,mode,rep+1,result,*parts,elapsed,rss])
                    samples[mode].append((elapsed,rss))
            print(case,graph,k,[(m,round(median(t for t,r in a),6),median(r for t,r in a))
                                 for m,a in samples.items()],flush=True)
            data.flush()
