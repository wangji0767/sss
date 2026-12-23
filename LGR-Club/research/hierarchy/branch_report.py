"""Paired medians; never impute a time for an unfinished task."""
import csv
import sys
from collections import defaultdict
from statistics import median
from pathlib import Path

directory=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('branch_results')
samples=defaultdict(lambda:defaultdict(list))
for key in ('final','extra'):
    with (directory/(key+'.csv')).open() as f:
        for r in csv.DictReader(f):
            samples[r['set'], r['graph'], r['k']][r['method']].append(r)


def pair(task):
    by=samples[task]
    sides=[by[method] for method in ('binary','adaptive')]
    if any(row['status']!='accept' for rows in sides for row in rows):
        return None
    assert all(len(rows)==5 for rows in sides)
    assert len({r['answer'] for rows in sides for r in rows})==1
    return [{field:median(float(r[field]) for r in rows)
             for field in ('visits','search','total')} for rows in sides]


def report(name, keys):
    values=[pair(t) for t in keys]
    done=[v for v in values if v]
    print(name,'tasks',len(keys),'completed',len(done),'entered',sum(v[0]['visits']>0 for v in done))
    for field in ('visits','search','total'):
        a,b=zip(*[(v[0][field],v[1][field]) for v in done])
        print(field,'%.6f %.6f %.2f%% wins %d losses %d'%(sum(a),sum(b),100*(1-sum(b)/sum(a)),
              sum(x>y for x,y in zip(a,b)),sum(x<y for x,y in zip(a,b))))

for kind in (('real','small'),('test',),('dense',),('test','dense'),('family',)):
    keys=[t for t in samples if t[0] in kind]
    report('+'.join(kind),keys)
    if len(kind)==2 and 'test' in kind:
        for k in ('2','3','4'):
            report('k='+k,[t for t in keys if t[2]==k])
