from pathlib import Path
import csv
from collections import Counter

root = Path(__file__).resolve().parent
def read(file):
    with (root/file).open() as f:
        return [{k:(v if k=='graph' else int(v)) for k,v in r.items()} for r in csv.DictReader(f)]

a,b=read('balls.csv'),read('loss_balls.csv')
assert len(a)==len(b)==2109
for old,row in zip(a,b):
    assert all(old[k]==row[k] for k in ['graph','k','root','ds'])
    assert old['best']==row['previous']>=row['project0']>=row['project4']
    row['joint']=min(row['domain4'],row['project4'])
for k in (2,3,4,None):
    t=[r for r in b if not k or r['k']==k]
    for key in ('previous','peel','split4','domain4','project0','project4','joint'):
        print(k or 'all',key, 'below DS, below old, above old, total drop, max drop:',
                sum(r[key]<r['ds'] for r in t),sum(r[key]<r['previous'] for r in t),
                sum(r[key]>r['previous'] for r in t),sum(r['ds']-r[key] for r in t),
                max(r['ds']-r[key] for r in t))
print('projection beats min of both:',sum(r['project4']<min(r['domain4'],r['previous']) for r in b))
print('strict by graph:',Counter(r['graph'] for r in b if r['joint']<r['previous']))
print('example:',next(r for r in b if r['graph']=='football.txt' and r['k']==3 and r['root']==22))
