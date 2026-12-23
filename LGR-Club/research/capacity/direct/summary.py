import csv, collections
from pathlib import Path
folder=Path(__file__).resolve().parent
def read(path):
    with (folder/path).open() as f: return [{k:(v if k=='graph' else int(v)) for k,v in r.items()} for r in csv.DictReader(f)]
R=read('direct.csv')
old=read('../loss_balls.csv')
for x,y in zip(R,old):
    assert all(x[k]==y[k] for k in ['graph','root','k'])
    x.update(y)
for k in (2,3,4,0):
 t=[x for x in R if k in (0,x['k'])]
 print(k,len(t),sum(x['lift_n']>x['size'] for x in t))
 for j in ['pack','lift_ub','lift_pack','reverse']:
  if j not in R[0]: continue
  print(j,*(tuple(sum(1 for x in t if (x[j]>x[v])-(x[j]<x[v])==i) for i in (-1,0,1)) for v in ['ds','project4']))
assert len(R)==len(old)==2109
assert all(x['cap']==x['lift_b'] and x['lift_n']>=x['size'] for x in R)
print('Rooted improvements over project4:')
for x in R:
 if x['reverse']<x['project4']:
  print(x['graph'],x['k'],x['root'],x['ds'],x['project4'],x['reverse'])
