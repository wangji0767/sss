"""Summarize paired update-only experiments. No dependencies beyond Python 3.10."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median, geometric_mean

HERE = Path(__file__).resolve().parent
modes = 'directed half batch pull forward cone'.split()
timings = defaultdict(list)
work = {}
digests = {}
for name in ['timing','work']:
    with (HERE/f'{name}.csv').open() as f:
        for r in csv.DictReader(f):
            pair = (r['graph'],int(r['k']))
            assert digests.setdefault(pair, r['digest']) == r['digest']
            key = pair,r['mode']
            if name == 'timing':
                timings[key].append(float(r['update_s'])*1000)
            else:
                assert key not in work
                work[key] = {k:int(v) for k,v in r.items() if k not in ['graph','mode']}
pairs = list(digests)
assert len(pairs) == 27
for p in pairs:
    for m in modes:
        assert len(timings[p,m]) == 5
        assert work[p,m]['digest'] == int(digests[p])
    assert work[p,'batch']['sources'] == work[p,'cone']['sources']
    assert work[p,'cone']['child_bit_queries'] <= work[p,'forward']['child_bit_queries']
ms = {key:median(a) for key,a in timings.items()}


def ratio(p, left, right, metric):
    if metric == 'ms':
        return ms[p,left]/ms[p,right]
    return work[p,left][metric]/work[p,right][metric]


lines = ['# Paired peeling results','',
         'Each cell is the median update time in ms over five processes. Lower is faster. The last column is the fraction of unequal-shell bit tests retained when both parent bounds are used instead of the base filter alone.','',
         '| Graph | k | '+' | '.join(modes)+' | cone / forward tests |',
         '|---|---:|'+'---:|'*7]
for p in pairs:
    lines.append(f'| {p[0]} | {p[1]} | '+' | '.join(f'{ms[p,m]:.3f}' for m in modes)
                 + f" | {ratio(p,'cone','forward','child_bit_queries'):.1%} |")
lines += ['', '## Paired ratios', '',
          'Geometric mean of numerator divided by denominator, with equal weight per graph and k. The last column counts cases with ratio above 1.','',
          '| Numerator / denominator | Metric | k=3 | k=4 | k=5 | All | >1 |',
          '|---|---|---:|---:|---:|---:|---:|']
for a,b,fields in [('directed','half','sources ms'),('half','batch','sources ms'),
                   ('directed','batch','sources ms'),('pull','forward','bit_queries ms'),
                   ('forward','cone','child_bit_queries query_edges ms'),
                   ('pull','cone','bit_queries query_edges ms'),('batch','cone','ms'),
                   ('directed','cone','ms')]:
    for field in fields.split():
        values = [ratio(p,a,b,field) for p in pairs]
        cols = [geometric_mean(v for p,v in zip(pairs,values) if k in (p[1],None)) for k in [3,4,5,None]]
        lines.append(f'| {a} / {b} | {field} | '+' | '.join(f'{v:.3f}' for v in cols)+f' | {sum(v>1 for v in values)}/27 |')
(HERE/'results.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines[-16:]))
