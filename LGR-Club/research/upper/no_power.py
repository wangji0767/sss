"""Compare solver RSS separately from full-graph search-index stress."""
import os
import re
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[2]
bin_dir = root / 'build/bin'
subprocess.run(['make', 'all', 'no-power'], cwd=root, check=True)
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    for name, flags in [('default', []), ('stream', ['-DLGR_NO_POWER'])]:
        subprocess.run(['g++', '-O2', '-std=c++17', '-march=native', *flags,
                        root/'tests/search_index.cpp', '-o', tmp/name], check=True)
    for name, n in [('path', 30000), ('star', 5500)]:
        with (tmp/name).open('w') as out:
            print(n, n-1, file=out)
            for i in range(2, n+1):
                print(i, i-1 if name == 'path' else 1, file=out)
    print('graph,k,mode,answer_or_digest,seconds,peak_KiB', flush=True)
    for graph, k in [('path', 2), ('football', 3), ('jazz', 3), ('email', 2),
                     ('polblogs', 4), ('star', 2)]:
        answer = None
        for mode, solver in [('default', 'mkcb'), ('stream', 'mkcb-no-power')]:
            if graph == 'path':
                cmd = [tmp/mode, tmp/graph, str(k), 'search']
            else:
                file = tmp/graph if graph == 'star' else root.parent/'instance/DIMACS'/(graph+'.txt')
                cmd = [bin_dir/solver, file, '-k', str(k), '-time', '60',
                       '-disable-stage1', '-disable-stage2', '-quiet']
            p = subprocess.run(['/usr/bin/time', '-f', '%M', '-o', tmp/'rss', *cmd],
                               env=dict(os.environ, LGR_KDN='batch'), text=True,
                               capture_output=True, timeout=90, check=True)
            if graph == 'path':
                result, *parts = p.stdout.strip().split(',')
                cpu = sum(map(float, parts))
            else:
                fields = dict(re.findall(r'^(ANS|OUT|CPU_TIME):(.+)$', p.stdout, re.M))
                assert fields['OUT'] == 'accept', p.stdout
                result, cpu = fields['ANS'], float(fields['CPU_TIME'])
            assert answer is None or answer == result, (graph, answer, result)
            answer = result
            print(graph, k, mode, result, round(cpu, 6), (tmp/'rss').read_text().strip(),
                  sep=',', flush=True)
